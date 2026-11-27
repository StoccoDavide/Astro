/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *\
 * Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                      *
 *                                                                                               *
 * The Astro project is distributed under the BSD 2-Clause License.                              *
 *                                                                                               *
 * Davide Stocco                                                               Enrico Bertolazzi *
 * University of Trento                                                     University of Trento *
 * e-mail: davide.stocco@unitn.it                             e-mail: enrico.bertolazzi@unitn.it *
\* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

// Solve formation optimal control problems with strict tolerances, and save their solutions as CSV
// files (one row per collocation point) for plotting and for comparisons:
//
//  1. square_fixed: keeping a square in the radial/cross-track plane, with the orientation of the
//     rotating frame (index-2 DAE);
//  2. square_free: the same square, free to rotate (index-2 DAE);
//  3. line_to_triangle: reconfiguring three satellites from a line to a triangle, with collision
//     avoidance (an ODE: the satellites are free);
//  4. line_to_triangle_dae: the same reconfiguration as a morphing virtual structure (index-2 DAE);
//  5. line_to_square_dae: four satellites morphing from an along-track line, a natural motion, to a
//     square in the radial/cross-track plane, which is not (index-2 DAE);
//  6. line_to_square: the same change of geometry with free satellites (an ODE), keeping half a side
//     apart;
//  7. campaign: a six-orbit multistage campaign of four satellites (deployment from a line to a
//     tetrahedron, science, a fast shrinking 30 times shorter than the other stages, science, and
//     stowing back in the line), as one index-2 DAE.
//
// The satellites are described by quaternionic elements; the same problems with the suffix
// "_cartesian" use Cartesian coordinates, for comparison. Usage:
//
//   example_formation_ocp [output_dir] [orbits] [--intervals=N] [problem ...]
//
// The square is kept for the given number of orbits (default 1; at most one with a free
// orientation), and the three-satellite reconfigurations take half of it; the four-satellite ones
// take one orbit. There are N collocation intervals per orbit (default 60). Without problem names,
// all are solved.

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>

#include "Astro/Formation.hh"
#include <Sandals/Collocation.hh>
#include <Sandals/Ipopt.hh>
#include <Sandals/RungeKutta/RadauIIA5.hh>

using namespace Astro;
using namespace Astro::Formation;
using Coordinates::CARTESIAN;
using Coordinates::QUATERNIONIC;

namespace
{
  // Nondimensional units: unit radius and mean motion of the reference orbit (a formation of size
  // 1e-3 is about 7 km in low Earth orbit)
  ReferenceOrbit const REFERENCE{1.0, 1.0, 0.6, 0.3, 0.2}; // mu, radius, i, RAAN, initial latitude
  Real const SIDE{1.0e-3};
  Integer intervals_per_orbit{60}; // collocation intervals per orbit (set from the command line)
  Real const TOLERANCE{1.0e-12};

  // Geometries of the reconfigurations
  Offsets const TRIANGLE{Vector3(0.0, -SIDE, 0.0), Vector3(0.0, 0.0, SIDE), Vector3(0.0, SIDE, 0.0)};
  Real const H{0.5*SIDE};
  // The square corners are assigned so that the straight paths from the line keep the satellites at
  // least SIDE/sqrt(2) apart
  Offsets const SQUARE_FROM_LINE{Vector3(H, 0.0, H), Vector3(-H, 0.0, H), Vector3(-H, 0.0, -H), Vector3(H, 0.0, -H)};

  Sandals::IpoptOptions strict_options()
  {
    Sandals::IpoptOptions options;
    options.integers["print_level"] = 5;
    options.strings["sb"] = "yes";
    options.integers["max_iter"] = 1000;
    options.numerics["tol"] = TOLERANCE;
    options.numerics["acceptable_tol"] = TOLERANCE; // never stop at an "acceptable" point
    options.numerics["mumps_pivtol"] = 1.0e-4;      // accurate KKT solves (the default 1e-6 stalls)
    return options;
  }

  // Position of a satellite relative to the reference orbit, in its rotating frame
  Vector3 relative_position(Vector6 const & cart, Real const t)
  {
    return REFERENCE.frame<Real>(t).transpose()*(cart.head<3>() - REFERENCE.cartesian(t).head<3>());
  }

  // Smooth step s(tau) = 3 tau^2 - 2 tau^3 from 0 to 1 over [0, t_end], and its time derivative
  std::pair<Real, Real> smooth_step(Real const t, Real const t_end)
  {
    Real const tau{std::clamp(t/t_end, 0.0, 1.0)};
    return {tau*tau*(3.0 - 2.0*tau), 6.0*tau*(1.0 - tau)/t_end};
  }

  // Uniform mesh over the given number of orbits, with the collocation intervals per orbit
  Eigen::VectorXd uniform(Real const horizon)
  {
    return Eigen::VectorXd::LinSpaced(static_cast<Integer>(std::round(horizon*intervals_per_orbit)) + 1, 0.0, horizon*PIMUL2);
  }

  /**
  * Solve a problem by Radau IIA collocation and IPOPT, and write its solution: one row per node and
  * per stage point (where the invariants are not projected), with time, relative positions, thrust
  * accelerations (norms and inertial components), absolute Cartesian states of the satellites,
  * controls, states, invariants and, if any, formation constraints. The summary (JSON) includes the
  * wall-clock time of the solution.
  */
  template <typename Problem, typename Thrust, typename Constraints>
  void solve(std::string const & name, std::filesystem::path const & dir, std::shared_ptr<Problem> const & problem, Eigen::VectorXd const & mesh_in,
    std::function<typename Problem::VectorF(Real)> const & x_guess, Thrust const & thrust, Constraints const & constraints,
    Sandals::IpoptOptions const & options = strict_options(), std::string const & extra = "")
  {
    using VectorF = typename Problem::VectorF;
    using VectorU = typename Problem::VectorU;
    constexpr Integer N{VectorF::RowsAtCompileTime}, U{VectorU::RowsAtCompileTime}, M{Problem::Sizes::M};
    constexpr Integer K{std::decay_t<decltype(problem->model())>::SATELLITES};

    std::cout << "\n=== " << name << " ===" << std::endl;
    Sandals::RadauIIA5Tableau<Real> const tableau;
    auto const start{std::chrono::steady_clock::now()};
    Sandals::Collocation<Real, 3, N, U, M> nlp(problem, tableau, mesh_in);
    Integer const intervals{nlp.intervals()};
    nlp.guess(x_guess, [] (Real) {return VectorU::Zero().eval();});
    Real J{QUIET_NAN};
    std::vector<Sandals::IpoptIteration> history;
    auto const status{Sandals::ipopt_solve(nlp, options, J, &history)};
    Real const seconds{std::chrono::duration<Real>(std::chrono::steady_clock::now() - start).count()};

    // States at the nodes and at the stage points of each interval
    auto const & z{nlp.guess()};
    auto const & mesh{nlp.t_mesh()};
    std::ofstream csv(dir / (name + ".csv"));
    csv.precision(17);
    csv << "t,node";
    for (Integer i{0}; i < K; ++i) {csv << ",x" << i << ",y" << i << ",z" << i;}
    for (Integer i{0}; i < K; ++i) {csv << ",T" << i;}
    for (Integer i{0}; i < K; ++i) {csv << ",Tx" << i << ",Ty" << i << ",Tz" << i;}
    for (Integer i{0}; i < K; ++i) {csv << ",rx" << i << ",ry" << i << ",rz" << i << ",vx" << i << ",vy" << i << ",vz" << i;}
    for (Integer j{0}; j < U; ++j) {csv << ",u" << j;}
    for (Integer j{0}; j < N; ++j) {csv << ",s" << j;}
    for (Integer j{0}; j < M; ++j) {csv << ",h" << j;}
    Integer const G{static_cast<Integer>(constraints(nlp.x(z, 0), 0.0).size())};
    for (Integer j{0}; j < G; ++j) {csv << ",g" << j;}
    csv << "\n";
    auto const write = [&] (Real const t, bool const node, VectorF const & x, VectorU const & u) {
      csv << t << "," << node;
      for (Integer i{0}; i < K; ++i) {
        Vector3 const r{relative_position(problem->model().template cartesian<Real>(x, i), t)};
        csv << "," << r(0) << "," << r(1) << "," << r(2);
      }
      auto const T{thrust(x, u, t)};
      for (Integer i{0}; i < K; ++i) {csv << "," << T.template segment<3>(3*i).norm();}
      for (Integer i{0}; i < K; ++i) {for (Integer c{0}; c < 3; ++c) {csv << "," << T(3*i + c);}}
      for (Integer i{0}; i < K; ++i) {
        Vector6 const cart{problem->model().template cartesian<Real>(x, i)};
        for (Integer c{0}; c < 6; ++c) {csv << "," << cart(c);}
      }
      for (Integer j{0}; j < U; ++j) {csv << "," << u(j);}
      for (Integer j{0}; j < N; ++j) {csv << "," << x(j);}
      if constexpr (M > 0) {
        auto const h{problem->template invariants<Real>(x, t)};
        for (Integer j{0}; j < M; ++j) {csv << "," << h(j);}
      }
      auto const g{constraints(x, t)};
      for (Integer j{0}; j < G; ++j) {csv << "," << g(j);}
      csv << "\n";
    };
    write(mesh(0), true, nlp.x(z, 0), nlp.u(z, 0));
    Real h_max_stages{0.0};
    for (Integer k{0}; k < nlp.intervals(); ++k) {
      Real const t_k{mesh(k)}, h{mesh(k + 1) - mesh(k)};
      VectorF const x_k{nlp.x(z, k)};
      VectorU const u_k{nlp.u(z, k)};
      for (Integer s{0}; s < 3; ++s) {
        VectorF x_s{x_k};
        // The stage variables are the increments h*x'_j: x_s = x_k + sum_j a_sj (h x'_j)
        for (Integer j{0}; j < 3; ++j) {x_s += tableau.A(s, j)*z.template segment<N>(nlp.K_index(k, j));}
        bool const last{s == 2}; // c_3 = 1: the last stage is the next node
        write(t_k + tableau.c(s)*h, last, last ? nlp.x(z, k + 1) : x_s, u_k);
        if constexpr (M > 0) {h_max_stages = std::max(h_max_stages, problem->template invariants<Real>(x_s, t_k + tableau.c(s)*h).template lpNorm<Eigen::Infinity>());}
      }
    }

    // Summary, as a small JSON file
    std::ofstream json(dir / (name + ".json"));
    json.precision(17);
    json << "{\"name\": \"" << name << "\", \"problem\": \"" << problem->name() << "\", \"status\": " << static_cast<int>(status)
         << ", \"succeeded\": " << (status == Ipopt::Solve_Succeeded ? "true" : "false") << ", \"cost\": " << J
         << ", \"iterations\": " << history.size() << ", \"seconds\": " << seconds << ", \"intervals\": " << intervals
         << ", \"t_end\": " << mesh(mesh.size() - 1) << ", \"tolerance\": " << options.numerics.at("tol")
         << ", \"satellites\": " << K << ", \"states\": " << N << ", \"controls\": " << U << ", \"invariants\": " << M
         << ", \"constraints\": " << G << ", \"side\": " << SIDE << ", \"max_stage_invariant\": " << h_max_stages << extra << "}\n";
    std::cout << name << ": " << (status == Ipopt::Solve_Succeeded ? "optimal" : "NOT converged") << ", J = " << J
              << ", " << history.size() << " iterations, " << seconds << " s, max invariant violation on the stages = "
              << h_max_stages << std::endl;
  }

  /**
  * Initial guess of the keeping problems. With a fixed orientation: the rigid motion with the rotating
  * frame. With a free orientation: the formation spinning up from rest (the initial state) about the
  * along-track axis, with \f$ \omega(t) = -n(1 - e^{-t/\tau}) \f$, towards minus the mean motion, which
  * is what the optimal solutions do (from a non-spinning guess IPOPT also gets there over one orbit,
  * but very slowly over several).
  */
  template <typename Problem>
  typename Problem::VectorF guess(Problem const & problem, Real const t)
  {
    typename Problem::VectorF x{problem.rigid_motion(t)}; // unwrapped fast angles
    if constexpr (Problem::FREE) {
      using Model = std::decay_t<decltype(problem.model())>;
      Real const n{REFERENCE.mean_motion()}, tau{1.2/n}, decay{std::exp(-t/tau)}; // spin-up in about 0.2 orbits
      Real const spin{-n*(1.0 - decay)}, angle{-n*(t - tau*(1.0 - decay))};
      Matrix3 const Q{Eigen::AngleAxis<Real>(angle, Vector3::UnitY()).toRotationMatrix()};
      Matrix3 const R{REFERENCE.frame<Real>(t)};
      std::vector<Vector6> cart;
      for (Vector3 const & offset : problem.offsets()) {
        Vector6 c{REFERENCE.cartesian(t, Q*offset)};
        c.tail<3>() += R*Q*(spin*Vector3::UnitY()).cross(offset); // the spin, d/dt (Q rho) = Q (omega x rho)
        cart.push_back(c);
      }
      auto const satellites{problem.model().states(cart)};
      constexpr Integer ANGLE{Dynamics::Traits<Model::COORDINATES>::ANGLE};
      for (Integer i{0}; i < Problem::SATELLITE_STATES; ++i) {
        bool const angle_state{i % Model::SIZE == ANGLE};
        x(i) = angle_state ? x(i) + AngleDifference(satellites(i), x(i)) : satellites(i);
      }
      x.template segment<7>(Problem::ATTITUDE) << std::cos(0.5*angle), 0.0, std::sin(0.5*angle), 0.0, 0.0, spin, 0.0;
    }
    return x;
  }

  // Keeping a square in the radial/cross-track plane, with a fixed or a free orientation, for the
  // given number of orbits
  template <Coordinates C, Orientation O>
  void keep_square(std::string const & name, std::filesystem::path const & dir, Real const horizon)
  {
    using Problem = Keeping<C, 4, 2, O>;
    auto const problem{std::make_shared<Problem>(Model<C, 4>(1.0), REFERENCE, square(SIDE, Plane::RADIAL_CROSS), horizon*PIMUL2)};
    solve(name, dir, problem, uniform(horizon), [&problem] (Real t) {return guess(*problem, t);},
      [&problem] (auto const & x, auto const & u, Real t) {return problem->template thrust_accelerations<Real>(x, u, t);},
      [&problem] (auto const & x, Real t) {return problem->template constraints<Real>(x, t);});
  }

  /**
  * Reconfiguration of free satellites between two geometries, in the given number of orbits.
  * The initial guess moves each satellite along a straight line in the rotating frame, from its
  * initial offset to its target offset, with a smooth step in time, \f$ s(\tau) = 3\tau^2 -
  * 2\tau^3 \f$ (with the geometries of this example, the paths keep the satellites apart). The barrier
  * starts small: the slacks of the distance constraints are of the order of the squared side (1e-6),
  * so the default initial barrier (0.1) outweighs the cost (about 1e-7), and pushes the satellites
  * apart at the price of thrust.
  */
  template <Coordinates C, Integer K>
  void reconfigure(std::string const & name, std::filesystem::path const & dir, Offsets const & initial, Offsets const & target,
    Real const horizon, Real const d_min)
  {
    using Problem = Reconfiguration<C, K>;
    using VectorF = typename Problem::VectorF;
    Model<C, K> const model(1.0);
    std::vector<Vector6> cart;
    for (Vector3 const & offset : initial) {cart.push_back(REFERENCE.cartesian(0.0, offset));}
    Real const t_end{horizon*PIMUL2};
    auto const problem{std::make_shared<Problem>(model, REFERENCE, model.states(cart), target, t_end, d_min)};
    VectorF const x_ini{problem->x_ini()};
    constexpr Integer ANGLE{Dynamics::Traits<C>::ANGLE}, SIZE{Model<C, K>::SIZE};
    auto const x_guess = [&] (Real const t) {
      auto const [s, s_dot] = smooth_step(t, t_end);
      Matrix3 const R{REFERENCE.frame<Real>(t)};
      std::vector<Vector6> satellites;
      for (Integer i{0}; i < K; ++i) {
        Vector6 c{REFERENCE.cartesian(t, (1.0 - s)*initial[i] + s*target[i])};
        c.tail<3>() += s_dot*R*(target[i] - initial[i]); // the offset rate, in the rotating frame
        satellites.push_back(c);
      }
      VectorF x{model.states(satellites)};
      if constexpr (ANGLE >= 0) {
        for (Integer i{0}; i < K; ++i) { // unwrapped fast angles, continuous in time
          Real const expected{x_ini(SIZE*i + ANGLE) + t};
          x(SIZE*i + ANGLE) = expected + AngleDifference(x(SIZE*i + ANGLE), expected);
        }
      }
      return x;
    };
    Sandals::IpoptOptions options{strict_options()};
    options.numerics["mu_init"] = 1.0e-8;
    solve(name, dir, problem, uniform(horizon), x_guess,
      [&problem] (auto const & x, auto const & u, Real) { // the controls are the thrusts in the RTN frames
        Eigen::Vector<Real, 3*K> thrust;
        for (Integer i{0}; i < K; ++i) {
          Vector6 const c{problem->model().template cartesian<Real>(x, i)};
          thrust.template segment<3>(3*i) = Conversions::rtn_frame<Real>(c.head<3>(), c.tail<3>())*u.template segment<3>(3*i);
        }
        return thrust;
      },
      [&problem] (auto const & x, Real t) {return problem->template path<Real>(x, Problem::VectorU::Zero().eval(), t);}, options);
  }

  // Reconfiguration as a morphing virtual structure (index-2 DAE), from a smooth-step change of shape
  template <Coordinates C, Integer K>
  void morph(std::string const & name, std::filesystem::path const & dir, Offsets const & initial, Offsets const & target,
    Real const horizon)
  {
    using Problem = Morphing<C, K>;
    Real const t_end{horizon*PIMUL2};
    auto const problem{std::make_shared<Problem>(Model<C, K>(1.0), REFERENCE, initial, target, t_end)};
    solve(name, dir, problem, uniform(horizon),
      [&problem, t_end] (Real t) {auto const [s, s_dot] = smooth_step(t, t_end); return problem->shape_motion(t, s, s_dot);},
      [&problem] (auto const & x, auto const & u, Real t) {return problem->template thrust_accelerations<Real>(x, u, t);},
      [&problem] (auto const & x, Real t) {return problem->template constraints<Real>(x, t);});
  }

  /**
  * Regular tetrahedron with the given edge, centered on the reference orbit. The vertices are sorted
  * by their along-track offset, so that the straight paths from and to the along-track line keep the
  * satellites apart (at least 0.7 and 0.24 times the edge, respectively).
  */
  Offsets tetrahedron(Real const edge)
  {
    Real const c{edge/(2.0*std::sqrt(2.0))};
    return {c*Vector3(1.0, -1.0, -1.0), c*Vector3(-1.0, -1.0, 1.0), c*Vector3(-1.0, 1.0, -1.0), c*Vector3(1.0, 1.0, 1.0)};
  }

  /**
  * A science campaign of four satellites in six orbits, as one multistage DAE (index 2):
  *  1. deployment, from the along-track line to a regular tetrahedron of one side (1.5 orbits);
  *  2. science in the large tetrahedron (1.5 orbits);
  *  3. fast shrinking to a tetrahedron of a quarter of a side, in 1/20 of an orbit (about 5 minutes
  *     in low Earth orbit), 30 times faster than the other stages: the stiff stage;
  *  4. science in the small tetrahedron (1.45 orbits);
  *  5. stowing back in the along-track line, one side apart (1.5 orbits).
  * The tetrahedra are not natural motions, so the holds cost thrust all the time. The mesh is
  * uniform within each phase, finer in the fast stage (the given number of intervals per orbit
  * elsewhere), and its nodes include the ends of the windows.
  */
  template <Coordinates C>
  void campaign(std::string const & name, std::filesystem::path const & dir)
  {
    constexpr Integer K{4}, S{3};
    using Problem = MultistageMorphing<C, K, S>;
    using Window = typename Problem::Window;
    std::vector<Real> const phases{1.5, 1.5, 0.05, 1.45, 1.5};  // orbits
    std::vector<Integer> const fast{0, 0, 1, 0, 0};             // the fast phase gets its own intervals
    Integer const fast_intervals{20};
    std::vector<Offsets> const shapes{in_line(K, SIDE), tetrahedron(SIDE), tetrahedron(0.25*SIDE), in_line(K, SIDE)};

    // Phase boundaries, windows of the stages (phases 0, 2, 4) and the mesh
    std::vector<Real> ends{0.0};
    for (Real const p : phases) {ends.push_back(ends.back() + p*PIMUL2);}
    std::vector<Window> const windows{{ends[0], ends[1]}, {ends[2], ends[3]}, {ends[4], ends[5]}};
    std::vector<Real> nodes{0.0};
    for (std::size_t p{0}; p < phases.size(); ++p) {
      Integer const n{fast[p] ? fast_intervals : static_cast<Integer>(std::round(phases[p]*intervals_per_orbit))};
      for (Integer k{1}; k <= n; ++k) {nodes.push_back(ends[p] + (ends[p+1] - ends[p])*k/n);}
    }
    Eigen::VectorXd const mesh{Eigen::Map<Eigen::VectorXd>(nodes.data(), nodes.size())};
    Real const t_end{ends.back()};
    auto const problem{std::make_shared<Problem>(Model<C, K>(1.0), REFERENCE, shapes, windows, t_end)};

    // Guess: each stage a smooth step in its window
    auto const x_guess = [&problem, windows] (Real const t) {
      Eigen::Vector<Real, S> sigma, sigma_dot;
      for (Integer s{0}; s < S; ++s) {
        auto const [a, b] = windows[s];
        auto const [v, v_dot] = smooth_step(t - a, b - a);
        sigma(s) = v; sigma_dot(s) = (t > a && t < b) ? v_dot : 0.0;
      }
      return problem->shape_motion(t, sigma, sigma_dot);
    };
    std::ostringstream extra;
    extra.precision(17);
    extra << ", \"windows\": [";
    for (Integer s{0}; s < S; ++s) {extra << (s ? ", " : "") << "[" << windows[s].first << ", " << windows[s].second << "]";}
    extra << "]";
    // The fast stage makes the multipliers about a hundred times larger than in the holds, and the dual
    // infeasibility stalls at about 5e-11 (with the cost at its optimum to 8 digits): the tolerance is
    // 1e-10 here
    Sandals::IpoptOptions options{strict_options()};
    options.numerics["tol"] = 1.0e-10;
    options.numerics["acceptable_tol"] = 1.0e-10;
    solve(name, dir, problem, mesh, x_guess,
      [&problem] (auto const & x, auto const & u, Real t) {return problem->template thrust_accelerations<Real>(x, u, t);},
      [&problem] (auto const & x, Real t) {return problem->template constraints<Real>(x, t);}, options, extra.str());
  }
} // namespace

int main(int argc, char ** argv)
{
  std::filesystem::path const dir{argc > 1 ? argv[1] : "formation_ocp"};
  Real const orbits{argc > 2 ? std::stod(argv[2]) : 1.0};
  std::set<std::string> selected;
  for (Integer k{3}; k < argc; ++k) {
    std::string const arg{argv[k]};
    if (arg.starts_with("--intervals=")) {intervals_per_orbit = std::stoi(arg.substr(12));}
    else {selected.insert(arg);}
  }
  std::filesystem::create_directories(dir);

  // Over several orbits IPOPT stalls on the free square (the barrier parameter reaches its floor
  // while the dual infeasibility stays near 2e-6), so its horizon is at most one orbit
  Real const free_orbits{std::min(orbits, 1.0)};
  std::map<std::string, std::function<void()>> const problems{
    {"square_fixed",                   [&] {keep_square<QUATERNIONIC, Orientation::FIXED>("square_fixed", dir, orbits);}},
    {"square_free",                    [&] {keep_square<QUATERNIONIC, Orientation::FREE>("square_free", dir, free_orbits);}},
    {"line_to_triangle",               [&] {reconfigure<QUATERNIONIC, 3>("line_to_triangle", dir, in_line(3, SIDE), TRIANGLE, 0.5*orbits, 0.8*SIDE);}},
    {"line_to_square",                 [&] {reconfigure<QUATERNIONIC, 4>("line_to_square", dir, in_line(4, SIDE), SQUARE_FROM_LINE, 1.0, 0.5*SIDE);}},
    {"line_to_triangle_dae",           [&] {morph<QUATERNIONIC, 3>("line_to_triangle_dae", dir, in_line(3, SIDE), TRIANGLE, 0.5*orbits);}},
    {"line_to_square_dae",             [&] {morph<QUATERNIONIC, 4>("line_to_square_dae", dir, in_line(4, SIDE), SQUARE_FROM_LINE, 1.0);}},
    {"square_fixed_cartesian",         [&] {keep_square<CARTESIAN, Orientation::FIXED>("square_fixed_cartesian", dir, orbits);}},
    {"square_free_cartesian",          [&] {keep_square<CARTESIAN, Orientation::FREE>("square_free_cartesian", dir, free_orbits);}},
    {"line_to_triangle_cartesian",     [&] {reconfigure<CARTESIAN, 3>("line_to_triangle_cartesian", dir, in_line(3, SIDE), TRIANGLE, 0.5*orbits, 0.8*SIDE);}},
    {"line_to_square_cartesian",       [&] {reconfigure<CARTESIAN, 4>("line_to_square_cartesian", dir, in_line(4, SIDE), SQUARE_FROM_LINE, 1.0, 0.5*SIDE);}},
    {"line_to_triangle_dae_cartesian", [&] {morph<CARTESIAN, 3>("line_to_triangle_dae_cartesian", dir, in_line(3, SIDE), TRIANGLE, 0.5*orbits);}},
    {"line_to_square_dae_cartesian",   [&] {morph<CARTESIAN, 4>("line_to_square_dae_cartesian", dir, in_line(4, SIDE), SQUARE_FROM_LINE, 1.0);}},
    {"campaign",                       [&] {campaign<QUATERNIONIC>("campaign", dir);}},
    {"campaign_cartesian",             [&] {campaign<CARTESIAN>("campaign_cartesian", dir);}},
  };
  for (std::string const & name : selected) {
    if (!problems.contains(name)) {std::cerr << "Unknown problem: " << name << std::endl; return 1;}
  }
  for (auto const & [name, run] : problems) {if (selected.empty() || selected.contains(name)) {run();}}
  std::cout << "\nSolutions written to " << std::filesystem::absolute(dir) << std::endl;
  return 0;
}
