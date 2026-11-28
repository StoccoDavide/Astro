/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *\
 * Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                      *
 *                                                                                               *
 * The Astro project is distributed under the BSD 2-Clause License.                              *
 *                                                                                               *
 * Davide Stocco                                                               Enrico Bertolazzi *
 * University of Trento                                                     University of Trento *
 * e-mail: davide.stocco@unitn.it                             e-mail: enrico.bertolazzi@unitn.it *
\* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

// Deployment of one plane of a low Earth orbit constellation, as an index-2 DAE: K satellites
// released together at 350 km must reach their slots, evenly spaced on the operational orbit at
// 550 km (inclination 53 degrees), with the J2 and drag perturbations and a bound on the thrust.
// The phases between the satellites are held by along-track forces with Lagrange multipliers
// (Astro::Constellation::PlaneDeployment). Usage:
//
//   example_constellation [output_dir] [orbits] [--intervals=N]
//
// The horizon is the given number of operational orbits (default 40), with N collocation
// intervals per orbit (default 12). The solution is written as a CSV file (one row per mesh node
// and stage point) and a JSON summary, in nondimensional units: the length unit is the radius of
// the operational orbit (6928.137 km), the time unit the inverse of its mean motion (913.4 s).

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>

#include "Astro/Constellation.hh"
#include <Sandals/Collocation.hh>
#include <Sandals/Ipopt.hh>
#include <Sandals/RungeKutta/RadauIIA5.hh>

using namespace Astro;
using namespace Astro::Constellation;
using Coordinates::QUATERNIONIC;

namespace
{
  // Units: length L = 6928.137 km (550 km altitude), time T = sqrt(L^3/mu) = 913.4 s, acceleration
  // mu/L^2 = 8.3044 m/s^2
  Real const LENGTH{6928.137};                         // km
  Real const MU_EARTH{398600.4418};                    // km^3/s^2
  Real const TIME{std::sqrt(Power3(LENGTH)/MU_EARTH)}; // s
  Real const ACCELERATION{1000.0*MU_EARTH/(LENGTH*LENGTH)}; // m/s^2
  Real const R_EARTH{6378.137};                        // km
  Real const DEG{PI/180.0};
  Real radius_of(Real const altitude) {return (R_EARTH + altitude)/LENGTH;}

  constexpr Integer K{6}; // satellites in the plane

  /**
  * Problem data: insertion at 350 km, slots at 550 km, inclination 53 degrees; the satellites are
  * released 0.2 degrees apart (about 23 km) and their slots are 60 degrees apart. Thrust at most
  * 2 mm/s^2 (about 0.6 N on 300 kg, a high-power electric thruster), never below 300 km. J2, and
  * the drag of an exponential atmosphere (3.7e-12 kg/m^3 at 400 km, scale height 58.5 km, rotating
  * with the Earth) on a ballistic coefficient C_D A/m = 0.02 m^2/kg.
  */
  struct Scenario
  {
    ReferenceOrbit insertion{1.0, radius_of(350.0), 53.0*DEG, 0.3, 0.2};
    Real radius{radius_of(550.0)};
    Real radius_min{radius_of(300.0)};
    Real thrust_max{2.0e-3/ACCELERATION};
    Environment environment{1.08263e-3, R_EARTH/LENGTH, 0.02*3.7e-12*LENGTH*1000.0, radius_of(400.0), 58.5/LENGTH,
      7.2921159e-5*TIME};
    Eigen::Vector<Real, K> release{Eigen::Vector<Real, K>::LinSpaced(0.0, (K - 1)*0.2*DEG)};
    Eigen::Vector<Real, K> slots{Eigen::Vector<Real, K>::LinSpaced(0.0, (K - 1)*PIMUL2/K)};
  };

  // Smooth step s(tau) = 3 tau^2 - 2 tau^3 from 0 to 1 over [t_0, t_0 + h], and its time derivative
  std::pair<Real, Real> smooth_step(Real const t, Real const t_0, Real const h)
  {
    Real const tau{std::clamp((t - t_0)/h, 0.0, 1.0)};
    return {tau*tau*(3.0 - 2.0*tau), 6.0*tau*(1.0 - tau)/h};
  }

  /**
  * Initial guess, consistent with the phase constraints: the phases open with a smooth step,
  * \f$ \sigma(t) \f$; the last satellite (which drifts furthest ahead) stays low and rises in the
  * second half of the horizon; every other satellite is on the circular orbit whose mean motion
  * gives the required phase rate, \f$ \dot{\theta}_j = \dot{\theta}_{K-1} - (d_{K-1} - d_j)
  * \dot{\sigma} \f$. The phases are integrated on a fine grid.
  */
  template <typename Problem>
  class Guess
  {
    Problem const & m_problem;
    Scenario const & m_scenario;
    Real m_t_end;
    std::vector<Real> m_t;                       // fine grid
    std::vector<Eigen::Vector<Real, K>> m_theta; // phases on the grid (from the release)

    Eigen::Vector<Real, K> rates(Real const t) const
    {
      auto const [s, s_dot] = smooth_step(t, 0.0, this->m_t_end);
      auto const [r, r_dot] = smooth_step(t, 0.55*this->m_t_end, 0.45*this->m_t_end);
      Real const p_last{this->m_scenario.insertion.radius + r*(this->m_scenario.radius - this->m_scenario.insertion.radius)};
      Eigen::Vector<Real, K> const d{(this->m_scenario.slots - this->m_scenario.slots(0)*Eigen::Vector<Real, K>::Ones())
        - (this->m_scenario.release - this->m_scenario.release(0)*Eigen::Vector<Real, K>::Ones())};
      Eigen::Vector<Real, K> rate;
      for (Integer j{0}; j < K; ++j) {rate(j) = std::pow(p_last, -1.5) - (d(K - 1) - d(j))*s_dot;}
      return rate;
    }

    // Radii of the guess (circular orbits with the mean motions of the rates)
    Eigen::Vector<Real, K> radii(Real const t) const {return this->rates(t).array().pow(-2.0/3.0);}

    // Along-track thrust of the guess: the rate of change of the radius of a circular orbit,
    // p' = 2 sqrt(p^3/mu) a_t, plus the compensation of the drag (along the relative velocity)
    Eigen::Vector<Real, K> along_track(Real const t) const
    {
      Real const dt{1.0e-3*this->m_t_end};
      Eigen::Vector<Real, K> const p{this->radii(t)};
      Eigen::Vector<Real, K> const p_dot{(this->radii(std::min(t + dt, this->m_t_end)) - this->radii(std::max(t - dt, 0.0)))
        /(std::min(t + dt, this->m_t_end) - std::max(t - dt, 0.0))};
      Environment const & env{this->m_scenario.environment};
      Eigen::Vector<Real, K> a;
      for (Integer i{0}; i < K; ++i) {
        Real const v_r{std::pow(p(i), -0.5) - env.planet_rate*p(i)*std::cos(this->m_scenario.insertion.inclination)};
        Real const drag{0.5*env.drag*std::exp(-(p(i) - env.drag_radius)/env.scale_height)*v_r*v_r};
        a(i) = p_dot(i)/(2.0*std::pow(p(i), 1.5)) + drag;
      }
      return a;
    }

  public:
    // Controls of the guess: the common along-track thrust (the mean, with unit masses) and the
    // shape acceleration
    typename Problem::VectorU controls(Real const t) const
    {
      typename Problem::VectorU u{Problem::VectorU::Zero()};
      u(0) = this->along_track(t).mean();
      Real const tau{std::clamp(t/this->m_t_end, 0.0, 1.0)};
      u(Problem::Sizes::U - 1) = 6.0*(1.0 - 2.0*tau)/(this->m_t_end*this->m_t_end);
      return u;
    }

    Guess(Problem const & t_problem, Scenario const & t_scenario, Real const t_t_end)
      : m_problem(t_problem), m_scenario(t_scenario), m_t_end(t_t_end)
    {
      Integer const n{20000};
      Eigen::Vector<Real, K> theta{Eigen::Vector<Real, K>::Zero()}, previous{this->rates(0.0)};
      for (Integer k{0}; k <= n; ++k) {
        Real const t{t_t_end*k/n};
        Eigen::Vector<Real, K> const rate{this->rates(t)};
        if (k > 0) {theta += 0.5*(rate + previous)*(t_t_end/n);}
        previous = rate;
        this->m_t.push_back(t);
        this->m_theta.push_back(theta);
      }
    }

    typename Problem::VectorF operator()(Real const t) const
    {
      Integer const n{static_cast<Integer>(this->m_t.size()) - 1};
      Real const x{std::clamp(t/this->m_t_end, 0.0, 1.0)*n};
      Integer const k{std::min(static_cast<Integer>(x), n - 1)};
      Real const a{x - k};
      Eigen::Vector<Real, K> const theta{(1.0 - a)*this->m_theta[k] + a*this->m_theta[k + 1]};
      Eigen::Vector<Real, K> const rate{this->rates(t)};
      auto const [s, s_dot] = smooth_step(t, 0.0, this->m_t_end);
      std::vector<Vector6> cart;
      for (Integer i{0}; i < K; ++i) {
        Real const p{std::pow(rate(i), -2.0/3.0)}; // circular orbit with this mean motion
        cart.push_back(this->m_problem.circular(p, this->m_scenario.release(i) + theta(i)));
      }
      typename Problem::VectorF x_guess{Problem::VectorF::Zero()};
      x_guess.template head<Problem::SATELLITE_STATES>() = this->m_problem.model().states(cart);
      for (Integer i{0}; i < K; ++i) { // unwrapped phases, continuous in time
        Integer const j{i*Problem::SIZE + Problem::ANGLE};
        Real const expected{this->m_problem.x_ini()(j) + theta(i)};
        x_guess(j) = expected + AngleDifference(x_guess(j), expected);
      }
      x_guess.template segment<2>(Problem::SHAPE) << s, s_dot;
      Eigen::Vector<Real, K> const a_t{this->along_track(t)};
      for (Integer j{1}; j < K; ++j) {x_guess(Problem::MULTIPLIERS + j - 1) = a_t(j) - a_t.mean();} // unit masses
      return x_guess;
    }
  };
} // namespace

int main(int argc, char ** argv)
{
  std::filesystem::path const dir{argc > 1 ? argv[1] : "constellation"};
  Real const orbits{argc > 2 ? std::stod(argv[2]) : 40.0};
  Integer intervals_per_orbit{12};
  bool check_guess{false};
  Real j2_stop{1.0}; // fraction of J2 of the final solve (below one: continuation step, without drag)
  for (Integer k{3}; k < argc; ++k) {
    std::string const arg{argv[k]};
    if (arg.starts_with("--intervals=")) {intervals_per_orbit = std::stoi(arg.substr(12));}
    else if (arg == "--check-guess") {check_guess = true;}
    else if (arg.starts_with("--j2-stop=")) {j2_stop = std::stod(arg.substr(10));}
  }
  std::filesystem::create_directories(dir);

  using Problem = PlaneDeployment<QUATERNIONIC, K>;
  using VectorF = Problem::VectorF;
  using VectorU = Problem::VectorU;
  constexpr Integer N{Problem::Sizes::N}, U{Problem::Sizes::U}, M{Problem::Sizes::M};
  Scenario const scenario;
  Real const t_end{orbits*PIMUL2};
  Integer const intervals{static_cast<Integer>(std::round(orbits*intervals_per_orbit))};
  Environment final_environment{scenario.environment};
  if (j2_stop < 1.0) {final_environment.j2 *= j2_stop; final_environment.drag = 0.0;}
  auto const problem{std::make_shared<Problem>(Model<QUATERNIONIC, K>(1.0), scenario.insertion, scenario.radius,
    final_environment, scenario.release, scenario.slots, scenario.thrust_max, scenario.radius_min, t_end)};
  Guess<Problem> const guess(*problem, scenario, t_end);

  // Residual of the DAE along the guess (derivatives by central differences), per group of rows
  if (check_guess) {
    char const * labels[]{"p", "f", "g", "q0", "q1", "q2", "q3", "theta"};
    for (Real const t : {0.0, 0.1*t_end, 0.3*t_end, 0.5*t_end, 0.7*t_end, 0.9*t_end, t_end}) {
      Real const h{1.0e-4}, ta{std::max(t - h, 0.0)}, tb{std::min(t + h, t_end)};
      VectorF const x{guess(t)}, x_dot{(guess(tb) - guess(ta))/(tb - ta)};
      VectorF const F{problem->residual(x, x_dot, guess.controls(t), t)};
      std::cout << "t = " << t/PIMUL2 << " orbits:";
      for (Integer e{0}; e < Problem::SIZE; ++e) {
        Real m{0.0};
        for (Integer i{0}; i < K; ++i) {m = std::max(m, std::abs(F(i*Problem::SIZE + e)));}
        std::cout << " " << labels[e] << " " << m;
      }
      std::cout << " | sigma " << F.segment<2>(Problem::SHAPE).cwiseAbs().maxCoeff() << " | g_dot " << F.tail<K - 1>().cwiseAbs().maxCoeff()
                << " | g " << problem->constraints<Real>(x).cwiseAbs().maxCoeff() << " | lambda " << x.tail<K - 1>().transpose() << "\n";
    }
    return 0;
  }

  // Two solves: first without perturbations (the Keplerian problem, which the circular orbits of the
  // guess nearly satisfy), then with J2 and drag from its solution. The guess misses the J2
  // oscillations of the elements, which are larger than the thrust bound: from it, IPOPT spends its
  // first steps on large thrusts, and the simulation of the guess with Radau steps of a sixth of an
  // orbit fails
  std::string const name{"deployment"};
  Sandals::RadauIIA5Tableau<Real> const tableau;
  Sandals::IpoptOptions options;
  options.integers["print_level"] = 5;
  options.strings["sb"] = "yes";
  options.integers["max_iter"] = 1000;
  options.numerics["tol"] = 1.0e-10;
  options.numerics["acceptable_tol"] = 1.0e-10;
  options.numerics["mumps_pivtol"] = 1.0e-4;
  options.numerics["mu_init"] = 1.0e-6; // the cost is small (about 1e-5): a large barrier swamps it
  auto const start{std::chrono::steady_clock::now()};

  std::cout << "=== " << name << "_kepler ===" << std::endl;
  auto const kepler{std::make_shared<Problem>(Model<QUATERNIONIC, K>(1.0), scenario.insertion, scenario.radius,
    Environment{}, scenario.release, scenario.slots, scenario.thrust_max, scenario.radius_min, t_end)};
  Sandals::Collocation<Real, 3, N, U, M> nlp_kepler(kepler, tableau, intervals);
  std::function<VectorF(Real const)> const x_guess{[&guess] (Real const t) -> VectorF {return guess(t);}};
  std::function<VectorU(Real const)> const u_guess{[&guess] (Real const t) -> VectorU {return guess.controls(t);}};
  nlp_kepler.guess(x_guess, u_guess);
  Real J_kepler{QUIET_NAN};
  std::vector<Sandals::IpoptIteration> history_kepler;
  auto const status_kepler{Sandals::ipopt_solve(nlp_kepler, options, J_kepler, &history_kepler)};
  std::cout << name << "_kepler: " << (status_kepler == Ipopt::Solve_Succeeded ? "optimal" : "NOT converged") << ", J = " << J_kepler
            << ", " << history_kepler.size() << " iterations" << std::endl;

  // Continuation in J2: the full J2 makes the elements oscillate by more than the thrust can
  // correct in one step, and IPOPT stalls when started from the Keplerian solution; J2 is raised
  // in steps (a quarter, a half), each solve warm-started from the previous one
  Eigen::VectorXd z_warm{nlp_kepler.guess()};
  Integer iterations_continuation{0};
  for (Real const scale : {0.25, 0.5}) {
    if (scale >= j2_stop) {break;}
    std::cout << "=== " << name << "_j2_" << scale << " ===" << std::endl;
    Environment partial{scenario.environment};
    partial.j2 *= scale;
    partial.drag = 0.0;
    auto const step{std::make_shared<Problem>(Model<QUATERNIONIC, K>(1.0), scenario.insertion, scenario.radius,
      partial, scenario.release, scenario.slots, scenario.thrust_max, scenario.radius_min, t_end)};
    Sandals::Collocation<Real, 3, N, U, M> nlp_step(step, tableau, intervals);
    nlp_step.guess(z_warm);
    Real J_step{QUIET_NAN};
    std::vector<Sandals::IpoptIteration> history_step;
    auto const status_step{Sandals::ipopt_solve(nlp_step, options, J_step, &history_step)};
    std::cout << name << "_j2_" << scale << ": " << (status_step == Ipopt::Solve_Succeeded ? "optimal" : "NOT converged")
              << ", J = " << J_step << ", " << history_step.size() << " iterations" << std::endl;
    iterations_continuation += static_cast<Integer>(history_step.size());
    z_warm = nlp_step.guess();
  }

  std::cout << "=== " << name << " ===" << std::endl;
  Sandals::Collocation<Real, 3, N, U, M> nlp(problem, tableau, intervals);
  nlp.guess(z_warm);
  Real J{QUIET_NAN};
  std::vector<Sandals::IpoptIteration> history;
  auto const status{Sandals::ipopt_solve(nlp, options, J, &history)};
  Real const seconds{std::chrono::duration<Real>(std::chrono::steady_clock::now() - start).count()};

  // Solution at the nodes and at the stage points
  auto const & z{nlp.guess()};
  auto const & mesh{nlp.t_mesh()};
  std::ofstream csv(dir / (name + ".csv"));
  csv.precision(17);
  csv << "t,node";
  for (Integer i{0}; i < K; ++i) {csv << ",alt" << i << ",phase" << i << ",T" << i << ",Tr" << i << ",Tt" << i << ",Tn" << i;}
  for (Integer i{0}; i < K; ++i) {csv << ",rx" << i << ",ry" << i << ",rz" << i << ",vx" << i << ",vy" << i << ",vz" << i;}
  for (Integer i{0}; i < K; ++i) {csv << ",Px" << i << ",Py" << i << ",Pz" << i;}
  for (Integer j{0}; j < U; ++j) {csv << ",u" << j;}
  for (Integer j{0}; j < N; ++j) {csv << ",s" << j;}
  for (Integer j{0}; j < M; ++j) {csv << ",h" << j;}
  csv << "\n";
  auto const write = [&] (Real const t, bool const node, VectorF const & x, VectorU const & u) {
    csv << t << "," << node;
    auto const T{problem->template thrust<Real>(x, u)};
    for (Integer i{0}; i < K; ++i) {
      Vector6 const cart{problem->model().template cartesian<Real>(x, i)};
      Real const phase{x(i*Problem::SIZE + Problem::ANGLE) - x(Problem::ANGLE)}; // from satellite 0
      csv << "," << (cart.head<3>().norm()*LENGTH - R_EARTH) << "," << phase << "," << T.template segment<3>(3*i).norm()
          << "," << T(3*i) << "," << T(3*i + 1) << "," << T(3*i + 2);
    }
    for (Integer i{0}; i < K; ++i) {
      Vector6 const cart{problem->model().template cartesian<Real>(x, i)};
      for (Integer c{0}; c < 6; ++c) {csv << "," << cart(c);}
    }
    auto const P{problem->template perturbations<Real>(x)};
    for (Integer c{0}; c < 3*K; ++c) {csv << "," << P(c);}
    for (Integer j{0}; j < U; ++j) {csv << "," << u(j);}
    for (Integer j{0}; j < N; ++j) {csv << "," << x(j);}
    auto const h{problem->template invariants<Real>(x, t)};
    for (Integer j{0}; j < M; ++j) {csv << "," << h(j);}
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
      for (Integer j{0}; j < 3; ++j) {x_s += tableau.A(s, j)*z.template segment<N>(nlp.K_index(k, j));}
      bool const last{s == 2};
      write(t_k + tableau.c(s)*h, last, last ? nlp.x(z, k + 1) : x_s, u_k);
      h_max_stages = std::max(h_max_stages, problem->template invariants<Real>(x_s, t_k + tableau.c(s)*h).template lpNorm<Eigen::Infinity>());
    }
  }

  std::ofstream json(dir / (name + ".json"));
  json.precision(17);
  json << "{\"name\": \"" << name << "\", \"problem\": \"" << problem->name() << "\", \"j2_scale\": " << j2_stop << ", \"status\": " << static_cast<int>(status)
       << ", \"succeeded\": " << (status == Ipopt::Solve_Succeeded ? "true" : "false") << ", \"cost\": " << J
       << ", \"iterations\": " << history.size() << ", \"iterations_kepler\": " << history_kepler.size() << ", \"iterations_continuation\": " << iterations_continuation << ", \"cost_kepler\": " << J_kepler << ", \"seconds\": " << seconds << ", \"intervals\": " << intervals
       << ", \"t_end\": " << t_end << ", \"tolerance\": " << options.numerics.at("tol") << ", \"satellites\": " << K
       << ", \"states\": " << N << ", \"controls\": " << U << ", \"invariants\": " << M
       << ", \"variables\": " << nlp.variables_number() << ", \"max_stage_invariant\": " << h_max_stages
       << ", \"length_km\": " << LENGTH << ", \"time_s\": " << TIME << ", \"acceleration_ms2\": " << ACCELERATION
       << ", \"thrust_max\": " << scenario.thrust_max << ", \"insertion_altitude_km\": 350, \"altitude_km\": 550, \"altitude_min_km\": 300"
       << ", \"inclination_deg\": 53, \"raan\": " << scenario.insertion.raan << ", \"latitude\": " << scenario.insertion.latitude
       << ", \"release_deg\": 0.2, \"slot_deg\": " << 360.0/K << "}\n";
  std::cout << name << ": " << (status == Ipopt::Solve_Succeeded ? "optimal" : "NOT converged") << ", J = " << J << ", "
            << history.size() << " iterations, " << seconds << " s, max invariant violation on the stages = " << h_max_stages
            << "\nSolution written to " << std::filesystem::absolute(dir) << std::endl;
  return status == Ipopt::Solve_Succeeded ? 0 : 1;
}
