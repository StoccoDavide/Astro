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
//   example_constellation <output_dir> [options]
//
//   --days=10            horizon, in days
//   --intervals=6        collocation intervals per operational orbit
//   --mass=300 --thrust-mN=60 --isp=1500   spacecraft (kg, mN, s)
//   --j2-steps=0.5,1     J2 continuation (the last step adds the drag, unless --drag-steps)
//   --drag-steps=a,b     drag continuation after the full J2
//   --thrust-steps=a,b   Keplerian problem first with the thrust bound times a, b, ... (then the bound)
//   --node-path          thrust bound at the mesh nodes only (default: at every stage point)
//   --path-first         solve the Keplerian problem with the bound at the nodes first
//   --osculating-j2      full osculating J2 (default: the planning model without its in-plane
//                        short-period terms)
//   --opt-tol=1e-10 --acceptable-tol=1e-9 --max-iter=3000 --loose   IPOPT termination
//   --linear-solver=ma57 IPOPT linear solver (ma57 loads HSL from $IPOPT_HSLLIB; or mumps)
//   --no-scaling --dense --check-guess
//
// Each solve of the continuation (Keplerian, J2 steps, J2 and drag) warm-starts from the previous
// one and is written as its own files: a CSV file (one row per mesh node and stage point) and a
// JSON summary, in nondimensional units: the length unit is the radius of
// the operational orbit (6928.137 km), the time unit the inverse of its mean motion (913.4 s).

#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>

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
  * released 0.2 degrees apart (about 23 km) and their slots are 60 degrees apart. Each satellite has
  * 300 kg and a 60 mN Hall thruster with a specific impulse of 1500 s (about 0.9 kW): a thrust
  * acceleration of at most 0.2 mm/s^2, never below 300 km. J2, and
  * the drag of an exponential atmosphere (3.7e-12 kg/m^3 at 400 km, scale height 58.5 km, rotating
  * with the Earth) on a ballistic coefficient C_D A/m = 0.02 m^2/kg.
  */
  struct Scenario
  {
    ReferenceOrbit insertion{1.0, radius_of(350.0), 53.0*DEG, 0.3, 0.2};
    Real radius{radius_of(550.0)};
    Real radius_min{radius_of(300.0)};
    Real mass{300.0};                    // kg
    Real thrust{0.060};                  // N, Hall thruster (SPT-70 class)
    Real isp{1500.0};                    // s
    Real thrust_max{thrust/mass/ACCELERATION}; // nondimensional acceleration bound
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
  * \f$ \sigma(t) \f$; the last satellite (which drifts furthest ahead) rises slowly over most of the
  * horizon (from a tenth of it, so that the thrust of the guess stays within the bound: about 0.8 of
  * it for the 14-day deployment, see --check-guess); every other satellite is on the circular orbit whose mean motion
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
      auto const [r, r_dot] = smooth_step(t, 0.10*this->m_t_end, 0.9*this->m_t_end);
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
  Scenario scenario;
  Real days{10.0};
  Integer intervals_per_orbit{6};
  bool check_guess{false}, stage_path{true}, mean_j2{true}, strict{true}, sparse{true}, path_first{false}, scaling{true};
  std::vector<Real> j2_steps{0.5, 1.0}; // J2 continuation (the last step adds the drag)
  std::vector<Real> drag_steps;          // optional drag continuation after the full J2 (no drag in the J2 steps)
  std::vector<Real> thrust_steps;        // optional continuation of the Keplerian problem on the thrust bound (factors > 1)
  Real thrust_factor{1.0};               // factor of the thrust bound of the current step
  Real opt_tol{1.0e-10}, acc_tol{1.0e-9}; // optimality tolerance and acceptable level (feasibility always 1e-10)
  Integer max_iter{3000};
  std::string linear_solver{"ma57"};     // IPOPT linear solver: ma57 (HSL), or mumps
  for (Integer k{2}; k < argc; ++k) {
    std::string const arg{argv[k]};
    auto const value = [&arg] () {return arg.substr(arg.find('=') + 1);};
    if (arg.starts_with("--days=")) {days = std::stod(value());}
    else if (arg.starts_with("--intervals=")) {intervals_per_orbit = std::stoi(value());}
    else if (arg.starts_with("--mass=")) {scenario.mass = std::stod(value());}
    else if (arg.starts_with("--thrust-mN=")) {scenario.thrust = 1.0e-3*std::stod(value());}
    else if (arg.starts_with("--isp=")) {scenario.isp = std::stod(value());}
    else if (arg.starts_with("--j2-steps=")) {
      j2_steps.clear(); std::stringstream ss(value()); std::string item;
      while (std::getline(ss, item, ',')) {j2_steps.push_back(std::stod(item));}
    }
    else if (arg == "--node-path") {stage_path = false;}
    else if (arg == "--dense") {sparse = false;}
    else if (arg == "--no-scaling") {scaling = false;}
    else if (arg == "--path-first") {path_first = true;}
    else if (arg.starts_with("--opt-tol=")) {opt_tol = std::stod(value());}
    else if (arg.starts_with("--acceptable-tol=")) {acc_tol = std::stod(value());}
    else if (arg.starts_with("--max-iter=")) {max_iter = std::stoi(value());}
    else if (arg.starts_with("--linear-solver=")) {linear_solver = value();}
    else if (arg.starts_with("--thrust-steps=")) {
      thrust_steps.clear(); std::stringstream ss(value()); std::string item;
      while (std::getline(ss, item, ',')) {thrust_steps.push_back(std::stod(item));}
    }
    else if (arg.starts_with("--drag-steps=")) {
      drag_steps.clear(); std::stringstream ss(value()); std::string item;
      while (std::getline(ss, item, ',')) {drag_steps.push_back(std::stod(item));}
    }
    else if (arg == "--osculating-j2") {mean_j2 = false;}
    else if (arg == "--loose") {strict = false;}
    else if (arg == "--check-guess") {check_guess = true;}
    else {std::cerr << "unknown option " << arg << std::endl; return 2;}
  }
  scenario.thrust_max = scenario.thrust/scenario.mass/ACCELERATION;
  scenario.environment.j2_mean_inplane = mean_j2;
  std::filesystem::create_directories(dir);

  using Problem = PlaneDeployment<QUATERNIONIC, K>;
  using VectorF = Problem::VectorF;
  using VectorU = Problem::VectorU;
  using NLP = Sandals::Collocation<Real, 3, Problem::Sizes::N, Problem::Sizes::U, Problem::Sizes::M>;
  constexpr Integer N{Problem::Sizes::N}, U{Problem::Sizes::U}, M{Problem::Sizes::M};
  Real const orbits{days*86400.0/(PIMUL2*TIME)};
  Real const t_end{orbits*PIMUL2};
  Integer const intervals{static_cast<Integer>(std::round(orbits*intervals_per_orbit))};
  auto const make_problem = [&] (Environment const & env) {
    return std::make_shared<Problem>(Model<QUATERNIONIC, K>(1.0), scenario.insertion, scenario.radius,
      env, scenario.release, scenario.slots, thrust_factor*scenario.thrust_max, scenario.radius_min, t_end);
  };
  auto const problem{make_problem(scenario.environment)};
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
    // Largest thrust of the guess relative to the bound (the path rows are |T_i|^2/Tmax^2)
    Real thrust_peak{0.0}, t_peak{0.0};
    for (Integer k{0}; k <= 2000; ++k) {
      Real const t{t_end*k/2000.0};
      Real const peak{std::sqrt(problem->path<Real>(guess(t), guess.controls(t), t).head<K>().maxCoeff())};
      if (peak > thrust_peak) {thrust_peak = peak; t_peak = t;}
    }
    std::cout << "largest thrust of the guess: " << thrust_peak << " times the bound, at " << t_peak/t_end << " of the horizon\n";
    return 0;
  }

  // Strict tolerances: every termination criterion of IPOPT at 1e-10, acceptable termination off
  Sandals::RadauIIA5Tableau<Real> const tableau;
  Sandals::IpoptOptions options;
  options.integers["print_level"] = 5;
  options.strings["sb"] = "yes";
  options.integers["max_iter"] = max_iter;
  options.numerics["tol"] = opt_tol;
  options.strings["linear_solver"] = linear_solver;
  // The HSL library (e.g., the CoinHSL libcoinhsl.dylib) is loaded at run time from IPOPT_HSLLIB
  if (char const * hsl{std::getenv("IPOPT_HSLLIB")}) {options.strings["hsllib"] = hsl;}
  if (linear_solver == "ma57") {options.integers["ma57_pivot_order"] = 4;} // METIS ordering: 5x faster factorizations here
  options.numerics["mumps_pivtol"] = 1.0e-4; // used only with MUMPS
  options.integers["mumps_mem_percent"] = 5000; // no reallocation of the MUMPS workspace (MUMPS only)
  if (strict) {
    // feasibility and complementarity at 1e-10; the optimality may stop at 1e-9 when it stalls there
    // for 10 iterations (without any acceptable level, the end game can fall into the restoration phase)
    options.numerics["constr_viol_tol"] = 1.0e-10;
    options.numerics["compl_inf_tol"]   = 1.0e-10;
    options.numerics["acceptable_tol"]  = acc_tol;
    options.numerics["acceptable_constr_viol_tol"] = 1.0e-10;
    options.numerics["acceptable_compl_inf_tol"]   = 1.0e-10;
    options.integers["acceptable_iter"] = 10;
  } else {
    options.numerics["acceptable_tol"] = 1.0e-8;
  }
  auto const start{std::chrono::steady_clock::now()};

  // Solution of one step at the nodes and at the stage points (CSV) and its summary (JSON)
  auto const write_solution = [&] (std::string const & name, std::shared_ptr<Problem> const & prob, NLP const & nlp,
    Environment const & env, Real const j2_scale, bool const at_stages, Ipopt::ApplicationReturnStatus const status, Real const J,
    std::vector<Sandals::IpoptIteration> const & history, Real const step_seconds) {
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
      auto const T{prob->template thrust<Real>(x, u)};
      for (Integer i{0}; i < K; ++i) {
        Vector6 const cart{prob->model().template cartesian<Real>(x, i)};
        Real const phase{x(i*Problem::SIZE + Problem::ANGLE) - x(Problem::ANGLE)}; // from satellite 0
        csv << "," << (cart.head<3>().norm()*LENGTH - R_EARTH) << "," << phase << "," << T.template segment<3>(3*i).norm()
            << "," << T(3*i) << "," << T(3*i + 1) << "," << T(3*i + 2);
      }
      for (Integer i{0}; i < K; ++i) {
        Vector6 const cart{prob->model().template cartesian<Real>(x, i)};
        for (Integer c{0}; c < 6; ++c) {csv << "," << cart(c);}
      }
      auto const P{prob->template perturbations<Real>(x)};
      for (Integer c{0}; c < 3*K; ++c) {csv << "," << P(c);}
      for (Integer j{0}; j < U; ++j) {csv << "," << u(j);}
      for (Integer j{0}; j < N; ++j) {csv << "," << x(j);}
      auto const h{prob->template invariants<Real>(x, t)};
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
        h_max_stages = std::max(h_max_stages, prob->template invariants<Real>(x_s, t_k + tableau.c(s)*h).template lpNorm<Eigen::Infinity>());
      }
    }
    std::ofstream json(dir / (name + ".json"));
    json.precision(17);
    json << "{\"name\": \"" << name << "\", \"problem\": \"" << prob->name() << "\", \"j2_scale\": " << j2_scale
         << ", \"drag\": " << (env.drag != 0.0 ? "true" : "false") << ", \"j2_mean_inplane\": " << (env.j2_mean_inplane ? "true" : "false")
         << ", \"stage_path\": " << (at_stages ? "true" : "false") << ", \"sparse\": " << (sparse ? "true" : "false") << ", \"strict\": " << (strict ? "true" : "false")
         << ", \"status\": " << static_cast<int>(status) << ", \"succeeded\": " << (status == Ipopt::Solve_Succeeded || status == Ipopt::Solved_To_Acceptable_Level ? "true" : "false") << ", \"acceptable\": " << (status == Ipopt::Solved_To_Acceptable_Level ? "true" : "false")
         << ", \"cost\": " << J << ", \"iterations\": " << history.size() << ", \"seconds\": " << step_seconds
         << ", \"elapsed\": " << std::chrono::duration<Real>(std::chrono::steady_clock::now() - start).count()
         << ", \"intervals\": " << intervals << ", \"intervals_per_orbit\": " << intervals_per_orbit << ", \"days\": " << days
         << ", \"orbits\": " << orbits << ", \"t_end\": " << t_end << ", \"tolerance\": " << options.numerics.at("tol") << ", \"acceptable_tol\": " << acc_tol
         << ", \"satellites\": " << K << ", \"states\": " << N << ", \"controls\": " << U << ", \"invariants\": " << M
         << ", \"variables\": " << nlp.variables_number() << ", \"constraints\": " << nlp.constraints_number()
         << ", \"max_stage_invariant\": " << h_max_stages
         << ", \"length_km\": " << LENGTH << ", \"time_s\": " << TIME << ", \"acceleration_ms2\": " << ACCELERATION
         << ", \"thrust_max\": " << thrust_factor*scenario.thrust_max << ", \"mass_kg\": " << scenario.mass << ", \"thrust_N\": " << scenario.thrust
         << ", \"isp_s\": " << scenario.isp << ", \"insertion_altitude_km\": 350, \"altitude_km\": 550, \"altitude_min_km\": 300"
         << ", \"inclination_deg\": 53, \"raan\": " << scenario.insertion.raan << ", \"latitude\": " << scenario.insertion.latitude
         << ", \"release_deg\": 0.2, \"slot_deg\": " << 360.0/K << ", \"ipopt\": [";
    for (std::size_t e{0}; e < history.size(); ++e) {
      json << (e ? ", " : "") << "[" << history[e].iteration << ", " << history[e].objective << ", " << history[e].primal_infeasibility
           << ", " << history[e].dual_infeasibility << "]";
    }
    json << "]}\n";
    std::cout << name << ": " << (status == Ipopt::Solve_Succeeded ? "optimal" : status == Ipopt::Solved_To_Acceptable_Level ? "acceptable" : "NOT converged") << ", J = " << J << ", "
              << history.size() << " iterations, " << step_seconds << " s, max invariant violation on the stages = " << h_max_stages << std::endl;
  };

  // One solve, warm-started from the previous one (its iterate, and its multipliers when the NLP has
  // the same size), or from the guess for the first one; written as <name>.csv/json
  Eigen::VectorXd z_warm;
  Sandals::IpoptResult previous;
  auto const solve_step = [&] (std::string const & name, Environment const & env, Real const j2_scale, bool const at_stages) {
    std::cout << "=== " << name << " ===" << std::endl;
    auto const prob{make_problem(env)};
    prob->thrust_at_stages(at_stages);
    NLP nlp(prob, tableau, intervals);
    nlp.enable_scaling(scaling); // by the nominal magnitudes of the problem (radius, thrust bound, horizon)
    if (sparse) {nlp.enable_sparsity();}
    if (at_stages) {nlp.enable_stage_path();}
    if (z_warm.size() == 0) {
      std::function<VectorF(Real const)> const x_guess{[&guess] (Real const t) -> VectorF {return guess(t);}};
      std::function<VectorU(Real const)> const u_guess{[&guess] (Real const t) -> VectorU {return guess.controls(t);}};
      nlp.guess(x_guess, u_guess);
    } else {
      nlp.guess(z_warm);
    }
    auto const step_start{std::chrono::steady_clock::now()};
    Sandals::IpoptResult const result{Sandals::ipopt_solve(nlp, options, z_warm.size() == 0 ? nullptr : &previous)};
    Real const step_seconds{std::chrono::duration<Real>(std::chrono::steady_clock::now() - step_start).count()};
    Real const J{result.objective*prob->cost_scale()}; // the physical thrust effort
    if (!result.acceptable() && result.z.size() == nlp.variables_number()) {nlp.guess(result.z);} // write the last iterate
    write_solution(name, prob, nlp, env, j2_scale, at_stages, result.status, J, result.history, step_seconds);
    z_warm = nlp.guess();
    previous = result;
    return result.acceptable(); // a step that did not converge does not start the next one
  };

  // Keplerian problem from the guess, then J2 in steps, each warm-started from the previous one;
  // the last step has the full environment (J2 and drag)
  // With --path-first, the Keplerian problem is first solved with the thrust bound at the nodes only,
  // which is easier, and then with the bound at every stage point, warm-started from it
  if (path_first && stage_path && !solve_step("step0a_kepler_nodes", Environment{}, 0.0, false)) {return 1;}
  for (Real const factor : thrust_steps) { // a larger thrust bound first, then tighter ones
    thrust_factor = factor;
    if (!solve_step("step0_kepler_thrust_" + std::to_string(factor).substr(0, 4), Environment{}, 0.0, stage_path)) {return 1;}
  }
  thrust_factor = 1.0;
  if (!solve_step("step0_kepler", Environment{}, 0.0, stage_path)) {return 1;}
  for (std::size_t e{0}; e < j2_steps.size(); ++e) {
    bool const last{e + 1 == j2_steps.size()};
    Environment env{scenario.environment};
    env.j2 *= j2_steps[e];
    if (!last || !drag_steps.empty()) {env.drag = 0.0;}
    std::string const name{last ? std::string("deployment") : "step" + std::to_string(e + 1) + "_j2_" + std::to_string(j2_steps[e]).substr(0, 4)};
    if (!solve_step(name, env, j2_steps[e], stage_path)) {return 1;}
  }
  for (std::size_t e{0}; e < drag_steps.size(); ++e) {
    Environment env{scenario.environment};
    env.drag *= drag_steps[e];
    bool const last{e + 1 == drag_steps.size()};
    std::string const name{last ? std::string("deployment") : "step_drag_" + std::to_string(drag_steps[e]).substr(0, 4)};
    if (!solve_step(name, env, 1.0, stage_path)) {return 1;}
  }
  std::cout << "Solution written to " << std::filesystem::absolute(dir) << std::endl;
  return 0;
}
