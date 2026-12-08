/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *\
 * Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                      *
 *                                                                                               *
 * The Astro project is distributed under the BSD 2-Clause License.                              *
 *                                                                                               *
 * Davide Stocco                                                               Enrico Bertolazzi *
 * University of Trento                                                     University of Trento *
 * e-mail: davide.stocco@unitn.it                             e-mail: enrico.bertolazzi@unitn.it *
\* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

// A PROBA-3-class solar coronagraph formation on its eccentric orbit (600 x 60,530 km, 59 deg),
// solved as one optimal control problem over a multi-orbit campaign of free flight, acquisition and
// science (the occulter 144 m sunward of the coronagraph), with a 20-minute resize of the baseline
// in a chosen orbit (Astro::Formation::InertialAlignment). Usage:
//
//   example_proba3_ocp <output_dir> [--formulation=A|Afuel|Acart|B1|B2] [--model=M0|M1] [--NE=120]
//                      [--orbits=2] [--resize-orbit=2] [--resize-min=20] [--cold] [--hold-perigee] [--no-entry]
//                      [--tol=1e-8] [--max-iter=3000] [--loose] [--penalty=1e4] [--stage-path] [--stage-only]
//                      [--coarse=NE] [--warm=<dir>] [--ipopt=name:value]
//
// Formulations: A, the index-2 DAE in quaternionic elements; Acart, the same DAE in Cartesian
// coordinates; B1, an ODE with the alignment as path equalities at the mesh nodes; B2, an ODE with
// a quadratic penalty of the alignment. Models: M0 two-body, M1 with J2. The mesh is uniform in the
// eccentric anomaly (NE intervals per orbit), each phase meshed separately, with 20 intervals in
// each resize window. --cold starts from the free-flight orbits (no alignment in the guess);
// --hold-perigee joins the first two science windows through perigee (the negative check);
// --stage-path imposes the thrust bounds also at the stage points; --stage-only imposes them (mixed
// constraints) at the stage points only (a lower cost, slower to converge: warm start it from a
// --stage-path solution); the separation (a pure state constraint) is at the nodes; Afuel is A with
// the fuel cost (and --stage-path); --coarse=NE first solves a coarser
// mesh; --warm=<dir> starts from a previous solution; --ipopt=name:value sets any IPOPT option (its type
// is inferred from the value). Output:
// <output_dir>/nodes.csv (one row per node and stage point), <output_dir>/multipliers.csv (the
// multipliers of the thrust bounds, of the fuel slacks and of the separation, same rows) and
// <output_dir>/summary.json.

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "Astro/InertialFormation.hh"
#include <Sandals/Collocation.hh>
#include <Sandals/Ipopt.hh>
#include <Sandals/RungeKutta/RadauIIA5.hh>

using namespace Astro;
using namespace Astro::Formation;

namespace
{
  // Units: length a = 36,942.96 km (semi-major axis), time 1/n, acceleration a n^2
  Real const A_KM{36942.96};
  Real const MU_EARTH{398600.4418};                            // km^3/s^2
  Real const TIME_S{std::sqrt(Power3(A_KM)/MU_EARTH)};         // s per time unit
  Real const ACC_MS2{1000.0*MU_EARTH/(A_KM*A_KM)};             // m/s^2 per acceleration unit
  Real const LENGTH_M{1000.0*A_KM};                            // m per length unit
  Real const HOUR{3600.0/TIME_S};                              // time units per hour
  Real const ECC{0.8111};
  Real const DEG{PI/180.0};

  // Eccentric anomaly (unwrapped) of the reference orbit at the time t (perigee at t = 0)
  Real eccentric_anomaly(Real const t)
  {
    Real E{t};
    for (Integer k{0}; k < 50; ++k) {
      Real const dE{(E - ECC*std::sin(E) - t)/(1.0 - ECC*std::cos(E))};
      E -= dE;
      if (std::abs(dE) < 1.0e-15) {break;}
    }
    return E;
  }

  // Unwrapped true anomaly from the unwrapped eccentric anomaly
  Real true_anomaly(Real const E)
  {
    Real const beta{ECC/(1.0 + std::sqrt(1.0 - ECC*ECC))};
    return E + 2.0*std::atan2(beta*std::sin(E), 1.0 - beta*std::cos(E));
  }

  // Cartesian state on the reference orbit (a = 1, mu = 1) at the mean anomaly M
  Vector6 on_orbit(Real const M)
  {
    Real const E{eccentric_anomaly(M)};
    Vector6 kepl;
    kepl << 1.0, ECC, 59.0*DEG, 145.0*DEG, 188.0*DEG, true_anomaly(E);
    return Conversions::keplerian_to_cartesian<Real>(kepl, 1.0);
  }

  // Cartesian state at the time t_y + dt of the Keplerian orbit (mu = 1) through the state y at t_y
  Vector6 kepler_propagate(Vector6 const & y, Real const dt)
  {
    Vector6 kepl{Conversions::cartesian_to_keplerian(y, 1.0)};
    Real const e{kepl(1)};
    Real const M{Conversions::eccentric_to_mean_anomaly<Real>(Conversions::true_to_eccentric_anomaly<Real>(kepl(5), e), e)};
    Real const E{Conversions::mean_to_eccentric_anomaly<Real>(M + dt/std::sqrt(Power3(kepl(0))), e, 30)};
    kepl(5) = Conversions::eccentric_to_true_anomaly<Real>(E, e);
    return Conversions::keplerian_to_cartesian<Real>(kepl, 1.0);
  }

  struct Options
  {
    std::string formulation{"A"};
    std::string model{"M0"};
    Integer NE{120};
    Integer orbits{2};
    Integer resize_orbit{2}; // the orbit of the shrink and expand (the spec has 3 of 5; 2 of 2 keeps every feature)
    bool cold{false};
    bool hold_perigee{false};
    bool no_entry{false}; // drop the zero alignment rate at the entry of the science windows
    Real tol{1.0e-8}; // the relative equations, (f(x_O) - f(x_C))/epsilon, have a rounding floor of about 1e-9
    Real penalty{1.0e4};
    Real resize_min{20.0};
    Integer max_iter{3000};
    bool stage_path{false}; // impose the path constraints (thrust bounds) also at the stage points
    bool stage_only{false}; // the thrust bounds at the stage points only
    bool strict{true}; // only an optimal solution at the tolerance (--loose: also an acceptable one)
    Integer coarse{0};       // mesh continuation: NE of the coarse mesh (0: none)
    std::string warm;        // warm start: the directory of a previous solution
    std::map<std::string, Real> numerics;      // extra IPOPT options (--ipopt=name:value)
    std::map<std::string, Integer> integers;
    std::map<std::string, std::string> strings;
  };

  // Stores an IPOPT option given as name:value; the type is inferred from the value (an integer if
  // it parses fully as one, a real if it parses fully as a number, a string otherwise)
  void ipopt_option(Options & opt, std::string const & text)
  {
    auto const colon{text.find(':')};
    if (colon == std::string::npos) {throw std::invalid_argument("--ipopt expects name:value, got " + text);}
    std::string const name{text.substr(0, colon)}, value{text.substr(colon + 1)};
    std::size_t used{0};
    try {
      Integer const i{std::stoi(value, &used)};
      if (used == value.size()) {opt.integers[name] = i; return;}
    } catch (std::exception const &) {}
    try {
      Real const r{std::stod(value, &used)};
      if (used == value.size()) {opt.numerics[name] = r; return;}
    } catch (std::exception const &) {}
    opt.strings[name] = value;
  }

  struct Phase {std::string name; Real start; Real end; Integer kind;}; // kind: 0 free, 1 acquisition, 2 science, 3 resize

  /**
  * The campaign: in orbit k (from its perigee at k P), free flight until 4.815 h, acquisition until
  * 6.815 h, science until 12.815 h. In the resize orbit (default 2 of 2) the science is split by the shrink (from
  * 8.815 h) and the expand (from 10.148 h) windows. The horizon ends with the last science window.
  */
  std::vector<Phase> campaign(Options const & opt) // NOLINT
  {
    std::vector<Phase> phases;
    Real const P{PIMUL2};
    Real const w{opt.resize_min/60.0*HOUR};
    Real t{0.0};
    for (Integer k{0}; k < opt.orbits; ++k) {
      Real const t0{k*P};
      std::string const o{std::to_string(k + 1)};
      phases.push_back({"F" + o, t, t0 + 4.815*HOUR, 0});
      phases.push_back({"A" + o, t0 + 4.815*HOUR, t0 + 6.815*HOUR, 1});
      if (k == opt.resize_orbit - 1) {
        phases.push_back({"S" + o + "a", t0 + 6.815*HOUR, t0 + 8.815*HOUR, 2});
        phases.push_back({"S" + o + "b", t0 + 8.815*HOUR, t0 + 8.815*HOUR + w, 3});
        phases.push_back({"S" + o + "c", t0 + 8.815*HOUR + w, t0 + 10.148*HOUR, 2});
        phases.push_back({"S" + o + "d", t0 + 10.148*HOUR, t0 + 10.148*HOUR + w, 3});
        phases.push_back({"S" + o + "e", t0 + 10.148*HOUR + w, t0 + 12.815*HOUR, 2});
      } else {
        phases.push_back({"S" + o, t0 + 6.815*HOUR, t0 + 12.815*HOUR, 2});
      }
      t = t0 + 12.815*HOUR;
    }
    return phases;
  }

  // Mesh uniform in the eccentric anomaly within each phase (NE intervals per orbit), with 20
  // intervals in each resize window
  Eigen::VectorXd make_mesh(std::vector<Phase> const & phases, Integer const NE)
  {
    std::vector<Real> nodes{0.0};
    for (Phase const & ph : phases) {
      Real const Ea{eccentric_anomaly(ph.start)}, Eb{eccentric_anomaly(ph.end)};
      Integer const n{ph.kind == 3 ? 20 : std::max<Integer>(1, static_cast<Integer>(std::round((Eb - Ea)/PIMUL2*NE)))};
      for (Integer j{1}; j <= n; ++j) {
        Real const E{Ea + (Eb - Ea)*j/n};
        nodes.push_back(j == n ? ph.end : E - ECC*std::sin(E));
      }
    }
    return Eigen::Map<Eigen::VectorXd>(nodes.data(), static_cast<Eigen::Index>(nodes.size()));
  }

  // Smooth step from 0 to 1 over [a, b], and its derivative
  std::pair<Real, Real> smooth(Real const t, Real const a, Real const b)
  {
    Real const tau{std::clamp((t - a)/(b - a), 0.0, 1.0)};
    return {tau*tau*(3.0 - 2.0*tau), 6.0*tau*(1.0 - tau)/(b - a)};
  }

  template <Coordinates C, Treatment X, Objective K = Objective::ENERGY>
  int run(Options const & opt, std::filesystem::path const & dir)
  {
    using Problem = InertialAlignment<C, X, K>;
    using VectorF = typename Problem::VectorF;
    using VectorU = typename Problem::VectorU;
    constexpr Integer N{Problem::Sizes::N}, U{Problem::Sizes::U}, M{Problem::Sizes::M}, S{Problem::S};

    std::vector<Phase> const phases{campaign(opt)};
    Real const t_end{phases.back().end};
    AlignmentData data;
    data.baseline = 144.0/LENGTH_M;
    data.resized = 100.0/LENGTH_M;
    data.mass_c = 340.0;
    data.mass_o = 200.0;
    data.force_c = 1.0/ACC_MS2;  // 1 N in kg times the acceleration unit
    data.force_o = 0.01/ACC_MS2; // 10 mN
    data.distance_min = 50.0/LENGTH_M;
    data.distance_max = 15000.0/LENGTH_M;
    data.penalty = opt.penalty;
    data.trust = 1.0e-3;     // box on the coronagraph's elements around their initial values
    data.c_nominal = 1.0e-3; // typical change of the coronagraph's states (variable scaling)
    std::vector<Real> resize_starts;
    for (Phase const & ph : phases) {
      if (ph.kind == 2 || ph.kind == 3) {
        if (!data.science.empty() && std::abs(data.science.back().second - ph.start) < 1.0e-12) {data.science.back().second = ph.end;}
        else {data.science.push_back({ph.start, ph.end});}
      }
      if (ph.kind == 3) {resize_starts.push_back(ph.start);}
    }
    data.entry_rate = !opt.no_entry;
    data.mixed_at_stages = opt.stage_only; // the thrust bounds at the stage points only
    if (opt.hold_perigee && data.science.size() >= 2) { // join the first two science windows through perigee
      data.science[0].second = data.science[1].second;
      data.science.erase(data.science.begin() + 1);
    }
    Real const w{opt.resize_min/60.0*HOUR};
    if (resize_starts.size() == 2) {data.resize = {{{resize_starts[0], resize_starts[0] + w}, {resize_starts[1], resize_starts[1] + w}}};}

    // Sun direction: 2027-03-20 00:00 TT, 9939.5 days after J2000.0
    Ephemeris::SunAnalytic const sun(9939.5, TIME_S);
    Constellation::Environment environment;
    if (opt.model == "M1") {environment.j2 = 1.08262668e-3; environment.planet_radius = 6378.137/A_KM;}

    // The occulter aligned at the baseline L (rate L_dot) with the coronagraph state c at the time t
    auto const aligned = [&] (Real const t, Vector6 const & c, Real const L, Real const L_dot) {
      Vector6 o{c};
      o.head<3>() += L*sun.direction<Real>(t);
      o.tail<3>() += L*sun.rate<Real>(t) + L_dot*sun.direction<Real>(t);
      return o;
    };
    // Free occulter: the Keplerian orbit through the aligned state at the next science entry (the last
    // one after the horizon's last entry), so that without thrust it arrives in formation
    auto const free_occulter = [&] (Real const t) -> Vector6 {
      Real t_e{data.science.back().first};
      for (auto it{data.science.rbegin()}; it != data.science.rend(); ++it) {if (it->first >= t) {t_e = it->first;}}
      return kepler_propagate(aligned(t_e, on_orbit(t_e), data.baseline, 0.0), t - t_e);
    };

    // Initial states: the coronagraph at perigee; the occulter on the ballistic arc that reaches the
    // formation at the first science entry (about 600 m behind at perigee, closing at 0.5 m/s)
    Vector6 const cart_c{on_orbit(0.0)}, cart_o{free_occulter(0.0)};
    auto const problem{std::make_shared<Problem>(data, sun, environment, cart_c, cart_o, t_end)};
    Eigen::VectorXd const mesh{make_mesh(phases, opt.NE)};

    // Guess: the coronagraph on its Keplerian orbit; the occulter free in free flight, on the alignment
    // in science, blended with smooth steps in the acquisitions and in the first two hours after each
    // science window (unless cold)
    Real const dL{data.resized - data.baseline};
    bool const resizing{resize_starts.size() == 2};
    auto const shape = [&] (Real const t) { // resize parameters (s1, s1', s2, s2') and the baseline (L, L')
      auto const [s1, s1_dot] = resizing ? smooth(t, data.resize[0].first, data.resize[0].second) : std::pair<Real, Real>{0.0, 0.0};
      auto const [s2, s2_dot] = resizing ? smooth(t, data.resize[1].first, data.resize[1].second) : std::pair<Real, Real>{0.0, 0.0};
      return std::array<Real, 6>{s1, s1_dot, s2, s2_dot, data.baseline + (s1 - s2)*dL, (s1_dot - s2_dot)*dL};
    };
    auto const occulter = [&] (Real const t) -> Vector6 {
      Vector6 const c{on_orbit(t)}, o_free{free_occulter(t)};
      auto const sh{shape(t)};
      Real const L{sh[4]}, L_dot{sh[5]};
      Vector6 o{o_free};
      if (!opt.cold) {
        Vector6 const o_al{aligned(t, c, L, L_dot)};
        for (Phase const & ph : phases) {
          if (t < ph.start || t > ph.end) {continue;}
          if (ph.kind >= 2) {o = o_al;}
          else if (ph.kind == 1) {
            auto const [b, b_dot] = smooth(t, ph.start, ph.end);
            o = (1.0 - b)*o_free + b*o_al;
            o.tail<3>() += b_dot*(o_al.head<3>() - o_free.head<3>());
          }
        }
        for (auto const & [a, e] : data.science) { // release: onto the free arc in two hours
          if (t > e && t < e + 2.0*HOUR) {
            Vector6 const o_rel{aligned(t, c, L, L_dot)};
            auto const [b, b_dot] = smooth(t, e, e + 2.0*HOUR);
            o = (1.0 - b)*o_rel + b*o_free;
            o.tail<3>() += b_dot*(o_free.head<3>() - o_rel.head<3>());
          }
        }
      }
      return o;
    };
    // Relative acceleration that the guess needs from the thrust: the second difference of the relative
    // position, minus the difference of the gravity (and perturbing) accelerations
    Real const m_reduced{data.mass_c*data.mass_o/(data.mass_c + data.mass_o)};
    auto const internal_force = [&] (Real const t) -> Vector3 {
      Real const h{1.0e-3};
      auto const rel = [&] (Real const tt) -> Vector3 {Vector6 const o_t{occulter(tt)}, c_t{on_orbit(tt)}; return o_t.head<3>() - c_t.head<3>();};
      Vector6 const c{on_orbit(t)}, o{occulter(t)};
      auto const gravity = [&] (Vector6 const & y) -> Vector3 {Vector3 const r{y.head<3>()}; return -r/Power3(r.norm()) + environment.acceleration<Real>(y, 1.0);};
      // Central second difference, or backward where the stencil would straddle a phase switch
      auto const phase_of = [&] (Real const tt) {
        Integer k{-1};
        for (std::size_t p{0}; p < phases.size(); ++p) {if (tt > phases[p].start && tt <= phases[p].end) {k = static_cast<Integer>(p);}}
        return k;
      };
      bool const central{phase_of(t - h) == phase_of(t + h)};
      Vector3 const second{central ? Vector3((rel(t + h) - 2.0*rel(t) + rel(t - h))/(h*h)) : Vector3((rel(t) - 2.0*rel(t - h) + rel(t - 2.0*h))/(h*h))};
      Vector3 const a_rel{second - (gravity(o) - gravity(c))};
      return m_reduced*a_rel;
    };
    std::function<VectorF(Real const)> const x_guess{[&] (Real const t) -> VectorF {
      Vector6 const c{on_orbit(t)}, o{occulter(t)};
      auto const sh{shape(t)};
      VectorF x{VectorF::Zero()};
      x.template head<2*S>() = problem->relative(problem->model().states({c, o}));
      if constexpr (C == Coordinates::QUATERNIONIC) { // unwrapped fast angle (the offset is small)
        Real const expected{problem->x_ini()(7) + true_anomaly(eccentric_anomaly(t))};
        x(7) = expected + AngleDifference(x(7), expected);
      }
      x.template segment<4>(Problem::SHAPE) << sh[0], sh[1], sh[2], sh[3];
      if constexpr (Problem::DAE) { // the internal force in science
        if (problem->template science<Real>(t) > 0.5) {x.template tail<3>() = internal_force(t);} // zero at the entry node, as the DAE
      }
      return x;
    }};
    std::function<VectorU(Real const)> const u_guess{[&] (Real const t) -> VectorU {
      VectorU u{VectorU::Zero()};
      Vector3 const F{opt.cold ? Vector3::Zero().eval() : internal_force(t)};
      // The coronagraph on its orbit (zero acceleration of its own), the occulter at the relative
      // acceleration F/m_reduced: with the internal force F (lambda in science, eta in free flight)
      // the DAE needs u = F/m_C; the free spacecraft take their accelerations as controls
      if constexpr (Problem::DAE) {
        u.template head<3>() = F/data.mass_c;
        if (problem->template science<Real>(t) < 0.5) {u.template segment<3>(3) = F;}
      } else {
        u.template segment<3>(3) = F/m_reduced;
      }
      for (Integer r{0}; r < 2 && resizing; ++r) { // shape accelerations of the smooth steps
        Real const a{data.resize[r].first}, b{data.resize[r].second}, tau{(t - a)/(b - a)};
        if (tau > 0.0 && tau < 1.0) {u(6 + r) = 6.0*(1.0 - 2.0*tau)/Power2(b - a);}
      }
      if constexpr (Problem::FUEL) { // the thrust bounds just above the absolute values of the guess
        Vector6 const a{problem->template accelerations<Real>(x_guess(t), u, t)};
        Real const fc{data.force_c/data.mass_c}, fo{data.force_o/data.mass_o};
        for (Integer i{0}; i < 6; ++i) {u(Problem::SLACKS + i) = std::abs(a(i))/(i < 3 ? fc : fo) + 1.0e-3;}
      }
      return u;
    }};

    // Solve
    std::cout << "=== proba3 " << opt.formulation << " " << opt.model << " NE=" << opt.NE << (opt.cold ? " cold" : "")
              << (opt.hold_perigee ? " hold-perigee" : "") << (opt.coarse > 0 ? " coarse=" + std::to_string(opt.coarse) : "")
              << (opt.warm.empty() ? "" : " warm=" + opt.warm) << " ===" << std::endl;
    Sandals::RadauIIA5Tableau<Real> const tableau;
    using NLP = Sandals::Collocation<Real, 3, N, U, M>;
    Sandals::IpoptOptions options;
    options.integers["print_level"] = 5;
    options.strings["sb"] = "yes";
    options.integers["max_iter"] = opt.max_iter;
    options.numerics["max_cpu_time"] = 3600.0;
    options.numerics["tol"] = opt.tol;
    // Strict by default; with --loose IPOPT may also stop at an "acceptable" point (1e-5) after 10
    // iterations without progress (reported as such)
    options.numerics["acceptable_tol"] = opt.strict ? opt.tol : 1.0e-5;
    options.integers["acceptable_iter"] = opt.strict ? 0 : 10;
    options.strings["linear_solver"] = "ma57";  // HSL; --ipopt=linear_solver:mumps for MUMPS
    // The HSL library (e.g., the CoinHSL libcoinhsl.dylib) is loaded at run time from IPOPT_HSLLIB
    if (char const * hsl{std::getenv("IPOPT_HSLLIB")}) {options.strings["hsllib"] = hsl;}
    options.integers["ma57_pivot_order"] = 4;   // METIS ordering (MA57 only): much faster factorizations
    options.numerics["mumps_pivtol"] = 1.0e-4;  // used only with MUMPS
    options.strings["mu_strategy"] = "adaptive"; // the monotone barrier wanders in the first iterations
    for (auto const & [k, v] : opt.numerics) {options.numerics[k] = v;}
    for (auto const & [k, v] : opt.integers) {options.integers[k] = v;}
    for (auto const & [k, v] : opt.strings) {options.strings[k] = v;}

    // Guess vector on a mesh: the states at the nodes and, for the stage variables, h x'(t_k + c_i h)
    // by backward differences (Sandals::Collocation::guess() would give each stage the whole increment
    // of the interval, which near perigee is far from the stage derivatives, and the relative equations
    // amplify the mismatch by a/L)
    auto const guess_vector = [&] (NLP const & p, Eigen::VectorXd const & m, std::function<VectorF(Real const)> const & xg,
      std::function<VectorU(Real const)> const & ug) {
      Eigen::VectorXd z0{Eigen::VectorXd::Zero(p.variables_number())};
      for (Integer k{0}; k <= p.intervals(); ++k) {z0.segment<N>(p.x_index(k)) = xg(m(k));}
      for (Integer k{0}; k < p.intervals(); ++k) {
        Real const t_k{m(k)}, h{m(k + 1) - m(k)}, dt{1.0e-4*h};
        for (Integer i{0}; i < 3; ++i) {
          Real const t_i{t_k + tableau.c(i)*h};
          z0.segment<N>(p.K_index(k, i)) = h*(xg(t_i) - xg(t_i - dt))/dt; // backward: never across a switch
        }
        z0.segment<U>(p.u_index(k)) = ug(t_k + 0.5*h);
      }
      return z0;
    };

    // A solution as rows (t, x, u) at the nodes and the stage points, and its interpolant: the states
    // linear between the rows, the controls of the interval (piecewise constant)
    struct Rows {std::vector<Real> t; std::vector<VectorF> x; std::vector<VectorU> u;};
    auto const rows_of = [&] (NLP const & p) {
      Rows r;
      auto const & z{p.guess()};
      auto const & m{p.t_mesh()};
      r.t.push_back(m(0)); r.x.push_back(p.x(z, 0)); r.u.push_back(p.u(z, 0));
      for (Integer k{0}; k < p.intervals(); ++k) {
        Real const h{m(k + 1) - m(k)};
        for (Integer i{0}; i < 3; ++i) {
          VectorF x_s{p.x(z, k)};
          for (Integer j{0}; j < 3; ++j) {x_s += tableau.A(i, j)*z.template segment<N>(p.K_index(k, j));}
          r.t.push_back(m(k) + tableau.c(i)*h); r.x.push_back(i == 2 ? p.x(z, k + 1) : x_s); r.u.push_back(p.u(z, k));
        }
      }
      return r;
    };
    auto const interpolate = [] (std::shared_ptr<Rows const> const & r) {
      auto const locate = [r] (Real const t) {
        auto const it{std::upper_bound(r->t.begin(), r->t.end(), t)};
        std::size_t k{static_cast<std::size_t>(std::clamp<std::ptrdiff_t>(it - r->t.begin(), 1, static_cast<std::ptrdiff_t>(r->t.size()) - 1))};
        return k;
      };
      std::function<VectorF(Real const)> const xs{[r, locate] (Real const t) -> VectorF {
        std::size_t const k{locate(t)};
        Real const a{std::clamp((t - r->t[k - 1])/(r->t[k] - r->t[k - 1]), 0.0, 1.0)};
        return (1.0 - a)*r->x[k - 1] + a*r->x[k];
      }};
      std::function<VectorU(Real const)> const us{[r, locate] (Real const t) -> VectorU {return r->u[locate(t)];}};
      return std::pair{xs, us};
    };

    auto const start{std::chrono::steady_clock::now()};
    std::function<VectorF(Real const)> xg{x_guess};
    std::function<VectorU(Real const)> ug{u_guess};
    Integer iterations_coarse{0};
    Real J_coarse{QUIET_NAN};
    if (!opt.warm.empty()) { // warm start: a previous solution of the same formulation (states.csv)
      auto r{std::make_shared<Rows>()};
      std::ifstream in(opt.warm + "/states.csv");
      std::string line;
      std::getline(in, line); // header
      while (std::getline(in, line)) {
        std::stringstream ss(line);
        std::string cell;
        std::vector<Real> v;
        while (std::getline(ss, cell, ',')) {v.push_back(std::stod(cell));}
        if (static_cast<Integer>(v.size()) != 1 + N + U) {continue;}
        VectorF x; VectorU u;
        for (Integer c{0}; c < N; ++c) {x(c) = v[1 + c];}
        for (Integer c{0}; c < U; ++c) {u(c) = v[1 + N + c];}
        if (!r->t.empty() && v[0] <= r->t.back()) {continue;}
        r->t.push_back(v[0]); r->x.push_back(x); r->u.push_back(u);
      }
      if (r->t.size() < 2) {std::cerr << "cannot read the warm start " << opt.warm << std::endl; return 1;}
      std::tie(xg, ug) = interpolate(r);
    }
    if (opt.coarse > 0) { // mesh continuation: solve on a coarse mesh first
      Eigen::VectorXd const mesh_c{make_mesh(phases, opt.coarse)};
      NLP nlp_c(problem, tableau, mesh_c);
      nlp_c.enable_scaling();
      nlp_c.guess(guess_vector(nlp_c, mesh_c, xg, ug));
      Real J_c{QUIET_NAN};
      std::vector<Sandals::IpoptIteration> history_c;
      auto const status_c{Sandals::ipopt_solve(nlp_c, options, J_c, &history_c)};
      iterations_coarse = static_cast<Integer>(history_c.size()) - 1;
      J_coarse = J_c;
      std::cout << "coarse mesh (NE = " << opt.coarse << ", " << nlp_c.intervals() << " intervals): status " << static_cast<int>(status_c)
                << ", " << iterations_coarse << " iterations" << std::endl;
      std::tie(xg, ug) = interpolate(std::make_shared<Rows const>(rows_of(nlp_c)));
    }

    NLP nlp(problem, tableau, mesh);
    nlp.enable_scaling(); // the nominal magnitudes of InertialAlignment (offsets, forces, resize rates)
    if (opt.stage_path || opt.stage_only || Problem::FUEL) {nlp.enable_stage_path();} // the fuel bounds are at the stage points only
    {
      Eigen::VectorXd const z0{guess_vector(nlp, mesh, xg, ug)};
      nlp.guess(z0);
    }
    Real J{QUIET_NAN};
    std::vector<Sandals::IpoptIteration> history;
    Eigen::VectorXd lambda;
    auto const status{Sandals::ipopt_solve(nlp, options, J, &history, &lambda)};
    Real const seconds{std::chrono::duration<Real>(std::chrono::steady_clock::now() - start).count()};

    { // the solution as rows of states and controls, for warm starts
      Rows const r{rows_of(nlp)};
      std::ofstream out(dir / "states.csv");
      out.precision(17);
      out << "t";
      for (Integer c{0}; c < N; ++c) {out << ",x" << c;}
      for (Integer c{0}; c < U; ++c) {out << ",u" << c;}
      out << "\n";
      for (std::size_t k{0}; k < r.t.size(); ++k) {
        out << r.t[k];
        for (Integer c{0}; c < N; ++c) {out << "," << r.x[k](c);}
        for (Integer c{0}; c < U; ++c) {out << "," << r.u[k](c);}
        out << "\n";
      }
    }

    // Multipliers, one row per node and stage point as in nodes.csv (IPOPT's sign convention, nonnegative
    // on the active bounds, of the unscaled NLP whose cost is J_ipopt, in the nondimensional time):
    //   t_h       the time in hours;
    //   node      1 at the mesh nodes (the last stage point of Radau IIA is the next node);
    //   muC, muO  the densities (per unit nondimensional time) at the stage points of the multipliers
    //             of the thrust bounds |F_C|^2/F_C,max^2 <= 1, |F_O|^2/F_O,max^2 <= 1 (zero at the nodes
    //             and where they are not imposed);
    //   muC_n, muO_n  the multipliers of the same bounds at the nodes, as they are (not densities; zero
    //             at the stage points and where they are not imposed);
    //   eta       the mass of the separation (the pure state constraint) at the nodes, zero elsewhere;
    //   nuCx_m, nuCx_p, ..., nuOz_p  (Objective::FUEL) the densities of the two sides s_i - a_i/a_max >= 0
    //             (_m) and s_i + a_i/a_max >= 0 (_p) of the fuel slacks, per axis (inertial), C then O
    //             (nonpositive in IPOPT's convention for these lower bounds).
    {
      auto const mult{nlp.multipliers(lambda)};
      std::ofstream out(dir / "multipliers.csv");
      out.precision(17);
      out << "t_h,node,muC,muO,muC_n,muO_n,eta";
      if constexpr (Problem::FUEL) {
        for (char const s : {'C', 'O'}) {for (char const c : {'x', 'y', 'z'}) {for (char const * side : {"_m", "_p"}) {out << ",nu" << s << c << side;}}}
      }
      out << "\n";
      auto const row = [&] (Real const t, Integer const node, Integer const stage) { // node or stage column, -1 if none
        out << t/HOUR << "," << (node >= 0);
        for (Integer i{0}; i < 2; ++i) {out << "," << (stage >= 0 ? mult.path_stages(i, stage) : 0.0);}
        for (Integer i{0}; i < 2; ++i) {out << "," << (node >= 0 ? mult.path_nodes(i, node) : 0.0);}
        out << "," << (node >= 0 ? mult.state(0, node) : 0.0);
        if constexpr (Problem::FUEL) {
          for (Integer i{0}; i < 12; ++i) {out << "," << (stage >= 0 ? mult.path_stages(Problem::FUEL_ROWS + i, stage) : 0.0);}
        }
        out << "\n";
      };
      auto const & t_m{nlp.t_mesh()};
      row(t_m(0), 0, -1);
      for (Integer k{0}; k < nlp.intervals(); ++k) {
        for (Integer s{0}; s < 3; ++s) {row(t_m(k) + tableau.c(s)*(t_m(k + 1) - t_m(k)), s == 2 ? k + 1 : -1, 3*k + s);}
      }
    }

    // Output: one row per node and stage point
    auto const & z{nlp.guess()};
    auto const & t_mesh{nlp.t_mesh()};
    std::ofstream csv(dir / "nodes.csv");
    csv.precision(17);
    csv << "t,node,chi,chi_n,sigma1,sigma2,L";
    for (char const s : {'C', 'O'}) {for (char const * c : {"rx", "ry", "rz", "vx", "vy", "vz"}) {csv << "," << c << s;}}
    for (char const s : {'C', 'O'}) {for (char const * c : {"ax", "ay", "az"}) {csv << "," << c << s;}}
    csv << ",lx,ly,lz,g,gdot,sep,qC,qO";
    for (Integer j{0}; j < U; ++j) {csv << ",u" << j;}
    csv << "\n";
    Real const Lm{LENGTH_M};
    auto const write = [&] (Real const t, bool const node, VectorF const & x, VectorU const & u) {
      Vector6 const c{problem->template cartesian<Real>(x, 0)}, o{problem->template cartesian<Real>(x, 1)};
      Vector6 const a{problem->template accelerations<Real>(x, u, t)};
      csv << t << "," << node << "," << problem->template science<Real>(t) << "," << problem->template science_node<Real>(t)
          << "," << x(Problem::SHAPE) << "," << x(Problem::SHAPE + 2) << "," << problem->template baseline<Real>(x)*Lm;
      for (Integer k{0}; k < 6; ++k) {csv << "," << c(k);}
      for (Integer k{0}; k < 6; ++k) {csv << "," << o(k);}
      for (Integer k{0}; k < 6; ++k) {csv << "," << a(k);}
      if constexpr (Problem::DAE) {for (Integer k{0}; k < 3; ++k) {csv << "," << x(Problem::MULTIPLIERS + k);}}
      else {csv << ",0,0,0";}
      csv << "," << problem->template alignment<Real>(x, t).norm()*data.baseline*Lm
          << "," << problem->template alignment_rate<Real>(x, t).norm()*data.baseline*Lm
          << "," << (o.head<3>() - c.head<3>()).norm()*Lm;
      if constexpr (C == Coordinates::QUATERNIONIC) {
        auto const y{problem->template absolute<Real>(x)};
        csv << "," << y.template segment<4>(3).norm() - 1.0 << "," << y.template segment<4>(S + 3).norm() - 1.0;
      }
      else {csv << ",0,0";}
      for (Integer j{0}; j < U; ++j) {csv << "," << u(j);}
      csv << "\n";
    };
    write(t_mesh(0), true, nlp.x(z, 0), nlp.u(z, 0));
    Real const b[3]{(16.0 - std::sqrt(6.0))/36.0, (16.0 + std::sqrt(6.0))/36.0, 1.0/9.0};
    Real J_cm{0.0}, J_int{0.0}, dv_c{0.0}, dv_o{0.0}, peak_c{0.0}, peak_o{0.0}, g_max{0.0};
    Real fuel{0.0}; // the fuel, the integral of m_C |a_C|_1 + m_O |a_O|_1 (an impulse)
    Real dense_c{0.0}, dense_o{0.0}; // peak thrusts on a fine grid inside the intervals
    Real const m_c{data.mass_c}, m_o{data.mass_o}, m_tot{m_c + m_o}, m_red{m_c*m_o/(m_c + m_o)};
    for (Integer k{0}; k < nlp.intervals(); ++k) {
      Real const t_k{t_mesh(k)}, h{t_mesh(k + 1) - t_mesh(k)};
      VectorF const x_k{nlp.x(z, k)};
      VectorU const u_k{nlp.u(z, k)};
      std::array<VectorF, 3> X_k; // stage values
      for (Integer s{0}; s < 3; ++s) {
        VectorF x_s{x_k};
        for (Integer j{0}; j < 3; ++j) {x_s += tableau.A(s, j)*z.template segment<N>(nlp.K_index(k, j));}
        X_k[s] = x_s;
        Real const t_s{t_k + tableau.c(s)*h};
        Vector6 const a{problem->template accelerations<Real>(x_s, u_k, t_s)};
        Vector3 const a_cm{(m_c*a.head<3>() + m_o*a.tail<3>())/m_tot}, a_rel{a.tail<3>() - a.head<3>()};
        J_cm += b[s]*h*m_tot*a_cm.squaredNorm();
        J_int += b[s]*h*m_red*a_rel.squaredNorm();
        dv_c += b[s]*h*a.head<3>().norm();
        dv_o += b[s]*h*a.tail<3>().norm();
        fuel += b[s]*h*(m_c*a.head<3>().lpNorm<1>() + m_o*a.tail<3>().lpNorm<1>());
        peak_c = std::max(peak_c, m_c*a.head<3>().norm());
        peak_o = std::max(peak_o, m_o*a.tail<3>().norm());
        if (problem->template science<Real>(t_s) > 0.5) {g_max = std::max(g_max, problem->template alignment<Real>(x_s, t_s).norm());}
        bool const last{s == 2};
        write(t_s, last, last ? nlp.x(z, k + 1) : x_s, u_k);
      }
      // Thrust between the stage points (the bounds are imposed at the nodes or at the stage points only):
      // the differential states on the collocation polynomial through x_k and the stage values, the
      // multipliers, algebraic and defined at the stages only in Radau IIA, on the one through the stages
      constexpr Integer DENSE{20};
      Real const theta[4]{0.0, tableau.c(0), tableau.c(1), tableau.c(2)};
      VectorF const * const values[4]{&x_k, &X_k[0], &X_k[1], &X_k[2]};
      auto const lagrange = [&theta] (Real const th, Integer const j, Integer const first) { // weight of point j
        Real l{1.0};
        for (Integer m{first}; m < 4; ++m) {if (m != j) {l *= (th - theta[m])/(theta[j] - theta[m]);}}
        return l;
      };
      for (Integer d{0}; d <= DENSE; ++d) {
        Real const th{static_cast<Real>(d)/DENSE};
        VectorF x_d{VectorF::Zero()};
        for (Integer j{0}; j < 4; ++j) {x_d += lagrange(th, j, 0)*(*values[j]);}
        if constexpr (Problem::DAE) {
          Vector3 lambda{Vector3::Zero()};
          for (Integer j{1}; j < 4; ++j) {lambda += lagrange(th, j, 1)*values[j]->template segment<3>(Problem::MULTIPLIERS);}
          x_d.template segment<3>(Problem::MULTIPLIERS) = lambda;
        }
        Vector6 const a{problem->template accelerations<Real>(x_d, u_k, t_k + th*h)};
        dense_c = std::max(dense_c, m_c*a.head<3>().norm());
        dense_o = std::max(dense_o, m_o*a.tail<3>().norm());
      }
    }

    // Summary (dimensional: N^2 s/kg, m/s, mN, mm)
    Real const J_unit{ACC_MS2*ACC_MS2*TIME_S};
    std::ofstream json(dir / "summary.json");
    json.precision(10);
    json << "{\"formulation\": \"" << opt.formulation << "\", \"objective\": \"" << (Problem::FUEL ? "fuel" : "energy") << "\", \"model\": \"" << opt.model << "\", \"NE\": " << opt.NE
         << ", \"orbits\": " << opt.orbits << ", \"resize_orbit\": " << opt.resize_orbit << ", \"cold\": " << (opt.cold ? "true" : "false") << ", \"hold_perigee\": " << (opt.hold_perigee ? "true" : "false")
         << ", \"tol\": " << opt.tol << ", \"penalty\": " << opt.penalty << ", \"resize_min\": " << opt.resize_min
         << ", \"status\": " << static_cast<int>(status) << ", \"succeeded\": " << (status == Ipopt::Solve_Succeeded || status == Ipopt::Solved_To_Acceptable_Level ? "true" : "false")
         << ", \"acceptable\": " << (status == Ipopt::Solved_To_Acceptable_Level ? "true" : "false") << ", \"strict\": " << (opt.strict ? "true" : "false")
         << ", \"iterations\": " << (history.empty() ? 0 : history.size() - 1) << ", \"iterations_coarse\": " << iterations_coarse
         << ", \"J_coarse\": " << (std::isfinite(J_coarse) ? J_coarse : -1.0) << ", \"coarse\": " << opt.coarse << ", \"warm\": \"" << opt.warm << "\"" << ", \"seconds\": " << seconds
         << ", \"intervals\": " << nlp.intervals() << ", \"variables\": " << nlp.variables_number()
         << ", \"states\": " << N << ", \"controls\": " << U << ", \"invariants\": " << M
         << ", \"J\": " << (J_cm + J_int)*J_unit << ", \"J_cm\": " << J_cm*J_unit << ", \"J_int\": " << J_int*J_unit
         << ", \"J_ipopt\": " << J*problem->cost_scale() << ", \"dv_c\": " << dv_c*ACC_MS2*TIME_S << ", \"dv_o\": " << dv_o*ACC_MS2*TIME_S << ", \"fuel_Ns\": " << fuel*ACC_MS2*TIME_S
         << ", \"peak_c_mN\": " << peak_c*ACC_MS2*1000.0 << ", \"peak_o_mN\": " << peak_o*ACC_MS2*1000.0
         << ", \"peak_c_dense_mN\": " << dense_c*ACC_MS2*1000.0 << ", \"peak_o_dense_mN\": " << dense_o*ACC_MS2*1000.0
         << ", \"g_max_mm\": " << g_max*data.baseline*LENGTH_M*1000.0
         << ", \"last_inf_pr\": " << (history.empty() ? 0.0 : history.back().primal_infeasibility) << ", \"last_inf_du\": " << (history.empty() ? 0.0 : history.back().dual_infeasibility)
         << ", \"t_end\": " << t_end << ", \"time_s\": " << TIME_S << ", \"length_m\": " << LENGTH_M << ", \"acc_ms2\": " << ACC_MS2
         << ", \"science\": [";
    for (std::size_t k{0}; k < data.science.size(); ++k) {json << (k ? ", " : "") << "[" << data.science[k].first << ", " << data.science[k].second << "]";}
    json << "], \"resize\": [[" << data.resize[0].first << ", " << data.resize[0].second << "], [" << data.resize[1].first << ", " << data.resize[1].second << "]]"
         << ", \"phases\": [";
    for (std::size_t k{0}; k < phases.size(); ++k) {
      json << (k ? ", " : "") << "{\"name\": \"" << phases[k].name << "\", \"start\": " << phases[k].start << ", \"end\": " << phases[k].end << ", \"kind\": " << phases[k].kind << "}";
    }
    json << "], \"ipopt\": [";
    for (std::size_t k{0}; k < history.size(); ++k) {
      json << (k ? ", " : "") << "[" << history[k].iteration << ", " << history[k].objective << ", " << history[k].primal_infeasibility << ", " << history[k].dual_infeasibility << ", " << history[k].barrier << ", " << history[k].restoration << "]";
    }
    json << "]}\n";
    std::cout << "proba3 " << opt.formulation << ": " << (status == Ipopt::Solve_Succeeded ? "optimal" : status == Ipopt::Solved_To_Acceptable_Level ? "acceptable" : "NOT converged (status " + std::to_string(static_cast<int>(status)) + ")")
              << ", J = " << (J_cm + J_int)*J_unit << " N^2 s/kg, " << history.size() << " iterations, " << seconds << " s, max |g| on the stages = "
              << g_max*data.baseline*LENGTH_M*1000.0 << " mm, fuel = " << fuel*ACC_MS2*TIME_S << " N s" << std::endl;
    return (status == Ipopt::Solve_Succeeded || status == Ipopt::Solved_To_Acceptable_Level) ? 0 : 2;
  }
} // namespace

int main(int argc, char ** argv)
{
  if (argc < 2) {std::cerr << "usage: example_proba3_ocp <output_dir> [options]" << std::endl; return 1;}
  std::filesystem::path const dir{argv[1]};
  Options opt;
  for (Integer k{2}; k < argc; ++k) {
    std::string const a{argv[k]};
    auto const value = [&a] () {return a.substr(a.find('=') + 1);};
    if (a.starts_with("--formulation=")) {opt.formulation = value();}
    else if (a.starts_with("--model=")) {opt.model = value();}
    else if (a == "--no-entry") {opt.no_entry = true;}
    else if (a.starts_with("--NE=")) {opt.NE = std::stoi(value());}
    else if (a.starts_with("--orbits=")) {opt.orbits = std::stoi(value());}
    else if (a.starts_with("--resize-orbit=")) {opt.resize_orbit = std::stoi(value());}
    else if (a == "--cold") {opt.cold = true;}
    else if (a == "--hold-perigee") {opt.hold_perigee = true;}
    else if (a.starts_with("--tol=")) {opt.tol = std::stod(value());}
    else if (a.starts_with("--penalty=")) {opt.penalty = std::stod(value());}
    else if (a.starts_with("--resize-min=")) {opt.resize_min = std::stod(value());}
    else if (a.starts_with("--max-iter=")) {opt.max_iter = std::stoi(value());}
    else if (a == "--stage-path") {opt.stage_path = true;}
    else if (a == "--stage-only") {opt.stage_only = true;}
    else if (a == "--strict") {opt.strict = true;}
    else if (a == "--loose") {opt.strict = false;}
    else if (a.starts_with("--coarse=")) {opt.coarse = std::stoi(value());}
    else if (a.starts_with("--warm=")) {opt.warm = value();}
    else if (a.starts_with("--ipopt=")) {ipopt_option(opt, value());}
    else {std::cerr << "unknown option " << a << std::endl; return 1;}
  }
  std::filesystem::create_directories(dir);
  if (opt.formulation == "A") {return run<Coordinates::QUATERNIONIC, Treatment::DAE>(opt, dir);}
  if (opt.formulation == "Afuel") {return run<Coordinates::QUATERNIONIC, Treatment::DAE, Objective::FUEL>(opt, dir);}
  if (opt.formulation == "Acart") {return run<Coordinates::CARTESIAN, Treatment::DAE>(opt, dir);}
  if (opt.formulation == "B1") {return run<Coordinates::QUATERNIONIC, Treatment::NODES>(opt, dir);}
  if (opt.formulation == "B2") {return run<Coordinates::QUATERNIONIC, Treatment::PENALTY>(opt, dir);}
  std::cerr << "unknown formulation " << opt.formulation << std::endl;
  return 1;
}
