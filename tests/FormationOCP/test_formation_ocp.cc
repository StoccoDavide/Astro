/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *\
 * Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                      *
 *                                                                                               *
 * The Astro project is distributed under the BSD 2-Clause License.                              *
 *                                                                                               *
 * Davide Stocco                                                               Enrico Bertolazzi *
 * University of Trento                                                     University of Trento *
 * e-mail: davide.stocco@unitn.it                             e-mail: enrico.bertolazzi@unitn.it *
\* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

// Optimal control of satellite formations, transcribed by Radau IIA collocation and solved by IPOPT.
// The same formation-keeping problem, written in Cartesian, equinoctial, and quaternionic
// coordinates and with index 3 or 2, must give the same optimal cost; the solutions must satisfy
// the formation constraints (in Cartesian coordinates) and the invariants. The reconfiguration
// must reach the target geometry while keeping the safety distance, and its DAE form (a morphing
// virtual structure) must reach it too, at a cost no lower than that of the free satellites. The
// multistage morphing with one stage is the morphing, and with several it completes each stage
// in its time window and keeps the shape in between.

#include <gtest/gtest.h>

#include "Astro/Formation.hh"
#include <Sandals/Collocation.hh>
#include <Sandals/Ipopt.hh>
#include <Sandals/RungeKutta/RadauIIA5.hh>

using namespace Astro;
using namespace Astro::Formation;

namespace
{
  // Nondimensional units: unit radius and mean motion of the reference orbit (one orbit is 2*pi)
  ReferenceOrbit const REFERENCE{1.0, 1.0, 0.6, 0.3, 0.2};
  Real const SIDE{1.0e-3};
  Integer const INTERVALS{40};

  // Quiet IPOPT (ASTRO_IPOPT_DEBUG=1 prints the iterations)
  Sandals::IpoptOptions options()
  {
    Sandals::IpoptOptions opts;
    opts.integers["print_level"] = std::getenv("ASTRO_IPOPT_DEBUG") ? 5 : 0;
    opts.strings["sb"] = "yes";
    opts.integers["max_iter"] = 500;
    opts.numerics["tol"] = 1.0e-10;
    opts.numerics["mumps_pivtol"] = 1.0e-4; // accurate KKT solves (with the default 1e-6 IPOPT stalls)
    return opts;
  }

  // A problem transcribed by Radau IIA collocation (order 5) and solved by IPOPT, from a guess
  template <typename Problem>
  struct Solution
  {
    using VectorF = typename Problem::VectorF;
    using VectorU = typename Problem::VectorU;
    static constexpr Integer N{VectorF::RowsAtCompileTime}, U{VectorU::RowsAtCompileTime};
    static constexpr Integer M{Problem::Sizes::M};

    std::shared_ptr<Problem> problem;
    Sandals::Collocation<Real, 3, N, U, M> nlp;
    bool succeeded{false};
    Real J{QUIET_NAN};

    Solution(std::shared_ptr<Problem> const & t_problem, std::function<VectorF(Real)> const & x_guess)
      : problem(t_problem), nlp(t_problem, Sandals::RadauIIA5Tableau<Real>(), INTERVALS)
    {
      this->nlp.guess(x_guess, [] (Real) {return VectorU::Zero().eval();});
      this->succeeded = Sandals::ipopt_solve(this->nlp, options(), this->J) == Ipopt::Solve_Succeeded;
    }

    VectorF x(Integer const k) const {return this->nlp.x(this->nlp.guess(), k);}
    Real t(Integer const k) const {return this->nlp.t_mesh()(k);}

    // Largest violation of the invariants on the nodes
    Real invariants_violation() const
    {
      Real violation{0.0};
      for (Integer k{0}; k <= this->nlp.intervals(); ++k) {
        violation = std::max(violation, this->problem->system()->h(this->x(k), this->t(k)).template lpNorm<Eigen::Infinity>());
      }
      return violation;
    }
  };

  // Formation keeping over one orbit, from the rigid motion of the formation
  template <Coordinates C, Integer K, Integer Index = 2, Orientation O = Orientation::FIXED>
  Solution<Keeping<C, K, Index, O>> keep(Offsets const & offsets)
  {
    auto const problem{std::make_shared<Keeping<C, K, Index, O>>(Model<C, K>(1.0), REFERENCE, offsets, PIMUL2)};
    return Solution<Keeping<C, K, Index, O>>(problem, [&problem] (Real t) {return problem->rigid_motion(t);});
  }

  // Largest violation of the formation constraints on the nodes, relative to the formation size
  template <typename Problem>
  Real constraints_violation(Solution<Problem> const & sol)
  {
    Real violation{0.0};
    for (Integer k{0}; k <= sol.nlp.intervals(); ++k) {
      violation = std::max(violation, sol.problem->template constraints<Real>(sol.x(k), sol.t(k)).template lpNorm<Eigen::Infinity>());
    }
    return violation / sol.problem->size();
  }
} // namespace

/*\
 |  Formation keeping
\*/

TEST(FormationKeeping, SquareInAllCoordinates) {
  Offsets const offsets{square(SIDE, Plane::RADIAL_CROSS)};
  auto const cartesian{keep<Coordinates::CARTESIAN, 4>(offsets)};
  auto const equinoctial{keep<Coordinates::EQUINOCTIAL, 4>(offsets)};
  auto const quaternionic{keep<Coordinates::QUATERNIONIC, 4>(offsets)};
  ASSERT_TRUE(cartesian.succeeded && equinoctial.succeeded && quaternionic.succeeded);

  // The same physical problem: the same optimal cost, up to the discretization error (negligible
  // for the elements, which are nearly constant, of order h^5 for the rotating Cartesian states)
  EXPECT_GT(cartesian.J, 0.0);
  EXPECT_NEAR(quaternionic.J, equinoctial.J, 1.0e-8*equinoctial.J);
  EXPECT_NEAR(equinoctial.J, cartesian.J, 1.0e-4*cartesian.J);

  // The formation holds, and the quaternions stay unitary
  EXPECT_LT(constraints_violation(cartesian), 1.0e-8);
  EXPECT_LT(constraints_violation(equinoctial), 1.0e-8);
  EXPECT_LT(constraints_violation(quaternionic), 1.0e-8);
  EXPECT_LT(quaternionic.invariants_violation(), 1.0e-12);
}

TEST(FormationKeeping, RhombusIndex3AndIndex2) {
  // In Cartesian coordinates (Hessenberg form) both formulations are well posed and agree
  Offsets const offsets{rhombus(SIDE, PI/3.0, Plane::ALONG_CROSS)};
  auto const index3{keep<Coordinates::CARTESIAN, 4, 3>(offsets)};
  auto const index2{keep<Coordinates::CARTESIAN, 4, 2>(offsets)};
  ASSERT_TRUE(index3.succeeded && index2.succeeded);
  EXPECT_NEAR(index3.J, index2.J, 1.0e-4*index2.J);
  EXPECT_LT(constraints_violation(index3), 1.0e-8);
  EXPECT_LT(constraints_violation(index2), 1.0e-8);
}

TEST(FormationKeeping, NaturalStringNeedsLittleEffort) {
  // A string along the track of a circular orbit is almost a natural motion: holding it costs much
  // less than holding a square of the same size in the radial/cross-track plane (which needs the
  // Hill station-keeping accelerations)
  auto const string{keep<Coordinates::QUATERNIONIC, 4>(in_line(4, SIDE))};
  auto const square_rc{keep<Coordinates::QUATERNIONIC, 4>(square(SIDE, Plane::RADIAL_CROSS))};
  ASSERT_TRUE(string.succeeded && square_rc.succeeded);
  EXPECT_LT(string.J, 1.0e-2*square_rc.J);
}

TEST(FormationKeeping, FreeOrientationIsCheaper) {
  // Free to rotate, the square turns towards cheaper orientations (it spins in its own plane at
  // about the orbital rate, close to a natural relative motion): the fixed orientation is a
  // feasible point of the free problem, so the optimal cost can only decrease
  Offsets const offsets{square(SIDE, Plane::RADIAL_CROSS)};
  auto const fixed{keep<Coordinates::QUATERNIONIC, 4, 2, Orientation::FIXED>(offsets)};
  auto const free{keep<Coordinates::QUATERNIONIC, 4, 2, Orientation::FREE>(offsets)};
  ASSERT_TRUE(fixed.succeeded && free.succeeded);
  EXPECT_LT(free.J, 0.5*fixed.J);
  EXPECT_LT(constraints_violation(free), 1.0e-8);
  EXPECT_LT(free.invariants_violation(), 1.0e-12);
}

/*\
 |  Formation reconfiguration
\*/

TEST(FormationReconfiguration, InLineToTriangleWithCollisionAvoidance) {
  using Problem = Reconfiguration<Coordinates::QUATERNIONIC, 3>;
  Model<Coordinates::QUATERNIONIC, 3> const model(1.0);
  std::vector<Vector6> cart;
  for (Vector3 const & offset : in_line(3, SIDE)) {cart.push_back(REFERENCE.cartesian(0.0, offset));}
  Offsets const triangle{Vector3(0.0, -SIDE, 0.0), Vector3(0.0, 0.0, SIDE), Vector3(0.0, SIDE, 0.0)};
  Real const d_min{0.8*SIDE};
  auto const problem{std::make_shared<Problem>(model, REFERENCE, model.states(cart), triangle, PI, d_min)};

  // Guess: the satellites drift with the reference orbit (unwrapped true longitudes)
  Problem::VectorF const x_ini{problem->x_ini()};
  Solution<Problem> const sol(problem, [&x_ini] (Real t) {
    Problem::VectorF x{x_ini};
    for (Integer i{0}; i < 3; ++i) {x(8*i + 7) += t;}
    return x;
  });
  ASSERT_TRUE(sol.succeeded);
  EXPECT_GT(sol.J, 0.0);

  // The target geometry is reached, and the safety distance is kept on the nodes
  Integer const n{sol.nlp.intervals()};
  EXPECT_LT(problem->boundary_conditions(sol.x(0), sol.x(n)).lpNorm<Eigen::Infinity>(), 1.0e-9*SIDE);
  for (Integer k{0}; k <= n; ++k) {
    auto const g{problem->path_constraints(sol.x(k), Problem::VectorU::Zero(), sol.t(k))};
    EXPECT_GE(g.minCoeff(), d_min*d_min*(1.0 - 1.0e-6)) << "node " << k;
  }
  EXPECT_LT(sol.invariants_violation(), 1.0e-12);
}

TEST(FormationMorphing, InLineToTriangleAsADAE) {
  // The same reconfiguration as a morphing virtual structure (index-2 DAE): the shape goes from the
  // line to the triangle along straight paths, so the satellites stay at least one side apart
  constexpr Coordinates C{Coordinates::QUATERNIONIC};
  Offsets const line{in_line(3, SIDE)};
  Offsets const triangle{Vector3(0.0, -SIDE, 0.0), Vector3(0.0, 0.0, SIDE), Vector3(0.0, SIDE, 0.0)};
  auto const morphing{std::make_shared<Morphing<C, 3>>(Model<C, 3>(1.0), REFERENCE, line, triangle, PI)};
  Solution<Morphing<C, 3>> const sol(morphing, [&morphing] (Real t) {
    Real const tau{t/PI}, s{tau*tau*(3.0 - 2.0*tau)}, s_dot{6.0*tau*(1.0 - tau)/PI}; // smooth step
    return morphing->shape_motion(t, s, s_dot);
  });
  ASSERT_TRUE(sol.succeeded);
  Integer const n{sol.nlp.intervals()};
  EXPECT_LT(morphing->boundary_conditions(sol.x(0), sol.x(n)).lpNorm<Eigen::Infinity>(), 1.0e-9);
  EXPECT_LT(constraints_violation(sol), 1.0e-9);
  EXPECT_LT(sol.invariants_violation(), 1.0e-12);

  // The final states satisfy the final conditions of the free reconfiguration
  using Free = Reconfiguration<C, 3>;
  Model<C, 3> const model(1.0);
  auto const free{std::make_shared<Free>(model, REFERENCE, morphing->x_ini().head<24>(), triangle, PI, 0.8*SIDE)};
  EXPECT_LT(free->boundary<Real>(sol.x(0).head<24>(), sol.x(n).head<24>()).lpNorm<Eigen::Infinity>(), 1.0e-9*SIDE);

  // The free satellites (an ODE) can only do better: the morphing motion is one of their motions
  Free::VectorF const x_ini{free->x_ini()};
  Solution<Free> const reference(free, [&x_ini] (Real t) {
    Free::VectorF x{x_ini};
    for (Integer i{0}; i < 3; ++i) {x(8*i + 7) += t;}
    return x;
  });
  ASSERT_TRUE(reference.succeeded);
  EXPECT_GE(sol.J, reference.J*(1.0 - 1.0e-6));
}

/*\
 |  Multistage formation reconfiguration (index-2 DAE)
\*/

TEST(FormationMultistageMorphing, OneStageIsMorphing) {
  constexpr Coordinates C{Coordinates::QUATERNIONIC};
  Offsets const line{in_line(3, SIDE)};
  Offsets const triangle{Vector3(0.0, -SIDE, 0.0), Vector3(0.0, 0.0, SIDE), Vector3(0.0, SIDE, 0.0)};
  auto const morphing{std::make_shared<Morphing<C, 3>>(Model<C, 3>(1.0), REFERENCE, line, triangle, PI)};
  using Problem = MultistageMorphing<C, 3, 1>;
  auto const multistage{std::make_shared<Problem>(Model<C, 3>(1.0), REFERENCE, std::vector<Offsets>{line, triangle},
    std::vector<Problem::Window>{{0.0, PI}}, PI)};
  auto const step = [] (Real const t) {Real const tau{t/PI}; return std::pair{tau*tau*(3.0 - 2.0*tau), 6.0*tau*(1.0 - tau)/PI};};
  Solution<Morphing<C, 3>> const one(morphing, [&] (Real t) {auto const [s, s_dot] = step(t); return morphing->shape_motion(t, s, s_dot);});
  Solution<Problem> const many(multistage, [&] (Real t) {
    auto const [s, s_dot] = step(t);
    return multistage->shape_motion(t, Vector1::Constant(s), Vector1::Constant(s_dot));
  });
  ASSERT_TRUE(one.succeeded);
  ASSERT_TRUE(many.succeeded);
  EXPECT_NEAR(many.J, one.J, 1.0e-8*one.J);
}

TEST(FormationMultistageMorphing, LineTriangleLine) {
  // From the line to the triangle in the first 3/8 of the horizon, keeping the triangle, and back to
  // the line in the last 3/8 (the windows end on mesh nodes)
  constexpr Coordinates C{Coordinates::QUATERNIONIC};
  using Problem = MultistageMorphing<C, 3, 2>;
  Offsets const line{in_line(3, SIDE)};
  Offsets const triangle{Vector3(0.0, -SIDE, 0.0), Vector3(0.0, 0.0, SIDE), Vector3(0.0, SIDE, 0.0)};
  std::vector<Problem::Window> const windows{{0.0, 0.375*PI}, {0.625*PI, PI}};
  auto const problem{std::make_shared<Problem>(Model<C, 3>(1.0), REFERENCE, std::vector<Offsets>{line, triangle, line}, windows, PI)};
  Solution<Problem> const sol(problem, [&] (Real t) {
    Vector2 sigma, sigma_dot;
    for (Integer s{0}; s < 2; ++s) {
      Real const h{windows[s].second - windows[s].first}, tau{std::clamp((t - windows[s].first)/h, 0.0, 1.0)};
      sigma(s) = tau*tau*(3.0 - 2.0*tau);
      sigma_dot(s) = 6.0*tau*(1.0 - tau)/h;
    }
    return problem->shape_motion(t, sigma, sigma_dot);
  });
  ASSERT_TRUE(sol.succeeded);
  Integer const n{sol.nlp.intervals()};
  EXPECT_LT(problem->boundary_conditions(sol.x(0), sol.x(n)).lpNorm<Eigen::Infinity>(), 1.0e-9);
  EXPECT_LT(constraints_violation(sol), 1.0e-9);
  EXPECT_LT(sol.invariants_violation(), 1.0e-12);

  // Each stage moves only in its window: the first is done (at rest) when the second starts, and the
  // second has not started before its window
  for (Integer k{0}; k <= n; ++k) {
    Real const t{sol.t(k)};
    if (t >= windows[0].second - 1.0e-12) {
      EXPECT_NEAR(sol.x(k)(Problem::SHAPE), 1.0, 1.0e-9);
      EXPECT_NEAR(sol.x(k)(Problem::SHAPE + 1), 0.0, 1.0e-9);
    }
    if (t <= windows[1].first + 1.0e-12) {
      EXPECT_NEAR(sol.x(k)(Problem::SHAPE + 2), 0.0, 1.0e-9);
      EXPECT_NEAR(sol.x(k)(Problem::SHAPE + 3), 0.0, 1.0e-9);
    }
  }
}
