/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *\
 * Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                      *
 *                                                                                               *
 * The Astro project is distributed under the BSD 2-Clause License.                              *
 *                                                                                               *
 * Davide Stocco                                                               Enrico Bertolazzi *
 * University of Trento                                                     University of Trento *
 * e-mail: davide.stocco@unitn.it                             e-mail: enrico.bertolazzi@unitn.it *
\* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

// Equations of motion in all the coordinates: pointwise consistency with the Cartesian dynamics
// (chain rule), conservation of the quaternion norm, and agreement of the integrated trajectories.

#include <gtest/gtest.h>

#include "Astro/Body.hh"
#include <Sandals/RungeKutta/RK4.hh>
#include <Sandals/FiniteDifferences.hh>

using namespace Astro;

namespace
{
  Real const MU{1.0};

  // A perturbed elliptic, inclined (non-singular) orbit and a perturbing acceleration (RTN)
  Vector6 const CART0{Conversions::keplerian_to_cartesian<Real>((Vector6() << 1.2, 0.15, 0.6, 0.4, 1.1, 0.3).finished(), MU)};
  Vector3 const ACCEL(2.0e-3, -1.0e-3, 3.0e-3);

  // The time derivative of the Cartesian state implied by the equations of motion in the
  // coordinates C, by the chain rule d(cart)/dt = J(x) dx/dt (with a finite differences Jacobian)
  template <Coordinates C>
  Vector6 cartesian_rate_from(Vector3 const & a)
  {
    using State = Dynamics::State<C, Real>;
    constexpr Integer N{Dynamics::Traits<C>::SIZE};
    State const x{Dynamics::from_cartesian<C>(CART0, MU)};
    auto const to_cart = [] (State const & z) {return Dynamics::to_cartesian<C, Real>(z, MU);};
    Eigen::Matrix<Real, 6, N> const J{Sandals::finite_differences_jacobian<Real, 6, N>(to_cart, x)};
    return J*Dynamics::eom<C, Real>(x, a, MU);
  }

  template <Coordinates C>
  void expect_consistent_with_cartesian(Vector3 const & a)
  {
    Vector6 const expected{Dynamics::cartesian_eom<Real>(CART0, a, MU)};
    Vector6 const rate{cartesian_rate_from<C>(a)};
    EXPECT_LT((rate - expected).norm(), 1.0e-8*expected.norm()) << Dynamics::Traits<C>::name()
      << ": " << rate.transpose() << " vs " << expected.transpose();
  }
} // namespace

TEST(Dynamics, ChainRuleUnperturbed) {
  expect_consistent_with_cartesian<Coordinates::KEPLERIAN>(ZEROS_VEC3);
  expect_consistent_with_cartesian<Coordinates::EQUINOCTIAL>(ZEROS_VEC3);
  expect_consistent_with_cartesian<Coordinates::QUATERNIONIC>(ZEROS_VEC3);
}

TEST(Dynamics, ChainRulePerturbed) {
  // Each component of the acceleration separately, to isolate the terms of the Gauss equations
  for (Integer j{0}; j < 3; ++j) {
    Vector3 a(ZEROS_VEC3);
    a(j) = ACCEL(j);
    expect_consistent_with_cartesian<Coordinates::KEPLERIAN>(a);
    expect_consistent_with_cartesian<Coordinates::EQUINOCTIAL>(a);
    expect_consistent_with_cartesian<Coordinates::QUATERNIONIC>(a);
  }
}

TEST(Dynamics, QuaternionNormIsInvariant) {
  // d(|q|^2)/dt = 2 q . dq/dt = 0, also for a non-unit quaternion and a twisted ideal frame
  Conversions::Vector8 x;
  x << 1.1, 0.1, -0.2, 0.9, 0.3, -0.4, 0.5, 2.0;
  Conversions::Vector8 const x_dot{Dynamics::quaternionic_eom<Real>(x, ACCEL, MU)};
  EXPECT_NEAR(x.segment<4>(3).dot(x_dot.segment<4>(3)), 0.0, 1.0e-16);
  Real const h{Dynamics::invariants<Coordinates::QUATERNIONIC, Real>(x)(0)};
  EXPECT_NEAR(h, x.segment<4>(3).squaredNorm() - 1.0, 1.0e-16);
}

TEST(Dynamics, UnperturbedElementsAreConstant) {
  Vector6 const equi_dot{Dynamics::equinoctial_eom<Real>(Conversions::cartesian_to_equinoctial(CART0, MU), ZEROS_VEC3, MU)};
  EXPECT_LT(equi_dot.head<5>().norm(), 1.0e-16);
  Conversions::Vector8 const quat_dot{Dynamics::quaternionic_eom<Real>(Conversions::cartesian_to_quaternionic(CART0, MU), ZEROS_VEC3, MU)};
  EXPECT_LT(quat_dot.head<7>().norm(), 1.0e-16);
}

/*\
 |  Integrated trajectories under a thrust law, in all the coordinates
\*/

namespace
{
  // A Body orbiting the unit gravitational parameter, with unit mass
  Body satellite()
  {
    Body body("satellite", 1.0);
    body.set_orbit().set_mu(MU);
    body.set_cartesian_state(CART0);
    return body;
  }

  // Thrust law, varying in time and with the state
  Vector3 thrust(Real const t, Vector6 const & cart)
  {
    return Vector3(ACCEL(0)*std::cos(t), ACCEL(1), ACCEL(2)*cart(2));
  }

  // Final Cartesian state after one orbit, integrated in the coordinates C
  template <Coordinates C>
  Vector6 propagate(Integer const steps = 4000)
  {
    Body const body{satellite()};
    Real const T{body.orbit().period()};
    Sandals::RK4<Real, Dynamics::Traits<C>::SIZE, 0> rk;
    Sandals::Solution<Real, 6, 0> sol;
    EXPECT_TRUE((body.integrate<C, Coordinates::CARTESIAN>(rk, VectorX::LinSpaced(steps + 1, 0.0, T),
      Dynamics::from_cartesian<C>(CART0, MU), sol, false, thrust)));
    return sol.x.col(sol.size() - 1);
  }
} // namespace

TEST(Dynamics, IntegratedTrajectoriesAgree) {
  Vector6 const cartesian{propagate<Coordinates::CARTESIAN>()};
  Vector6 const keplerian{propagate<Coordinates::KEPLERIAN>()};
  Vector6 const equinoctial{propagate<Coordinates::EQUINOCTIAL>()};
  Vector6 const quaternionic{propagate<Coordinates::QUATERNIONIC>()};
  EXPECT_LT((keplerian - cartesian).norm(), 1.0e-9);
  EXPECT_LT((equinoctial - cartesian).norm(), 1.0e-9);
  EXPECT_LT((quaternionic - cartesian).norm(), 1.0e-9);
  // The thrust changed the orbit noticeably
  EXPECT_GT((cartesian - CART0).norm(), 1.0e-3);
}

TEST(Dynamics, IntegrationMatchesKeplerianMotion) {
  // Without thrust, the integrated motion matches the closed-form one
  Body body{satellite()};
  body.set_epoch_anomaly().set_nu(body.orbit().nu(), body.orbit().keplerian(), body.orbit().factor());
  Real const t_end{0.7*body.orbit().period()};
  Sandals::RK4<Real, 8, 0> rk;
  Sandals::Solution<Real, 6, 0> sol;
  ASSERT_TRUE((body.integrate<Coordinates::QUATERNIONIC, Coordinates::CARTESIAN>(rk,
    VectorX::LinSpaced(2001, 0.0, t_end), Dynamics::from_cartesian<Coordinates::QUATERNIONIC>(CART0, MU), sol)));
  EXPECT_LT((sol.x.col(sol.size() - 1) - body.cartesian_state(t_end)).norm(), 1.0e-10);
}
