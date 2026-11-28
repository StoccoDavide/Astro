/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *\
 * Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                      *
 *                                                                                               *
 * The Astro project is distributed under the BSD 2-Clause License.                              *
 *                                                                                               *
 * Davide Stocco                                                               Enrico Bertolazzi *
 * University of Trento                                                     University of Trento *
 * e-mail: davide.stocco@unitn.it                             e-mail: enrico.bertolazzi@unitn.it *
\* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

// Formation geometry, reference orbit, and the residual of the formation DAE: consistency of the
// initial states, equivalence of the coordinates, and the constraint forces.

// Constellation plane deployment: the perturbations (J2 as the gradient of its potential, drag
// against the velocity relative to the atmosphere), the consistency of the initial state, the
// phase constraints and their rate, and the internal along-track forces of the multipliers.

#include <gtest/gtest.h>

#include "Astro/Constellation.hh"

using namespace Astro;
using namespace Astro::Constellation;

namespace
{
  constexpr Integer K{4};
  using Problem = PlaneDeployment<Coordinates::QUATERNIONIC, K>;
  Real const R_PLANET{0.92};
  Environment const ENVIRONMENT{1.08263e-3, R_PLANET, 5.0e-7, 0.98, 0.0085, 0.0667};
  ReferenceOrbit const INSERTION{1.0, 0.97, 0.925, 0.3, 0.2};

  Problem make_problem()
  {
    Eigen::Vector<Real, K> const release{0.0, 0.004, 0.008, 0.012};
    Eigen::Vector<Real, K> const slots{0.0, PI/2.0, PI, 1.5*PI};
    return Problem(Model<Coordinates::QUATERNIONIC, K>(1.0), INSERTION, 1.0, ENVIRONMENT, release, slots, 2.0e-4, 0.96, 50.0);
  }
} // namespace

TEST(ConstellationEnvironment, J2IsTheGradientOfItsPotential) {
  // Phi = -mu J2 R^2 P2(z/r) / r^3, with P2(s) = (3 s^2 - 1)/2
  Environment j2_only{ENVIRONMENT};
  j2_only.drag = 0.0;
  auto const potential = [] (Vector3 const & r) {
    Real const n{r.norm()}, s{r.z()/n};
    return -1.08263e-3*R_PLANET*R_PLANET*0.5*(3.0*s*s - 1.0)/Power3(n);
  };
  Vector6 cart;
  cart << 0.6, -0.5, 0.62, 0.3, 0.7, -0.4;
  Vector3 const a{j2_only.acceleration<Real>(cart, 1.0)};
  Real const h{1.0e-6};
  for (Integer c{0}; c < 3; ++c) {
    Vector3 dr{Vector3::Zero()};
    dr(c) = h;
    Real const gradient{(potential(cart.head<3>() + dr) - potential(cart.head<3>() - dr))/(2.0*h)};
    EXPECT_NEAR(a(c), gradient, 1.0e-10);
  }
}

TEST(ConstellationEnvironment, DragOpposesTheRelativeVelocity) {
  Environment drag_only{ENVIRONMENT};
  drag_only.j2 = 0.0;
  Vector6 cart;
  cart << 0.98, 0.0, 0.0, 0.0, 1.01, 0.0; // at the reference radius of the density
  Vector3 const a{drag_only.acceleration<Real>(cart, 1.0)};
  Vector3 const v_r{0.0, 1.01 - 0.0667*0.98, 0.0};
  EXPECT_NEAR(a.y(), -0.5*5.0e-7*v_r.norm()*v_r.y(), 1.0e-18);
  EXPECT_NEAR(a.x(), 0.0, 1.0e-20);
  EXPECT_LT(a.dot(v_r), 0.0);
}

TEST(ConstellationPlaneDeployment, InitialStateIsConsistent) {
  Problem const problem{make_problem()};
  auto const & x{problem.x_ini()};
  EXPECT_LT(problem.constraints<Real>(x).norm(), 1.0e-15);
  EXPECT_LT(problem.constraints_rate<Real>(x).norm(), 1.0e-14);
  EXPECT_LT(problem.invariants<Real>(x, 0.0).norm(), 1.0e-15);
  for (Integer i{0}; i < K; ++i) {
    EXPECT_NEAR(problem.model().cartesian<Real>(x, i).head<3>().norm(), INSERTION.radius, 1.0e-14);
  }
  EXPECT_NEAR(x(2*Problem::SIZE + Problem::ANGLE) - x(Problem::ANGLE), 0.008, 1.0e-14);
}

TEST(ConstellationPlaneDeployment, ConstraintsRateIsTheTimeDerivative) {
  // The satellites on circular orbits of different radii, so that their phases drift, while the
  // spreading parameter moves at a constant rate: the constraints rate is the time derivative of
  // the constraints
  Problem const problem{make_problem()};
  Eigen::Vector<Real, K> const radius{0.97, 0.975, 0.99, 1.0};
  auto const x = [&] (Real const t) {
    std::vector<Vector6> cart;
    for (Integer i{0}; i < K; ++i) {cart.push_back(problem.circular(radius(i), problem.release()(i) + std::pow(radius(i), -1.5)*t));}
    Problem::VectorF y{Problem::VectorF::Zero()};
    y.head<Problem::SATELLITE_STATES>() = problem.model().states(cart);
    for (Integer i{0}; i < K; ++i) {
      Integer const j{i*Problem::SIZE + Problem::ANGLE};
      Real const expected{problem.x_ini()(j) + std::pow(radius(i), -1.5)*t};
      y(j) = expected + AngleDifference(y(j), expected);
    }
    y.segment<2>(Problem::SHAPE) << 0.1 + 0.02*t, 0.02;
    return y;
  };
  Real const t{1.3}, h{1.0e-4};
  Eigen::Vector<Real, K - 1> const fd{(problem.constraints<Real>(x(t + h)) - problem.constraints<Real>(x(t - h)))/(2.0*h)};
  EXPECT_LT((problem.constraints_rate<Real>(x(t)) - fd).norm(), 1.0e-8);
}

TEST(ConstellationPlaneDeployment, MultipliersAreInternalAlongTrackForces) {
  // The forces of the multipliers have zero resultant: sum_i m_i T_t,i = M u_t, and the radial and
  // normal thrusts are the controls
  Problem const problem{make_problem()};
  Problem::VectorF x{problem.x_ini()};
  x.tail<K - 1>() << 1.0e-4, -2.0e-4, 0.5e-4;
  Problem::VectorU u;
  u << 3.0e-5, 1.0e-5, 2.0e-5, 3.0e-5, 4.0e-5, -1.0e-5, -2.0e-5, -3.0e-5, -4.0e-5, 0.0;
  auto const T{problem.thrust<Real>(x, u)};
  Real along{0.0};
  for (Integer i{0}; i < K; ++i) {
    along += T(3*i + 1);
    EXPECT_EQ(T(3*i), u(1 + i));
    EXPECT_EQ(T(3*i + 2), u(1 + K + i));
  }
  EXPECT_NEAR(along, K*u(0), 1.0e-18);
  EXPECT_NEAR(T(3*2 + 1), u(0) - 2.0e-4, 1.0e-18);
}
