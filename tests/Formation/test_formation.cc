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

#include <gtest/gtest.h>

#include "Astro/Formation.hh"

using namespace Astro;
using namespace Astro::Formation;

namespace
{
  // Nondimensional units: unit radius and mean motion of the reference orbit
  ReferenceOrbit const REFERENCE{1.0, 1.0, 0.6, 0.3, 0.2};
  Real const SIDE{1.0e-3};

  template <Coordinates C, Integer K, Integer Index = 2>
  std::shared_ptr<Keeping<C, K, Index>> keeping(Offsets const & offsets)
  {
    return std::make_shared<Keeping<C, K, Index>>(Model<C, K>(1.0), REFERENCE, offsets, PIMUL2);
  }
} // namespace

/*\
 |  Geometry
\*/

TEST(Formation, Shapes) {
  Offsets const line{in_line(3, SIDE)};
  EXPECT_NEAR((line[1] - line[0]).norm(), SIDE, 1.0e-18);
  EXPECT_NEAR((line[2] - line[1]).norm(), SIDE, 1.0e-18);
  EXPECT_LT((line[0] + line[1] + line[2]).norm(), 1.0e-18); // centered
  EXPECT_LT((line[1] - line[0]).cross(Vector3::UnitY()).norm(), 1.0e-18); // along-track

  Offsets const sq{square(SIDE, Plane::RADIAL_CROSS)};
  for (Integer i{0}; i < 4; ++i) {
    EXPECT_NEAR((sq[(i + 1) % 4] - sq[i]).norm(), SIDE, 1.0e-18);
    EXPECT_NEAR(sq[i].y(), 0.0, 1.0e-18); // in the radial/cross-track plane
  }
  EXPECT_NEAR((sq[2] - sq[0]).norm(), std::sqrt(2.0)*SIDE, 1.0e-18);

  Real const angle{PI/3.0};
  Offsets const rh{rhombus(SIDE, angle)};
  for (Integer i{0}; i < 4; ++i) {EXPECT_NEAR((rh[(i + 1) % 4] - rh[i]).norm(), SIDE, 1.0e-18);}
  Vector3 const a{rh[1] - rh[0]}, b{rh[3] - rh[0]};
  EXPECT_NEAR(std::acos(a.dot(b)/(a.norm()*b.norm())), angle, 1.0e-12);
}

TEST(Formation, ReferenceOrbit) {
  Real const t{0.7};
  Rotation const R{REFERENCE.frame<Real>(t)};
  EXPECT_LT((R.transpose()*R - IDENTITY_MAT3).norm(), 1.0e-15);

  // The frame rate is the derivative of the frame
  Real const dt{1.0e-6};
  Rotation const R_dot_fd{(REFERENCE.frame<Real>(t + dt) - REFERENCE.frame<Real>(t - dt))/(2.0*dt)};
  EXPECT_LT((REFERENCE.frame_rate<Real>(t) - R_dot_fd).norm(), 1.0e-9);

  // The reference state is on a circular orbit, and the frame is its RTN frame
  Vector6 const cart{REFERENCE.cartesian(t)};
  Vector6 const kepl{Conversions::cartesian_to_keplerian(cart, REFERENCE.mu)};
  EXPECT_NEAR(kepl(0), 1.0, 1.0e-14);
  EXPECT_NEAR(kepl(1), 0.0, 1.0e-14);
  EXPECT_NEAR(kepl(2), REFERENCE.inclination, 1.0e-14);
  EXPECT_LT((Conversions::rtn_frame<Real>(cart.head<3>(), cart.tail<3>()) - R).norm(), 1.0e-14);
}

/*\
 |  The formation DAE
\*/

template <typename Problem>
void expect_consistent_initial_state(Problem const & problem)
{
  using VectorF = typename Problem::VectorF;
  using VectorU = typename Problem::VectorU;
  constexpr Integer S{Problem::SATELLITE_STATES}, G{Problem::CONSTRAINTS};
  VectorF const & x{problem.x_ini()};

  // The formation constraints and their derivatives vanish at the initial state
  EXPECT_LT(problem.template constraints<Real>(x, 0.0).norm(), 1.0e-15) << problem.name();
  EXPECT_LT(problem.template constraints_rate<Real>(x, 0.0).norm(), 1.0e-15) << problem.name();
  EXPECT_LT(problem.template invariants<Real>(x, 0.0).norm(), 1.0e-15) << problem.name();

  // With the derivatives of the unperturbed motion, the dynamics residual vanishes
  using Model = std::decay_t<decltype(problem.model())>;
  VectorF x_dot(VectorF::Zero());
  for (Integer i{0}; i < Model::SATELLITES; ++i) {
    x_dot.template segment<Model::SIZE>(i*Model::SIZE) = Dynamics::eom<Model::COORDINATES, Real>(
      problem.model().template satellite<Real>(x, i), ZEROS_VEC3, 1.0);
  }
  VectorF const F{problem.residual(x, x_dot, VectorU::Zero(), 0.0)};
  EXPECT_LT(F.template head<S>().norm(), 1.0e-15) << problem.name();
  EXPECT_EQ(F.template tail<G>().size(), G);
}

TEST(Formation, ConsistentInitialStates) {
  Offsets const line{in_line(3, SIDE)};
  expect_consistent_initial_state(*keeping<Coordinates::CARTESIAN, 3, 3>(line));
  expect_consistent_initial_state(*keeping<Coordinates::CARTESIAN, 3, 2>(line));
  expect_consistent_initial_state(*keeping<Coordinates::EQUINOCTIAL, 3>(line));
  expect_consistent_initial_state(*keeping<Coordinates::QUATERNIONIC, 3>(line));
}

TEST(Formation, FreeOrientation) {
  using Problem = Keeping<Coordinates::QUATERNIONIC, 3, 2, Orientation::FREE>;
  auto const problem{std::make_shared<Problem>(Model<Coordinates::QUATERNIONIC, 3>(1.0), REFERENCE, in_line(3, SIDE), PIMUL2)};
  expect_consistent_initial_state(*problem);

  // A turned and turning formation: the quaternion kinematics are consistent with the formation
  // frame and its derivative, d/dt A = A_dot (central differences along the motion)
  Problem::VectorF x{problem->x_ini()};
  x.segment<7>(Problem::ATTITUDE) << 0.9, 0.1, -0.3, 0.2, 0.4, -0.2, 0.7;
  x.segment<4>(Problem::ATTITUDE).normalize();
  Problem::VectorU const u(0.0, 0.0, 0.0, 0.1, 0.2, -0.3);
  Real const t{0.7}, h{1.0e-5};
  Problem::VectorF x_dot{Problem::VectorF::Zero()};
  x_dot.segment<7>(Problem::ATTITUDE) = problem->attitude_rate<Real>(x, u);
  Problem::VectorF const x_p{x + h*x_dot}, x_m{x - h*x_dot};
  Matrix3 const A_dot_fd{(problem->formation_frame<Real>(x_p, t + h) - problem->formation_frame<Real>(x_m, t - h))/(2.0*h)};
  EXPECT_LT((problem->formation_frame_rate<Real>(x, t) - A_dot_fd).norm(), 1.0e-9);

  // The attitude quaternion has unit norm (an invariant), and the formation frame is a rotation
  Matrix3 const A{problem->formation_frame<Real>(x, t)};
  EXPECT_LT((A.transpose()*A - Matrix3::Identity()).norm(), 1.0e-14);
  EXPECT_LT(std::abs(problem->invariants<Real>(x, t)(3)), 1.0e-14); // after the 3 satellite norms
}

TEST(Formation, CoordinatesDescribeTheSameFormation) {
  // The same physical formation, described in different coordinates, has the same constraints
  Offsets const offsets{rhombus(SIDE, PI/3.0)};
  auto const cart{keeping<Coordinates::CARTESIAN, 4>(offsets)};
  auto const equi{keeping<Coordinates::EQUINOCTIAL, 4>(offsets)};
  auto const quat{keeping<Coordinates::QUATERNIONIC, 4>(offsets)};
  for (Real const t : {0.0, 1.0, 3.0}) {
    // Displace the satellites, and evaluate the constraints at a later time
    std::vector<Vector6> states;
    for (Integer i{0}; i < 4; ++i) {
      Vector6 c{REFERENCE.cartesian(0.0, offsets[i])};
      c(i) += 1.0e-5*(i + 1);
      states.push_back(c);
    }
    auto const g_cart{cart->constraints<Real>((Eigen::Vector<Real, 33>() << cart->model().states(states), Vector9::Zero()).finished(), t)};
    auto const g_equi{equi->constraints<Real>((Eigen::Vector<Real, 33>() << equi->model().states(states), Vector9::Zero()).finished(), t)};
    auto const g_quat{quat->constraints<Real>((Eigen::Vector<Real, 41>() << quat->model().states(states), Vector9::Zero()).finished(), t)};
    EXPECT_GT(g_cart.norm(), 1.0e-6);
    EXPECT_LT((g_equi - g_cart).norm(), 1.0e-15);
    EXPECT_LT((g_quat - g_cart).norm(), 1.0e-15);
  }
}

TEST(Formation, ConstraintForcesAreInternal) {
  // The constraint forces G^T lambda have zero resultant (Newton's third law): the multipliers do
  // not move the center of mass
  auto const problem{keeping<Coordinates::EQUINOCTIAL, 4>(square(SIDE))};
  auto x{problem->x_ini()};
  x.tail<9>() << 1.0, -2.0, 3.0, 0.5, 0.1, -0.7, 2.0, 1.0, -1.0;
  auto const c{problem->constraint_accelerations<Real>(x, 1.3)};
  Vector3 resultant(ZEROS_VEC3);
  for (Integer i{0}; i < 4; ++i) {resultant += problem->model().mass(i)*c.segment<3>(3*i);}
  EXPECT_LT(resultant.norm(), 1.0e-14);
  EXPECT_GT(c.norm(), 1.0);
}

TEST(Formation, ThrustIsCommonPlusInternal) {
  // The controls move the formation as a whole: the mass-weighted thrust is the total mass times the
  // common acceleration, and the thrust effort splits into the common and the internal parts
  using Problem = Keeping<Coordinates::QUATERNIONIC, 3>;
  Model<Coordinates::QUATERNIONIC, 3> const model(1.0, Vector3(1.0, 2.0, 0.5));
  Problem const problem(model, REFERENCE, in_line(3, SIDE), PIMUL2);
  Problem::VectorF x{problem.x_ini()};
  x.tail<6>() << 1.0, -2.0, 3.0, 0.5, 0.1, -0.7;
  Problem::VectorU const u(0.3, -0.2, 0.1);
  Real const t{1.3}, mass{3.5};

  auto const thrust{problem.thrust_accelerations<Real>(x, u, t)};
  auto const c{problem.constraint_accelerations<Real>(x, t)};
  Vector3 resultant(ZEROS_VEC3);
  Real internal{0.0};
  for (Integer i{0}; i < 3; ++i) {
    resultant += model.mass(i)*thrust.segment<3>(3*i);
    internal += model.mass(i)*c.segment<3>(3*i).squaredNorm();
  }
  EXPECT_LT((resultant - mass*REFERENCE.frame<Real>(t)*u).norm(), 1.0e-14);
  EXPECT_NEAR(problem.running_cost<Real>(x, u, t), 0.5*(mass*u.squaredNorm() + internal), 1.0e-13);
}

TEST(Formation, RigidMotionGuess) {
  // The rigid motion satisfies the constraints at all times, and its angles are continuous
  auto const problem{keeping<Coordinates::EQUINOCTIAL, 3>(in_line(3, SIDE))};
  EXPECT_LT((problem->rigid_motion(0.0) - problem->x_ini()).norm(), 1.0e-15);
  Real angle_previous{problem->rigid_motion(0.0)(5)};
  for (Real t{0.25}; t <= 2.0*PIMUL2; t += 0.25) {
    auto const x{problem->rigid_motion(t)};
    EXPECT_LT(problem->constraints<Real>(x, t).norm(), 1.0e-14);
    EXPECT_NEAR(x(5) - angle_previous, 0.25, 1.0e-3); // the true longitude advances with n = 1
    angle_previous = x(5);
  }
}

TEST(Formation, ReconfigurationBoundaryConditions) {
  // Starting and ending in the same geometry, the final conditions hold for the rigid motion
  using Problem = Reconfiguration<Coordinates::QUATERNIONIC, 3>;
  Model<Coordinates::QUATERNIONIC, 3> const model(1.0);
  Offsets const line{in_line(3, SIDE)};
  auto const states = [&] (Real const t) {
    std::vector<Vector6> cart;
    for (Vector3 const & offset : line) {cart.push_back(REFERENCE.cartesian(t, offset));}
    return model.states(cart);
  };
  auto const problem{std::make_shared<Problem>(model, REFERENCE, states(0.0), line, 2.0, 0.5*SIDE)};
  auto const b{problem->boundary<Real>(states(0.0), states(2.0))};
  EXPECT_LT(b.norm(), 1.0e-15);

  // The path constraints are the squared distances
  auto const g{problem->path<Real>(states(1.0), Problem::VectorU::Zero(), 1.0)};
  EXPECT_NEAR(g(0), SIDE*SIDE, 1.0e-18);
  EXPECT_NEAR(g(1), 4.0*SIDE*SIDE, 1.0e-18);
  EXPECT_NEAR(problem->path_constraints_lower()(0), 0.25*SIDE*SIDE, 1.0e-20);
}

TEST(FormationMorphing, ShapeMotionIsConsistent) {
  // In any interpolated shape, changing at any rate, the shape motion satisfies the constraints and
  // their rates, and it ends in the final conditions when it reaches the target shape at rest
  using Problem = Morphing<Coordinates::QUATERNIONIC, 3>;
  Offsets const triangle{Vector3(0.0, -SIDE, 0.0), Vector3(0.0, 0.0, SIDE), Vector3(0.0, SIDE, 0.0)};
  Problem const problem(Model<Coordinates::QUATERNIONIC, 3>(1.0), REFERENCE, in_line(3, SIDE), triangle, 2.0);
  EXPECT_LT((problem.shape_motion(0.0, 0.0, 0.0) - problem.x_ini()).norm(), 1.0e-15);
  for (Real const sigma : {0.0, 0.3, 1.0}) {
    for (Real const sigma_dot : {0.0, 0.7}) {
      auto const x{problem.shape_motion(1.3, sigma, sigma_dot)};
      EXPECT_LT(problem.constraints<Real>(x, 1.3).norm(), 1.0e-14);
      EXPECT_LT(problem.constraints_rate<Real>(x, 1.3).norm(), 1.0e-14);
    }
  }
  EXPECT_LT(problem.boundary<Real>(problem.x_ini(), problem.shape_motion(2.0, 1.0, 0.0)).norm(), 1.0e-15);
  EXPECT_NEAR(problem.offsets(0.5)[1].z(), 0.5*SIDE, 1.0e-18);
}

TEST(FormationMorphing, ConstraintsRateIsTheTimeDerivative) {
  // The satellites follow the shape sigma_s(t) = 0.2 + 0.3 t, while the shape states are
  // sigma(t) = 0.1 + 0.5 t: the constraints are (sigma_s - sigma) times the change of the relative
  // offsets, and the constraints rate must be their time derivative
  using Problem = Morphing<Coordinates::EQUINOCTIAL, 3>;
  Offsets const triangle{Vector3(0.0, -SIDE, 0.0), Vector3(0.0, 0.0, SIDE), Vector3(0.0, SIDE, 0.0)};
  Problem const problem(Model<Coordinates::EQUINOCTIAL, 3>(1.0), REFERENCE, in_line(3, SIDE), triangle, 2.0);
  auto const x = [&problem] (Real const t) {
    Problem::VectorF y{problem.shape_motion(t, 0.2 + 0.3*t, 0.3)};
    y.segment<2>(Problem::SHAPE) << 0.1 + 0.5*t, 0.5;
    return y;
  };
  Real const t{0.9}, h{1.0e-4};
  auto const g_dot_fd{((problem.constraints<Real>(x(t + h), t + h) - problem.constraints<Real>(x(t - h), t - h))/(2.0*h)).eval()};
  auto const g_dot{problem.constraints_rate<Real>(x(t), t)};
  EXPECT_LT((g_dot - g_dot_fd).norm(), 1.0e-8*SIDE);
  EXPECT_NEAR(g_dot(2), -0.2*SIDE, 1.0e-12); // the middle satellite moves along N: (0.3 - 0.5) times SIDE
}

TEST(FormationMultistageMorphing, ShapeMotionIsConsistent) {
  // Line, triangle and line again: in any interpolated shape, changing at any rates, the shape motion
  // satisfies the constraints and their rates, and the completed stages satisfy the final conditions
  using Problem = MultistageMorphing<Coordinates::QUATERNIONIC, 3, 2>;
  Offsets const triangle{Vector3(0.0, -SIDE, 0.0), Vector3(0.0, 0.0, SIDE), Vector3(0.0, SIDE, 0.0)};
  Problem const problem(Model<Coordinates::QUATERNIONIC, 3>(1.0), REFERENCE, {in_line(3, SIDE), triangle, in_line(3, SIDE)},
    {{0.0, 0.5}, {1.5, 2.0}}, 2.0);
  EXPECT_LT((problem.shape_motion(0.0, Vector2::Zero(), Vector2::Zero()) - problem.x_ini()).norm(), 1.0e-15);
  for (Vector2 const & sigma : {Vector2(0.0, 0.0), Vector2(0.3, 0.0), Vector2(1.0, 0.6)}) {
    for (Vector2 const & sigma_dot : {Vector2(0.0, 0.0), Vector2(0.7, -0.2)}) {
      auto const x{problem.shape_motion(1.3, sigma, sigma_dot)};
      EXPECT_LT(problem.constraints<Real>(x, 1.3).norm(), 1.0e-14);
      EXPECT_LT(problem.constraints_rate<Real>(x, 1.3).norm(), 1.0e-14);
    }
  }
  EXPECT_LT(problem.boundary<Real>(problem.x_ini(), problem.shape_motion(2.0, Vector2::Ones(), Vector2::Zero())).norm(), 1.0e-15);
  EXPECT_NEAR(problem.offsets(Vector2(0.5, 0.0))[1].z(), 0.5*SIDE, 1.0e-18);
  EXPECT_NEAR(problem.offsets(Vector2(1.0, 0.25))[1].z(), 0.75*SIDE, 1.0e-18);
}

TEST(FormationMultistageMorphing, ConstraintsRateIsTheTimeDerivative) {
  // As for Morphing, with two stages moving at once (not possible in a solution, but the constraints
  // do not know it)
  using Problem = MultistageMorphing<Coordinates::EQUINOCTIAL, 3, 2>;
  Offsets const triangle{Vector3(0.0, -SIDE, 0.0), Vector3(0.0, 0.0, SIDE), Vector3(0.0, SIDE, 0.0)};
  Problem const problem(Model<Coordinates::EQUINOCTIAL, 3>(1.0), REFERENCE, {in_line(3, SIDE), triangle, in_line(3, SIDE)},
    {{0.0, 0.5}, {1.5, 2.0}}, 2.0);
  auto const x = [&problem] (Real const t) {
    Problem::VectorF y{problem.shape_motion(t, Vector2(0.2 + 0.3*t, 0.1*t), Vector2(0.3, 0.1))};
    y.segment<4>(Problem::SHAPE) << 0.1 + 0.5*t, 0.5, 0.4*t, 0.4;
    return y;
  };
  Real const t{0.9}, h{1.0e-4};
  auto const g_dot_fd{((problem.constraints<Real>(x(t + h), t + h) - problem.constraints<Real>(x(t - h), t - h))/(2.0*h)).eval()};
  auto const g_dot{problem.constraints_rate<Real>(x(t), t)};
  EXPECT_LT((g_dot - g_dot_fd).norm(), 1.0e-8*SIDE);
  EXPECT_NEAR(g_dot(2), (0.3 - 0.5 - 0.1 + 0.4)*SIDE, 1.0e-12); // the middle satellite moves along N
}

TEST(FormationMultistageMorphing, IndicatorsOfTheWindows) {
  // One inside (a, b], including the right end, zero outside
  using Problem = MultistageMorphing<Coordinates::CARTESIAN, 3, 2>;
  Offsets const triangle{Vector3(0.0, -SIDE, 0.0), Vector3(0.0, 0.0, SIDE), Vector3(0.0, SIDE, 0.0)};
  Problem const problem(Model<Coordinates::CARTESIAN, 3>(1.0), REFERENCE, {in_line(3, SIDE), triangle, in_line(3, SIDE)},
    {{0.0, 0.5}, {1.5, 2.0}}, 2.0);
  EXPECT_EQ(problem.indicator<Real>(0, 0.0), 0.0);
  EXPECT_EQ(problem.indicator<Real>(0, 0.1), 1.0);
  EXPECT_EQ(problem.indicator<Real>(0, 0.5), 1.0);
  EXPECT_EQ(problem.indicator<Real>(0, 0.6), 0.0);
  EXPECT_EQ(problem.indicator<Real>(1, 1.5), 0.0);
  EXPECT_EQ(problem.indicator<Real>(1, 1.7), 1.0);
  EXPECT_EQ(problem.indicator<Real>(1, 2.0), 1.0);
}

/*\
 |  Simulation of the formation DAE with Radau IIA, without free thrust
\*/

#include <Sandals/Collocation.hh>
#include <Sandals/RungeKutta/RadauIIA5.hh>

namespace
{
  // Simulate a formation-keeping DAE over one orbit, with zero free thrust, by the Radau IIA (order
  // 5) steps of the collocation transcription. Return the Cartesian states of the satellites and the
  // constraint accelerations at the nodes.
  template <Coordinates C, Integer Index = 2>
  struct Simulation
  {
    using Problem = Keeping<C, 4, Index>;
    static constexpr Integer N{Problem::Sizes::N}, U{Problem::Sizes::U}, M{Problem::Sizes::M};

    std::shared_ptr<Problem> problem;
    Sandals::Collocation<Real, 3, N, U, M> nlp;
    bool succeeded{false};

    explicit Simulation(Offsets const & offsets, Integer const intervals = 60)
      : problem(std::make_shared<Problem>(Model<C, 4>(1.0), REFERENCE, offsets, PIMUL2)),
        nlp(problem, Sandals::RadauIIA5Tableau<Real>(), intervals)
    {
      this->succeeded = this->nlp.simulate_guess(this->problem->x_ini(), [] (Real) {return Problem::VectorU::Zero().eval();});
    }

    typename Problem::VectorF x(Integer const k) const {return this->nlp.x(this->nlp.guess(), k);}
    Real t(Integer const k) const {return this->nlp.t_mesh()(k);}
    Vector6 cartesian(Integer const k, Integer const i) const {return this->problem->model().template cartesian<Real>(this->x(k), i);}
  };
} // namespace

TEST(FormationDAE, MultipliersAreTheHillStationKeepingForces) {
  // A square in the radial/cross-track plane is not a natural motion: holding it requires, by the
  // Hill-Clohessy-Wiltshire equations, the relative accelerations (-3 n^2 x, 0, n^2 z) (LVLH frame),
  // which the multipliers provide (the center of the formation follows the reference orbit)
  Offsets const offsets{square(SIDE, Plane::RADIAL_CROSS)};
  Simulation<Coordinates::EQUINOCTIAL> const sim(offsets);
  ASSERT_TRUE(sim.succeeded);
  Real const n{REFERENCE.mean_motion()};
  for (Integer k{1}; k <= sim.nlp.intervals(); k += 10) {
    Real const t{sim.t(k)};
    EXPECT_LT(sim.problem->constraints<Real>(sim.x(k), t).norm(), 1.0e-10*SIDE);
    auto const c{sim.problem->constraint_accelerations<Real>(sim.x(k), t)};
    for (Integer i{0}; i < 4; ++i) {
      Vector3 const hill(-3.0*n*n*offsets[i].x(), 0.0, n*n*offsets[i].z());
      Vector3 const c_lvlh{REFERENCE.frame<Real>(t).transpose()*c.segment<3>(3*i)};
      EXPECT_LT((c_lvlh - hill).norm(), 1.0e-2*hill.norm()) << "satellite " << i << ", t = " << t; // O(size) nonlinearity
    }
  }
}

TEST(FormationDAE, SameTrajectoryInAllCoordinates) {
  Offsets const offsets{rhombus(SIDE, PI/3.0, Plane::ALONG_CROSS)};
  Simulation<Coordinates::CARTESIAN> const cartesian(offsets);
  Simulation<Coordinates::EQUINOCTIAL> const equinoctial(offsets);
  Simulation<Coordinates::QUATERNIONIC> const quaternionic(offsets);
  ASSERT_TRUE(cartesian.succeeded && equinoctial.succeeded && quaternionic.succeeded);
  // The elements are nearly constant and their discretization error is negligible, while the
  // Cartesian states rotate once per orbit (Radau IIA5 error of order h^5, the same for all the
  // satellites): the relative geometry agrees to round-off, the absolute positions to the
  // discretization error of the Cartesian states
  Integer const end{cartesian.nlp.intervals()};
  for (Integer i{0}; i < 4; ++i) {
    EXPECT_LT((quaternionic.cartesian(end, i) - equinoctial.cartesian(end, i)).norm(), 1.0e-12);
    EXPECT_LT((equinoctial.cartesian(end, i) - cartesian.cartesian(end, i)).norm(), 1.0e-6);
    Vector6 const relative_cart{cartesian.cartesian(end, i) - cartesian.cartesian(end, 0)};
    Vector6 const relative_equi{equinoctial.cartesian(end, i) - equinoctial.cartesian(end, 0)};
    EXPECT_LT((relative_equi - relative_cart).norm(), 1.0e-12);
  }
  // The multipliers (constraint forces in the reference frame) agree
  constexpr Integer G{3*3};
  EXPECT_LT((equinoctial.x(end).tail<G>() - cartesian.x(end).tail<G>()).norm(), 1.0e-6*cartesian.x(end).tail<G>().norm());
  EXPECT_LT((quaternionic.x(end).tail<G>() - cartesian.x(end).tail<G>()).norm(), 1.0e-6*cartesian.x(end).tail<G>().norm());
  // The quaternions stay unitary and the formation holds (projection on the invariants at the nodes)
  EXPECT_LT(quaternionic.problem->system()->h(quaternionic.x(end), PIMUL2).norm(), 1.0e-12);
}

TEST(FormationDAE, Index3AndIndex2Agree) {
  // In Cartesian coordinates (Hessenberg form) the index-3 formulation is well posed, and it gives
  // the same trajectory and multipliers as the index-2 one
  Offsets const offsets{square(SIDE, Plane::RADIAL_CROSS)};
  Simulation<Coordinates::CARTESIAN, 3> const index3(offsets);
  Simulation<Coordinates::CARTESIAN, 2> const index2(offsets);
  ASSERT_TRUE(index3.succeeded && index2.succeeded);
  Integer const end{index3.nlp.intervals()};
  for (Integer i{0}; i < 4; ++i) {EXPECT_LT((index3.cartesian(end, i) - index2.cartesian(end, i)).norm(), 1.0e-7);}

  // The multipliers of the index-3 formulation converge with a reduced order (Hairer and Wanner,
  // Solving ODEs II, Section VII.4): the gap with the index-2 ones shrinks with the step size
  constexpr Integer G{3*3};
  auto const gap = [] (auto const & a, auto const & b) {
    Integer const n{a.nlp.intervals()};
    return (a.x(n).template tail<G>() - b.x(n).template tail<G>()).norm() / b.x(n).template tail<G>().norm();
  };
  Simulation<Coordinates::CARTESIAN, 3> const index3_fine(offsets, 120);
  Simulation<Coordinates::CARTESIAN, 2> const index2_fine(offsets, 120);
  ASSERT_TRUE(index3_fine.succeeded && index2_fine.succeeded);
  EXPECT_LT(gap(index3, index2), 1.0e-3);
  EXPECT_LT(gap(index3_fine, index2_fine), 0.3*gap(index3, index2));
}
