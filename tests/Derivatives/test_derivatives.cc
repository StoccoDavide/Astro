/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *\
 * Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                      *
 *                                                                                               *
 * The Astro project is distributed under the BSD 2-Clause License.                              *
 *                                                                                               *
 * Davide Stocco                                                               Enrico Bertolazzi *
 * University of Trento                                                     University of Trento *
 * e-mail: davide.stocco@unitn.it                             e-mail: enrico.bertolazzi@unitn.it *
\* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

// Exact derivatives (CppAD) of the formation DAEs, compared with finite differences of the residual
// evaluated with real numbers: Jacobians and multiplier-weighted Hessians of the DAE, of the
// invariants, of the boundary and path constraints, and of the cost.

#include <gtest/gtest.h>

#include "Astro/Formation.hh"
#include "Astro/InertialFormation.hh"
#include <Sandals/FiniteDifferences.hh>

using namespace Astro;
using namespace Astro::Formation;

namespace
{
  ReferenceOrbit const REFERENCE{1.0, 1.0, 0.6, 0.3, 0.2};
  Real const SIDE{1.0e-2};

  // Relative error between two matrices
  template <typename A, typename B>
  Real relative_error(A const & a, B const & b) {return (a - b).norm() / std::max(1.0, b.norm());}

  // A perturbed, generic point (states, derivatives, controls, time) near a consistent state
  template <typename Problem>
  struct Point
  {
    typename Problem::VectorF x, x_dot;
    typename Problem::VectorU u;
    Real t{0.8};
    explicit Point(Problem const & problem)
    {
      x = problem.x_ini();
      for (Integer i{0}; i < x.size(); ++i) {x(i) += 1.0e-3*std::sin(1.0 + i);} // also the multipliers
      x_dot = Problem::VectorF::NullaryExpr([] (Integer i) {return 0.1*std::cos(2.0 + i);});
      u = Problem::VectorU::NullaryExpr([] (Integer i) {return 1.0e-3*std::sin(3.0 + i);});
    }
  };

  // Check the derivatives of the DAE, of the invariants, and of the cost of a problem
  template <typename Problem>
  void check_derivatives(Problem const & problem, Real const tolerance = 1.0e-7)
  {
    using VectorF = typename Problem::VectorF;
    using VectorU = typename Problem::VectorU;
    constexpr Integer N{VectorF::RowsAtCompileTime}, U{VectorU::RowsAtCompileTime};
    Point<Problem> const p(problem);
    auto const & sys{problem.system()};
    SCOPED_TRACE(problem.name());

    // The recorded residual equals the residual evaluated with real numbers
    EXPECT_LT(relative_error(sys->F(p.x, p.x_dot, p.u, p.t), problem.residual(p.x, p.x_dot, p.u, p.t)), 1.0e-14);

    // Jacobians of the DAE
    auto const F_x = [&] (VectorF const & z) {return problem.residual(z, p.x_dot, p.u, p.t);};
    auto const F_x_dot = [&] (VectorF const & z) {return problem.residual(p.x, z, p.u, p.t);};
    auto const F_u = [&] (VectorU const & z) {return problem.residual(p.x, p.x_dot, z, p.t);};
    EXPECT_LT(relative_error(sys->JF_x(p.x, p.x_dot, p.u, p.t), Sandals::finite_differences_jacobian<Real, N, N>(F_x, p.x)), tolerance);
    EXPECT_LT(relative_error(sys->JF_x_dot(p.x, p.x_dot, p.u, p.t), Sandals::finite_differences_jacobian<Real, N, N>(F_x_dot, p.x_dot)), tolerance);
    EXPECT_LT(relative_error(sys->JF_u(p.x, p.x_dot, p.u, p.t), Sandals::finite_differences_jacobian<Real, N, U>(F_u, p.u)), tolerance);

    // Hessians of the multiplier-weighted DAE, as finite differences of the exact Jacobians
    VectorF const l{VectorF::NullaryExpr([] (Integer i) {return std::cos(0.5 + i);})};
    auto const grad_x = [&] (VectorF const & z) {return VectorF(sys->JF_x(z, p.x_dot, p.u, p.t).transpose()*l);};
    auto const grad_u = [&] (VectorU const & z) {return VectorU(sys->JF_u(p.x, p.x_dot, z, p.t).transpose()*l);};
    EXPECT_LT(relative_error(sys->HF_x_x(p.x, p.x_dot, p.u, p.t, l), Sandals::finite_differences_jacobian<Real, N, N>(grad_x, p.x)), tolerance);
    EXPECT_LT(relative_error(sys->HF_u_u(p.x, p.x_dot, p.u, p.t, l), Sandals::finite_differences_jacobian<Real, U, U>(grad_u, p.u)), tolerance);
    auto const grad_x_of_u = [&] (VectorU const & z) {return VectorF(sys->JF_x(p.x, p.x_dot, z, p.t).transpose()*l);};
    EXPECT_LT(relative_error(sys->HF_x_u(p.x, p.x_dot, p.u, p.t, l), Sandals::finite_differences_jacobian<Real, N, U>(grad_x_of_u, p.u)), tolerance);

    // Invariants
    constexpr Integer M{std::decay_t<decltype(*sys)>::VectorH::RowsAtCompileTime};
    if constexpr (M > 0) {
      auto const h = [&] (VectorF const & z) {return problem.template invariants<Real>(z, p.t);};
      EXPECT_LT(relative_error(sys->h(p.x, p.t), h(p.x)), 1.0e-14);
      EXPECT_LT(relative_error(sys->Jh_x(p.x, p.t), Sandals::finite_differences_jacobian<Real, M, N>(h, p.x)), tolerance);
    }

    // Cost: gradient and Hessian of the Lagrange term
    using VectorP = typename Problem::VectorP;
    VectorP z; z << p.x, p.u;
    auto const L = [&] (VectorP const & w) {return problem.lagrange(w.template head<N>(), w.template tail<U>(), p.t);};
    auto const dL = [&] (VectorP const & w) {return problem.lagrange_gradient(w.template head<N>(), w.template tail<U>(), p.t);};
    EXPECT_LT(relative_error(problem.lagrange_gradient(p.x, p.u, p.t), Sandals::finite_differences_gradient<Real, N + U>(L, z)), tolerance);
    EXPECT_LT(relative_error(problem.lagrange_hessian(p.x, p.u, p.t), Sandals::finite_differences_jacobian<Real, N + U, N + U>(dL, z)), tolerance);
  }

  template <Coordinates C, Integer K, Integer Index>
  void check_keeping(Offsets const & offsets)
  {
    auto const problem{std::make_shared<Keeping<C, K, Index>>(Model<C, K>(1.0), REFERENCE, offsets, PIMUL2)};
    check_derivatives(*problem);
  }
} // namespace

TEST(Derivatives, KeepingIndex3) {
  check_keeping<Coordinates::CARTESIAN, 3, 3>(in_line(3, SIDE));
  check_keeping<Coordinates::EQUINOCTIAL, 3, 3>(in_line(3, SIDE));
  check_keeping<Coordinates::QUATERNIONIC, 3, 3>(in_line(3, SIDE));
}

TEST(Derivatives, KeepingIndex2) {
  check_keeping<Coordinates::CARTESIAN, 3, 2>(in_line(3, SIDE));
  check_keeping<Coordinates::EQUINOCTIAL, 3, 2>(in_line(3, SIDE));
  check_keeping<Coordinates::QUATERNIONIC, 3, 2>(in_line(3, SIDE));
}

TEST(Derivatives, KeepingSquareAndRhombus) {
  check_keeping<Coordinates::QUATERNIONIC, 4, 3>(square(SIDE, Plane::RADIAL_CROSS));
  check_keeping<Coordinates::EQUINOCTIAL, 4, 2>(rhombus(SIDE, PI/3.0));
}

TEST(Derivatives, KeepingFreeOrientation) {
  using Model3 = Model<Coordinates::QUATERNIONIC, 3>;
  check_derivatives(Keeping<Coordinates::QUATERNIONIC, 3, 2, Orientation::FREE>(Model3(1.0), REFERENCE, in_line(3, SIDE), PIMUL2));
  Offsets const triangle{Vector3(0.0, -SIDE, 0.0), Vector3(SIDE, 0.0, SIDE), Vector3(0.0, SIDE, 0.0)};
  check_derivatives(Keeping<Coordinates::CARTESIAN, 3, 3, Orientation::FREE>(Model<Coordinates::CARTESIAN, 3>(1.0),
    REFERENCE, triangle, PIMUL2));
}

TEST(Derivatives, Reconfiguration) {
  using Problem = Reconfiguration<Coordinates::QUATERNIONIC, 3>;
  using VectorF = Problem::VectorF;
  constexpr Integer N{VectorF::RowsAtCompileTime};
  Model<Coordinates::QUATERNIONIC, 3> const model(1.0);
  std::vector<Vector6> cart;
  for (Vector3 const & offset : in_line(3, SIDE)) {cart.push_back(REFERENCE.cartesian(0.0, offset));}
  Offsets const triangle{Vector3(0.0, -SIDE, 0.0), Vector3(0.0, 0.0, SIDE), Vector3(0.0, SIDE, 0.0)};
  auto const problem{std::make_shared<Problem>(model, REFERENCE, model.states(cart), triangle, 2.0, 0.1*SIDE)};
  check_derivatives(*problem);

  // Boundary and path constraints
  Point<Problem> const p(*problem);
  VectorF x_end{p.x};
  x_end(7) += 0.3; // move along the orbit
  using VectorB = Problem::VectorB;
  VectorB z; z << p.x, x_end;
  auto const b = [&] (VectorB const & w) {return problem->boundary_conditions(w.head<N>(), w.tail<N>());};
  EXPECT_LT(relative_error(problem->boundary_conditions_jacobian(p.x, x_end),
    Sandals::finite_differences_jacobian<Real, Eigen::Dynamic, 2*N>(b, z, problem->boundary_conditions_number())), 1.0e-7);
  auto const g = [&] (VectorF const & w) {return problem->path_constraints(w, p.u, p.t);};
  EXPECT_LT(relative_error(problem->path_constraints_jacobian(p.x, p.u, p.t).leftCols(N),
    Sandals::finite_differences_jacobian<Real, Eigen::Dynamic, N>(g, p.x, problem->path_constraints_number())), 1.0e-7);
}

TEST(Derivatives, InertialAlignment) {
  // A coronagraph-occulter pair on a circular orbit (nondimensional units), in science around the
  // point of the check (t = 0.8), with one resize window inside the horizon and one outside it. The
  // baseline is 1e-3 orbit radii: with a realistic 1e-5 the alignment, divided by the baseline,
  // amplifies the round-off of the finite differences (not of the exact derivatives) above 1e-7
  AlignmentData data;
  data.baseline = 1.0e-3;
  data.resized = 0.7e-3;
  data.mass_o = 0.6;
  data.force_c = data.force_o = 1.0e-3;
  data.science = {{0.5, 1.5}};
  data.resize = {{{0.6, 0.7}, {3.0, 4.0}}};
  Ephemeris::SunAnalytic const sun(9939.5, 1000.0);
  Vector6 const c(1.0, 0.0, 0.0, 0.0, 1.0, 0.0);
  Vector6 const o{c + (Vector6() << 0.0, 0.0, data.baseline, 0.0, 0.0, 0.0).finished()};
  check_derivatives(InertialAlignment<Coordinates::QUATERNIONIC, Treatment::DAE>(data, sun, Constellation::Environment{}, c, o, 2.0));
  check_derivatives(InertialAlignment<Coordinates::QUATERNIONIC, Treatment::NODES>(data, sun, Constellation::Environment{}, c, o, 2.0));
}
