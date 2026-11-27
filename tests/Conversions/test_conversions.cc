/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *\
 * Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                      *
 *                                                                                               *
 * The Astro project is distributed under the BSD 2-Clause License.                              *
 *                                                                                               *
 * Davide Stocco                                                               Enrico Bertolazzi *
 * University of Trento                                                     University of Trento *
 * e-mail: davide.stocco@unitn.it                             e-mail: enrico.bertolazzi@unitn.it *
\* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

// Conversions between Cartesian, Keplerian, equinoctial, and quaternionic coordinates: round trips
// on a grid of orbits that includes the singular cases (circular, equatorial, polar, retrograde),
// consistency between the representations, and properties of the reference frames.

#include <gtest/gtest.h>

#include "Astro/OrbitalElements.hh"

using namespace Astro;
using namespace Astro::Conversions;

namespace
{
  Real const MU{1.0};

  // Relative distance between two Cartesian states (position and velocity scaled separately)
  Real distance(Vector6 const & a, Vector6 const & b)
  {
    return std::max((a.head<3>() - b.head<3>()).norm()/b.head<3>().norm(),
                    (a.tail<3>() - b.tail<3>()).norm()/b.tail<3>().norm());
  }

  // Expect a rotation matrix (orthonormal, positive determinant)
  void expect_rotation(Rotation const & R)
  {
    EXPECT_LT((R.transpose()*R - IDENTITY_MAT3).norm(), 1.0e-14);
    EXPECT_NEAR(R.determinant(), 1.0, 1.0e-14);
  }
} // namespace

/*\
 |  Round trips on a grid of orbits
\*/

class ConversionsRoundTrip : public testing::TestWithParam<std::tuple<Real, Real, Real>> {
protected:
  // Cartesian states with all the remaining angles on a grid
  std::vector<Vector6> states() const
  {
    auto const [a, e, i] = GetParam();
    std::vector<Vector6> cart;
    for (Real const Omega : {0.0, 1.0, 4.0}) {
      for (Real const omega : {0.0, 2.0, 5.0}) {
        for (Real const nu : {0.0, 0.7, 3.0, 6.0}) {
          Vector6 kepl; kepl << a, e, i, Omega, omega, nu;
          cart.push_back(keplerian_to_cartesian<Real>(kepl, MU));
        }
      }
    }
    return cart;
  }
};

TEST_P(ConversionsRoundTrip, Keplerian) {
  for (Vector6 const & cart : this->states()) {
    EXPECT_LT(distance(keplerian_to_cartesian<Real>(cartesian_to_keplerian(cart, MU), MU), cart), 1.0e-12);
  }
}

TEST_P(ConversionsRoundTrip, Equinoctial) {
  Real const i{std::get<2>(GetParam())};
  for (Vector6 const & cart : this->states()) {
    if (i < PI - 0.1) { // posigrade elements are singular at i = pi
      EXPECT_LT(distance(equinoctial_to_cartesian<Real>(cartesian_to_equinoctial(cart, MU, 1.0), MU, 1.0), cart), 1.0e-12);
    }
    if (i > 0.1) {      // retrograde elements are singular at i = 0
      EXPECT_LT(distance(equinoctial_to_cartesian<Real>(cartesian_to_equinoctial(cart, MU, -1.0), MU, -1.0), cart), 1.0e-12);
    }
  }
}

TEST_P(ConversionsRoundTrip, Quaternionic) {
  for (Vector6 const & cart : this->states()) {
    Vector8 const quat{cartesian_to_quaternionic(cart, MU)};
    EXPECT_NEAR(quat.segment<4>(3).norm(), 1.0, 1.0e-15);
    EXPECT_NEAR(quat.segment<2>(1).norm(), std::get<1>(GetParam()), 1.0e-12);
    EXPECT_LT(distance(quaternionic_to_cartesian<Real>(quat, MU), cart), 1.0e-12);
  }
}

TEST_P(ConversionsRoundTrip, KeplerianInvariants) {
  auto const [a, e, i] = GetParam();
  for (Vector6 const & cart : this->states()) {
    Vector6 const kepl{cartesian_to_keplerian(cart, MU)};
    EXPECT_NEAR(kepl(0), a, 1.0e-12*a);
    EXPECT_NEAR(kepl(1), e, 1.0e-12);
    EXPECT_NEAR(kepl(2), i, 1.0e-7); // acos-like conditioning near i = 0 and i = pi
  }
}

INSTANTIATE_TEST_SUITE_P(Conversions, ConversionsRoundTrip, testing::Combine(
  testing::Values(0.7, 1.0, 3.0),                       // semi-major axis
  testing::Values(0.0, 1.0e-4, 0.3, 0.8),                // eccentricity (with circular orbits)
  testing::Values(0.0, 1.0e-6, 0.5, PIDIV2, 2.5, PI)));  // inclination (with equatorial orbits)

/*\
 |  Consistency between the representations
\*/

TEST(Conversions, CircularEquatorialOrbit) {
  Vector6 kepl; kepl << 2.0, 0.0, 0.0, 0.0, 0.0, 0.0;
  Vector6 const cart{keplerian_to_cartesian<Real>(kepl, MU)};
  EXPECT_LT((cart.head<3>() - Vector3(2.0, 0.0, 0.0)).norm(), 1.0e-15);
  EXPECT_LT((cart.tail<3>() - Vector3(0.0, std::sqrt(0.5), 0.0)).norm(), 1.0e-15);
}

TEST(Conversions, QuaternionicExtendsEquinoctial) {
  // For posigrade orbits, the default ideal frame is the equinoctial frame: h = q1/q0, k = q2/q0,
  // q3 = 0, and the in-plane elements coincide
  Vector6 kepl; kepl << 1.3, 0.2, 1.1, 0.8, 2.0, 4.0;
  Vector6 const cart{keplerian_to_cartesian<Real>(kepl, MU)};
  Vector6 const equi{cartesian_to_equinoctial(cart, MU)};
  Vector8 const quat{cartesian_to_quaternionic(cart, MU)};
  EXPECT_NEAR(quat(0), equi(0), 1.0e-14);
  EXPECT_NEAR(quat(1), equi(1), 1.0e-14);
  EXPECT_NEAR(quat(2), equi(2), 1.0e-14);
  EXPECT_NEAR(quat(4)/quat(3), equi(3), 1.0e-14);
  EXPECT_NEAR(quat(5)/quat(3), equi(4), 1.0e-14);
  EXPECT_NEAR(quat(6), 0.0, 1.0e-15);
  EXPECT_NEAR(AngleDifference(quat(7), equi(5)), 0.0, 1.0e-14);
  // q = [cos(i/2), sin(i/2) cos(Omega), sin(i/2) sin(Omega), 0]
  EXPECT_NEAR(quat(3), std::cos(kepl(2)/2.0), 1.0e-14);
  EXPECT_NEAR(quat(4), std::sin(kepl(2)/2.0)*std::cos(kepl(3)), 1.0e-14);
}

TEST(Conversions, QuaternionicGaugeFreedom) {
  // A twist of the ideal frame about the orbit normal, compensated by the in-plane elements,
  // describes the same orbit
  Vector6 kepl; kepl << 1.0, 0.4, 0.6, 1.0, 2.0, 3.0;
  Vector6 const cart{keplerian_to_cartesian<Real>(kepl, MU)};
  Vector8 quat{cartesian_to_quaternionic(cart, MU)};
  Real const psi{0.9};
  Vector4 const q{quat.segment<4>(3)};
  Vector4 const twist(std::cos(psi/2.0), 0.0, 0.0, std::sin(psi/2.0));
  quat.segment<4>(3) << q(0)*twist(0) - q(3)*twist(3), q(1)*twist(0) + q(2)*twist(3),
                        q(2)*twist(0) - q(1)*twist(3), q(3)*twist(0) + q(0)*twist(3); // q (x) twist
  Real const f{quat(1)}, g{quat(2)};
  quat(1) =  std::cos(psi)*f + std::sin(psi)*g;
  quat(2) = -std::sin(psi)*f + std::cos(psi)*g;
  quat(7) -= psi;
  EXPECT_LT(distance(quaternionic_to_cartesian<Real>(quat, MU), cart), 1.0e-13);
}

TEST(Conversions, KeplerianEquinoctialStructures) {
  using namespace Astro::OrbitalElements;
  for (Factor const I : {Factor::POSIGRADE, Factor::RETROGRADE}) {
    Real const i{I == Factor::POSIGRADE ? 0.4 : 2.7};
    Keplerian const kepl(1.5, 0.25, i, 0.7, 1.9);
    Real const nu{2.2};

    // Keplerian -> equinoctial directly, and through the Cartesian state
    Equinoctial equi_direct, equi_cart;
    keplerian_to_equinoctial(kepl, I, equi_direct);
    Cartesian cart;
    keplerian_to_cartesian(kepl, nu, MU, cart);
    Real const L{cartesian_to_equinoctial(cart, MU, equi_cart, I)};
    EXPECT_LT((equi_direct.vector() - equi_cart.vector()).norm(), 1.0e-13);
    EXPECT_NEAR(AngleDifference(L, nu_to_L(nu, kepl, I)), 0.0, 1.0e-13);

    // Equinoctial -> Keplerian
    Keplerian kepl_back;
    equinoctial_to_keplerian(equi_direct, kepl_back, I);
    EXPECT_LT((kepl_back.vector() - kepl.vector()).norm(), 1.0e-13);
  }
}

/*\
 |  Reference frames
\*/

TEST(Conversions, Frames) {
  expect_rotation(perifocal_frame<Real>(0.3, 1.2, 2.1));
  expect_rotation(equinoctial_frame<Real>(0.3, -0.7, 1.0));
  expect_rotation(equinoctial_frame<Real>(0.3, -0.7, -1.0));
  expect_rotation(quaternion_to_rotation<Real>(Vector4(2.0, -1.0, 0.5, 3.0))); // not unitary
  expect_rotation(rtn_frame<Real>(Vector3(1.0, 0.2, 0.1), Vector3(-0.1, 1.0, 0.3)));

  // The quaternion of a rotation matrix is its inverse map
  Rotation const R{quaternion_to_rotation<Real>(Vector4(0.5, 0.1, -0.7, 0.2).normalized())};
  EXPECT_LT((quaternion_to_rotation<Real>(rotation_to_quaternion(R)) - R).norm(), 1.0e-14);

  // The RTN frame of a Keplerian state is the perifocal frame rotated by the true anomaly
  Vector6 kepl; kepl << 1.0, 0.3, 0.5, 1.0, 2.0, 0.8;
  Vector6 const cart{keplerian_to_cartesian<Real>(kepl, MU)};
  Rotation const rtn{rtn_frame<Real>(cart.head<3>(), cart.tail<3>())};
  Rotation const pqw{perifocal_frame<Real>(kepl(2), kepl(3), kepl(4))};
  EXPECT_LT((rtn - pqw*AngleAxis(kepl(5), Vector3::UnitZ()).toRotationMatrix()).norm(), 1.0e-14);
}
