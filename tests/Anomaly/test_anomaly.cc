/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *\
 * Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                      *
 *                                                                                               *
 * The Astro project is distributed under the BSD 2-Clause License.                              *
 *                                                                                               *
 * Davide Stocco                                                               Enrico Bertolazzi *
 * University of Trento                                                     University of Trento *
 * e-mail: davide.stocco@unitn.it                             e-mail: enrico.bertolazzi@unitn.it *
\* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

// Anomaly conversions: round trips through all the anomalies and longitudes, including the circular
// orbits (e = 0), and comparisons against closed-form values.

#include <gtest/gtest.h>

#include "Astro/OrbitalElements.hh"

using namespace Astro;
using namespace Astro::OrbitalElements;

// Expect two angles to be equal modulo 2*pi
#define EXPECT_ANGLE_NEAR(a, b, tol) EXPECT_NEAR(AngleDifference((a), (b)), 0.0, (tol))

TEST(Anomaly, KnownValues) {
  // Circular orbits: all the anomalies coincide
  for (Real const nu : {0.0, 1.0, 3.0, 5.5}) {
    EXPECT_ANGLE_NEAR(nu_to_E(nu, 0.0), nu, 1.0e-15);
    EXPECT_ANGLE_NEAR(nu_to_M(nu, 0.0), nu, 1.0e-15);
    EXPECT_ANGLE_NEAR(E_to_nu(nu, 0.0), nu, 1.0e-15);
    EXPECT_ANGLE_NEAR(M_to_E(nu, 0.0), nu, 1.0e-15);
  }
  // Periapsis and apoapsis are fixed points
  for (Real const e : {0.1, 0.5, 0.9}) {
    EXPECT_ANGLE_NEAR(nu_to_M(0.0, e), 0.0, 1.0e-15);
    EXPECT_ANGLE_NEAR(nu_to_M(PI, e), PI, 1.0e-15);
  }
  // Closed form: tan(E/2) = sqrt((1 - e)/(1 + e)) tan(nu/2)
  Real const e{0.3}, nu{1.2};
  EXPECT_NEAR(nu_to_E(nu, e), 2.0*std::atan(std::sqrt((1.0 - e)/(1.0 + e))*std::tan(nu/2.0)), 1.0e-15);
  // Kepler's equation
  Real const E{M_to_E(2.0, 0.7)};
  EXPECT_NEAR(E - 0.7*std::sin(E), 2.0, 1.0e-14);
}

TEST(Anomaly, HyperbolicAnomaly) {
  for (Real const e : {1.1, 2.0, 5.0}) {
    for (Real const M : {-20.0, -1.0, 0.3, 4.0, 50.0}) {
      Real const H{M_to_H(M, e)};
      EXPECT_NEAR(H_to_M(H, e), M, 1.0e-10*std::max(1.0, std::abs(M)));
    }
    EXPECT_NEAR(H_to_nu(0.0, e), 0.0, 1.0e-15);
  }
}

TEST(Anomaly, KeplerSolverWithFixedIterations) {
  // The scalar-generic solver (used in the automatic differentiation) matches the adaptive one
  for (Real e{0.0}; e <= 0.95; e += 0.05) {
    for (Real M{-PI}; M <= 3.0*PI; M += 0.1) {
      Real const E{Conversions::mean_to_eccentric_anomaly<Real>(M, e)};
      EXPECT_NEAR(E - e*std::sin(E), M, 1.0e-13) << "e = " << e << ", M = " << M;
    }
  }
}

class AnomalyRoundTrip : public testing::TestWithParam<std::tuple<Real, Real, Factor>> {};

TEST_P(AnomalyRoundTrip, AllAnomalies) {
  auto const [e, nu, I] = GetParam();
  Keplerian const kepl(1.0, e, 0.3, 0.4, 0.5);

  Anomaly anom;
  anom.set_nu(nu, kepl, I);
  Anomaly const reference{anom};
  EXPECT_ANGLE_NEAR(anom.nu, nu, 1.0e-14);

  auto const expect_same = [&reference] (Anomaly const & a) {
    EXPECT_ANGLE_NEAR(a.nu, reference.nu, 1.0e-12);
    EXPECT_ANGLE_NEAR(a.M, reference.M, 1.0e-12);
    EXPECT_ANGLE_NEAR(a.E, reference.E, 1.0e-12);
    EXPECT_ANGLE_NEAR(a.L, reference.L, 1.0e-12);
    EXPECT_ANGLE_NEAR(a.lambda, reference.lambda, 1.0e-12);
  };
  anom.set_M(reference.M, kepl, I);           expect_same(anom);
  anom.set_E(reference.E, kepl, I);           expect_same(anom);
  anom.set_L(reference.L, kepl, I);           expect_same(anom);
  anom.set_lambda(reference.lambda, kepl, I); expect_same(anom);
}

INSTANTIATE_TEST_SUITE_P(Anomaly, AnomalyRoundTrip, testing::Combine(
  testing::Values(0.0, 0.01, 0.2, 0.6, 0.9),
  testing::Values(0.0, 0.1, 1.5, PI, 4.0, PIMUL2 - 1.0e-3),
  testing::Values(Factor::POSIGRADE, Factor::RETROGRADE)));
