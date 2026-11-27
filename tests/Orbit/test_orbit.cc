/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *\
 * Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                      *
 *                                                                                               *
 * The Astro project is distributed under the BSD 2-Clause License.                              *
 *                                                                                               *
 * Davide Stocco                                                               Enrico Bertolazzi *
 * University of Trento                                                     University of Trento *
 * e-mail: davide.stocco@unitn.it                             e-mail: enrico.bertolazzi@unitn.it *
\* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

// Orbit and Body classes: consistency of the stored representations, invariants of the Keplerian
// motion, reference frames, and the closed-form (Keplerian) propagation.

#include <gtest/gtest.h>

#include "Astro/Body.hh"
#include "Astro/Planets.hh"

using namespace Astro;
using namespace Astro::OrbitalElements;

namespace
{
  Orbit make_orbit(Factor const I, Real const i)
  {
    Orbit orbit;
    orbit.set_mu(1.0);
    orbit.set_factor(I);
    orbit.set_keplerian(1.4, 0.2, i, 0.5, 1.3, 2.0);
    return orbit;
  }
} // namespace

TEST(Orbit, RepresentationsAreConsistent) {
  for (Factor const I : {Factor::POSIGRADE, Factor::RETROGRADE}) {
    Orbit orbit{make_orbit(I, I == Factor::POSIGRADE ? 0.4 : 2.6)};
    Vector6 const cart{orbit.cartesian().vector()};
    EXPECT_EQ(orbit.type(), Type::ELLIPTIC);
    EXPECT_NEAR(orbit.nu(), 2.0, 1.0e-13);

    // Setting the state from any representation gives back the same Cartesian state
    Orbit copy{orbit};
    copy.set_equinoctial(orbit.equinoctial(), orbit.L());
    EXPECT_LT((copy.cartesian().vector() - cart).norm(), 1.0e-13);
    copy.set_quaternionic(orbit.quaternionic(), orbit.theta());
    EXPECT_LT((copy.cartesian().vector() - cart).norm(), 1.0e-13);
    copy.set_keplerian(orbit.keplerian(), orbit.nu());
    EXPECT_LT((copy.cartesian().vector() - cart).norm(), 1.0e-13);
  }
}

TEST(Orbit, InvariantsAndFrames) {
  for (Factor const I : {Factor::POSIGRADE, Factor::RETROGRADE}) {
    Orbit const orbit{make_orbit(I, I == Factor::POSIGRADE ? 0.4 : 2.6)};
    Vector3 const r{orbit.cartesian().r}, v{orbit.cartesian().v};
    Real const mu{orbit.mu()};

    EXPECT_LT((orbit.invariant_L() - r.cross(v)).norm(), 1.0e-14);
    EXPECT_LT((orbit.invariant_A() - (v.cross(r.cross(v)) - mu*r.normalized())).norm(), 1.0e-14);
    EXPECT_NEAR(orbit.energy(), v.squaredNorm()/2.0 - mu/r.norm(), 1.0e-14);
    EXPECT_NEAR(orbit.energy(), -mu/(2.0*orbit.keplerian().a), 1.0e-14);
    EXPECT_NEAR(orbit.period(), PIMUL2*std::sqrt(Power3(1.4)), 1.0e-12);

    // The RTN frame computed from the equinoctial elements and from the Cartesian state
    Rotation const rtn{orbit.cartesian_to_frenet_rtn(r, v)};
    EXPECT_LT((orbit.equinoctial_to_frenet_rtn(orbit.L()) - rtn).norm(), 1.0e-14);
    Vector3 const vec(0.3, -1.0, 2.0);
    EXPECT_LT((orbit.equinoctial_rtn_to_xyz(orbit.L(), vec) - rtn*vec).norm(), 1.0e-14);
    EXPECT_LT((orbit.equinoctial_xyz_to_rtn(orbit.L(), rtn*vec) - vec).norm(), 1.0e-14);
    EXPECT_LT((orbit.keplerian_to_reference().col(2) - orbit.equinoctial_to_reference().col(2)).norm(), 1.0e-14);
  }
}

TEST(Orbit, CircularOrbitType) {
  Orbit orbit;
  orbit.set_mu(1.0);
  orbit.set_cartesian(Vector3(1.0, 0.0, 0.0), Vector3(0.0, 1.0, 0.0));
  EXPECT_EQ(orbit.type(), Type::CIRCULAR);
  EXPECT_NEAR(orbit.keplerian().e, 0.0, 1.0e-15);
  EXPECT_TRUE(orbit.keplerian().is_singular());
}

TEST(Body, KeplerianMotionFollowsKeplersEquation) {
  // The closed-form propagation uses the mean longitude: after a time dt the mean anomaly grows by
  // n*dt (the true anomaly does not grow linearly for e > 0)
  Body body("body", 1.0);
  body.set_orbit().set_mu(1.0);
  body.set_orbit().set_keplerian(2.0, 0.5, 0.3, 0.2, 0.1, 0.0);
  body.set_epoch_anomaly().set_nu(0.0, body.orbit().keplerian(), body.orbit().factor());

  Real const n{body.orbit().mean_motion()};
  Real const dt{0.25*body.orbit().period()};
  Anomaly const anom{body.anomaly(dt)};
  EXPECT_NEAR(AngleDifference(anom.M, n*dt), 0.0, 1.0e-12);

  // The state at that time has the same elements and the true anomaly of the anomaly
  Orbit check;
  check.set_mu(1.0);
  check.set_cartesian(body.cartesian_state(dt));
  EXPECT_NEAR(AngleDifference(check.nu(), anom.nu), 0.0, 1.0e-12);
  EXPECT_NEAR(check.keplerian().a, 2.0, 1.0e-12);

  // After a full period the body is back to the initial state
  EXPECT_LT((body.cartesian_state(body.orbit().period()) - body.cartesian_state(0.0)).norm(), 1.0e-12);
}

TEST(Body, EarthAroundTheSun) {
  Body const earth{Planets::Earth()};
  EXPECT_NEAR(earth.orbit().period(), 365.256, 1.0e-2); // sidereal year (days)
  for (Real const t : {0.0, 100.0, 200.0}) {
    Real const r{earth.cartesian_position(t).norm()};
    EXPECT_GT(r, 0.98); // between perihelion and aphelion (AU)
    EXPECT_LT(r, 1.02);
  }
  // Half a year later the Earth is on the opposite side of the Sun
  EXPECT_LT(earth.cartesian_position(0.0).normalized().dot(earth.cartesian_position(182.6).normalized()), -0.99);
}
