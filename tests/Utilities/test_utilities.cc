/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *\
 * Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                      *
 *                                                                                               *
 * The Astro project is distributed under the BSD 2-Clause License.                              *
 *                                                                                               *
 * Davide Stocco                                                               Enrico Bertolazzi *
 * University of Trento                                                     University of Trento *
 * e-mail: davide.stocco@unitn.it                             e-mail: enrico.bertolazzi@unitn.it *
\* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

// Units, angles, and calendar utilities, checked against independent reference values.

#include <gtest/gtest.h>

#include "Astro/Utilities.hh"

using namespace Astro;

TEST(Utilities, Powers) {
  EXPECT_DOUBLE_EQ(Power2(3.0), 9.0);
  EXPECT_DOUBLE_EQ(Power3(-2.0), -8.0);
  EXPECT_DOUBLE_EQ(Power4(1.5), 5.0625);
}

TEST(Utilities, AnglesInRange) {
  EXPECT_NEAR(AngleInRange(-PIDIV2), 3.0*PIDIV2, 1.0e-15);
  EXPECT_NEAR(AngleInRange(5.0*PI), PI, 1.0e-14);
  EXPECT_DOUBLE_EQ(AngleInRange(0.0), 0.0);
  EXPECT_LT(AngleInRange(PIMUL2 - 1.0e-17), PIMUL2); // never returns 2*pi
  EXPECT_NEAR(AngleInRangeSym(3.0*PIDIV2), -PIDIV2, 1.0e-15);
  EXPECT_NEAR(AngleDifference(0.1, PIMUL2 - 0.1), 0.2, 1.0e-15);
  EXPECT_NEAR(Rad_To_Deg(Deg_To_Rad(123.456)), 123.456, 1.0e-12);
}

TEST(Utilities, LengthUnits) {
  EXPECT_NEAR(M_TO_AU*AU_TO_M, 1.0, 1.0e-15);
  EXPECT_NEAR(M_To_AU(1.49597870707e+11), 1.0, 1.0e-15);
  EXPECT_NEAR(AU_To_KM(1.0), 1.49597870707e+08, 1.0e-6);
  EXPECT_NEAR(KM_To_M(M_To_KM(42.0)), 42.0, 1.0e-12);
}

TEST(Utilities, VelocityUnits) {
  // Earth mean orbital speed: 29.78 km/s = 0.0172 AU/day (the Gaussian constant k = 0.01720209895)
  Real const v_km_s{29.7847};
  EXPECT_NEAR(KM_S_To_AU_DAY(v_km_s), 0.01720209895, 1.0e-6);
  EXPECT_NEAR(AU_DAY_To_KM_S(KM_S_To_AU_DAY(v_km_s)), v_km_s, 1.0e-12);
  EXPECT_NEAR(AU_DAY_To_M_S(1.0), AU_TO_M/86400.0, 1.0e-6);
  EXPECT_NEAR(M_S_To_AU_DAY(AU_DAY_To_M_S(0.3)), 0.3, 1.0e-15);
  EXPECT_NEAR(M_S_To_KM_DAY(1.0), 86.4, 1.0e-12);
  EXPECT_NEAR(KM_DAY_To_M_S(86.4), 1.0, 1.0e-15);
  EXPECT_NEAR(KM_S_To_AU_S(AU_TO_KM), 1.0, 1.0e-15);
  EXPECT_NEAR(M_S_To_AU_S(AU_S_To_M_S(2.0)), 2.0, 1.0e-15);
}

TEST(Utilities, GravitationalParameterUnits) {
  // Sun: GM = 1.32712440018e11 km^3/s^2 = k^2 AU^3/day^2, with the Gaussian constant k
  Real const k{0.01720209895};
  EXPECT_NEAR(KM3_S2_To_AU3_DAY2(1.32712440018e11), k*k, 1.0e-12);
  EXPECT_NEAR(KM3_S2_To_KM3_DAY2(1.0), 86400.0*86400.0, 1.0e-6);
  EXPECT_NEAR(GRAVITY_AU_DAY2, 9.80665e-3*86400.0*86400.0/1.49597870707e+08, 1.0e-15);
}

TEST(Utilities, JulianDates) {
  // Meeus, Astronomical Algorithms, Example 7.a and the J2000.0 epoch
  EXPECT_DOUBLE_EQ(JulianDate(1957, 10, 4), 2436115.5);
  EXPECT_DOUBLE_EQ(JulianDate(2000, 1, 1), 2451544.5);
  EXPECT_DOUBLE_EQ(ModifiedJulianDate(2000, 1, 1), 51544.0);

  Integer year, month, day;
  JD_To_Date(2436116.31, year, month, day);
  EXPECT_EQ(year, 1957); EXPECT_EQ(month, 10); EXPECT_EQ(day, 4);
  MJD_To_Date(51544.0, year, month, day);
  EXPECT_EQ(year, 2000); EXPECT_EQ(month, 1); EXPECT_EQ(day, 1);
}
