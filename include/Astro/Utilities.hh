/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *\
 * Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                      *
 *                                                                                               *
 * The Astro project is distributed under the BSD 2-Clause License.                              *
 *                                                                                               *
 * Davide Stocco                                                               Enrico Bertolazzi *
 * University of Trento                                                     University of Trento *
 * e-mail: davide.stocco@unitn.it                             e-mail: enrico.bertolazzi@unitn.it *
\* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#pragma once

#ifndef ASTRO_UTILITIES_HH
#define ASTRO_UTILITIES_HH

#include "Astro.hh"

namespace Astro {

  /*\
   |   ____
   |  |  _ \ _____      _____ _ __
   |  | |_) / _ \ \ /\ / / _ \ '__|
   |  |  __/ (_) \ V  V /  __/ |
   |  |_|   \___/ \_/\_/ \___|_|
   |
  \*/

  /**
  * Compute the square of a number.
  * \param[in] x Number to be squared.
  * \return Square of the number \f$ x^2 \f$.
  * \tparam T The scalar type (also an automatic differentiation type).
  */
  template <typename T>
  inline T Power2(T const & x) {return x*x;}

  /**
  * Compute the cube of a number.
  * \param[in] x Number to be cubed.
  * \return Cube of the number \f$ x^3 \f$.
  * \tparam T The scalar type (also an automatic differentiation type).
  */
  template <typename T>
  inline T Power3(T const & x) {return x*x*x;}

  /**
  * Compute the fourth power of a number.
  * \param[in] x Number to be raised to the fourth power.
  * \return Number raised to the fourth power \f$ x^4 \f$.
  * \tparam T The scalar type (also an automatic differentiation type).
  */
  template <typename T>
  inline T Power4(T const & x) {T const x2{x*x}; return x2*x2;}

  /*\
   |      _                _
   |     / \   _ __   __ _| | ___
   |    / _ \ | '_ \ / _` | |/ _ \
   |   / ___ \| | | | (_| | |  __/
   |  /_/   \_\_| |_|\__, |_|\___|
   |                 |___/
  \*/

  inline constexpr Real PI{3.141592653589793238462643383279502884197};         /**< The value of \f$ \pi \f$. */
  inline constexpr Real PIMUL2{6.283185307179586476925286766559005768394};     /**< The value of \f$ 2\pi \f$. */
  inline constexpr Real PIDIV2{1.570796326794896619231321691639751442098};     /**< The value of \f$ \pi/2 \f$. */
  inline constexpr Real DEG_TO_RAD{0.017453292519943295769236907684886127134}; /**< The value of \f$ \pi/180 \f$. */
  inline constexpr Real RAD_TO_DEG{57.29577951308232087679815481410517033240}; /**< The value of \f$ 180/\pi \f$. */

  /**
  * Convert an angle in degrees to radians, \f$ \text{rad} = \pi/180 \, \text{deg} \f$.
  * \param[in] x Angle in degrees.
  * \return Angle in radians.
  */
  inline constexpr Real Deg_To_Rad(Real const x) {return DEG_TO_RAD*x;}

  /**
  * Convert an angle in radians to degrees, \f$ \text{deg} = 180/\pi \, \text{rad} \f$.
  * \param[in] x Angle in radians.
  * \return Angle in degrees.
  */
  inline constexpr Real Rad_To_Deg(Real const x) {return RAD_TO_DEG*x;}

  /**
  * Add or remove multiples of \f$ 2\pi \f$ to an angle in order to bring it in the range
  * \f$ [0, 2\pi) \f$.
  * \param[in] x Angle to be normalized.
  * \return Normalized angle.
  */
  inline Real AngleInRange(Real x)
  {
    x = std::fmod(x, PIMUL2);
    if (x < 0.0) {x += PIMUL2;}
    return x < PIMUL2 ? x : 0.0; // fmod rounding may return exactly 2*pi after the shift
  }

  /**
  * Add or remove multiples of \f$ 2\pi \f$ to an angle in order to bring it in the range
  * \f$ [-\pi, \pi) \f$.
  * \param[in] x Angle to be normalized.
  * \return Normalized angle.
  */
  inline Real AngleInRangeSym(Real const x)
  {
    Real const y{AngleInRange(x + PI) - PI};
    return y;
  }

  /**
  * Compute the (signed) smallest difference between two angles, *i.e.*, the angle
  * \f$ \delta \in [-\pi, \pi) \f$ such that \f$ a = b + \delta \f$ modulo \f$ 2\pi \f$.
  * \param[in] a First angle.
  * \param[in] b Second angle.
  * \return The angle difference \f$ a - b \f$ in \f$ [-\pi, \pi) \f$.
  */
  inline Real AngleDifference(Real const a, Real const b) {return AngleInRangeSym(a - b);}

  /*\
   |   _   _       _ _
   |  | | | |_ __ (_) |_ ___
   |  | | | | '_ \| | __/ __|
   |  | |_| | | | | | |_\__ \
   |   \___/|_| |_|_|\__|___/
   |
  \*/

  // Length units
  inline constexpr Real AU_TO_KM{1.49597870707e+08};  /**< One astronomical unit in kilometers, \f$ 1 \, \text{AU} = 1.49597870707 \times 10^8 \, \text{km} \f$. */
  inline constexpr Real KM_TO_AU{1.0/AU_TO_KM};       /**< One kilometer in astronomical units. */
  inline constexpr Real KM_TO_M{1000.0};              /**< One kilometer in meters. */
  inline constexpr Real M_TO_KM{1.0/KM_TO_M};         /**< One meter in kilometers. */
  inline constexpr Real AU_TO_M{AU_TO_KM*KM_TO_M};    /**< One astronomical unit in meters. */
  inline constexpr Real M_TO_AU{1.0/AU_TO_M};         /**< One meter in astronomical units. */

  // Time units
  inline constexpr Real DAY_TO_SEC{86400.0};        /**< One day in seconds, \f$ 1 \, \text{day} = 86400 \, \text{s} \f$. */
  inline constexpr Real SEC_TO_DAY{1.0/DAY_TO_SEC}; /**< One second in days. */

  // Accelerations
  inline constexpr Real M_S2_TO_AU_DAY2{M_TO_AU*DAY_TO_SEC*DAY_TO_SEC}; /**< One \f$ \text{m}/\text{s}^2 \f$ in \f$ \text{AU}/\text{day}^2 \f$. */
  inline constexpr Real GRAVITY_M_S2{9.80665};                          /**< Standard gravity in \f$ \text{m}/\text{s}^2 \f$. */
  inline constexpr Real GRAVITY_AU_DAY2{GRAVITY_M_S2*M_S2_TO_AU_DAY2};  /**< Standard gravity in \f$ \text{AU}/\text{day}^2 \f$. */

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  /** \param[in] x Length (km). \return Length (m). */
  inline constexpr Real KM_To_M(Real const x) {return x*KM_TO_M;}
  /** \param[in] x Length (m). \return Length (km). */
  inline constexpr Real M_To_KM(Real const x) {return x*M_TO_KM;}
  /** \param[in] x Length (km). \return Length (AU). */
  inline constexpr Real KM_To_AU(Real const x) {return x*KM_TO_AU;}
  /** \param[in] x Length (AU). \return Length (km). */
  inline constexpr Real AU_To_KM(Real const x) {return x*AU_TO_KM;}
  /** \param[in] x Length (m). \return Length (AU). */
  inline constexpr Real M_To_AU(Real const x) {return x*M_TO_AU;}
  /** \param[in] x Length (AU). \return Length (m). */
  inline constexpr Real AU_To_M(Real const x) {return x*AU_TO_M;}

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  /** \param[in] x Velocity (km/s). \return Velocity (m/s). */
  inline constexpr Real KM_S_To_M_S(Real const x) {return x*KM_TO_M;}
  /** \param[in] x Velocity (m/s). \return Velocity (km/s). */
  inline constexpr Real M_S_To_KM_S(Real const x) {return x*M_TO_KM;}
  /** \param[in] x Velocity (km/s). \return Velocity (AU/s). */
  inline constexpr Real KM_S_To_AU_S(Real const x) {return x*KM_TO_AU;}
  /** \param[in] x Velocity (AU/s). \return Velocity (km/s). */
  inline constexpr Real AU_S_To_KM_S(Real const x) {return x*AU_TO_KM;}
  /** \param[in] x Velocity (m/s). \return Velocity (AU/s). */
  inline constexpr Real M_S_To_AU_S(Real const x) {return x*M_TO_AU;}
  /** \param[in] x Velocity (AU/s). \return Velocity (m/s). */
  inline constexpr Real AU_S_To_M_S(Real const x) {return x*AU_TO_M;}
  /** \param[in] x Velocity (m/s). \return Velocity (AU/day). */
  inline constexpr Real M_S_To_AU_DAY(Real const x) {return x*(M_TO_AU*DAY_TO_SEC);}
  /** \param[in] x Velocity (AU/day). \return Velocity (m/s). */
  inline constexpr Real AU_DAY_To_M_S(Real const x) {return x*(AU_TO_M/DAY_TO_SEC);}
  /** \param[in] x Velocity (km/s). \return Velocity (AU/day). */
  inline constexpr Real KM_S_To_AU_DAY(Real const x) {return x*(KM_TO_AU*DAY_TO_SEC);}
  /** \param[in] x Velocity (AU/day). \return Velocity (km/s). */
  inline constexpr Real AU_DAY_To_KM_S(Real const x) {return x*(AU_TO_KM/DAY_TO_SEC);}
  /** \param[in] x Velocity (m/s). \return Velocity (km/day). */
  inline constexpr Real M_S_To_KM_DAY(Real const x) {return x*(M_TO_KM*DAY_TO_SEC);}
  /** \param[in] x Velocity (km/day). \return Velocity (m/s). */
  inline constexpr Real KM_DAY_To_M_S(Real const x) {return x*(KM_TO_M/DAY_TO_SEC);}

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  /** \param[in] x Acceleration (AU/day²). \return Acceleration (km/s²). */
  inline constexpr Real AU_DAY2_To_KM_S2(Real const x) {return x*(AU_TO_KM/(DAY_TO_SEC*DAY_TO_SEC));}
  /** \param[in] x Jerk (AU/day³). \return Jerk (km/s³). */
  inline constexpr Real AU_DAY3_To_KM_S3(Real const x) {return x*(AU_TO_KM/(DAY_TO_SEC*DAY_TO_SEC*DAY_TO_SEC));}

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  /** \param[in] x Gravitational parameter (km³/s²). \return Gravitational parameter (km³/day²). */
  inline constexpr Real KM3_S2_To_KM3_DAY2(Real const x) {return x*(DAY_TO_SEC*DAY_TO_SEC);}
  /** \param[in] x Gravitational parameter (km³/s²). \return Gravitational parameter (AU³/day²). */
  inline constexpr Real KM3_S2_To_AU3_DAY2(Real const x) {return x*(KM_TO_AU*KM_TO_AU*KM_TO_AU*DAY_TO_SEC*DAY_TO_SEC);}

  /*\
   |   _____ _
   |  |_   _(_)_ __ ___   ___
   |    | | | | '_ ` _ \ / _ \
   |    | | | | | | | | |  __/
   |    |_| |_|_| |_| |_|\___|
   |
  \*/

  /**
  * Compute the Julian Date (JD) at 0h of a Gregorian calendar date (Meeus, *Astronomical
  * Algorithms*, Chapter 7).
  * \param[in] year Year.
  * \param[in] month Month.
  * \param[in] day Day.
  * \return Julian Date.
  */
  inline Real JulianDate(Integer year, Integer month, Integer const day)
  {
    if (month <= 2) {
      year  -= 1;
      month += 12;
    }
    Integer const A{year/100};
    Integer const B{2 - A + A/4};
    return std::floor(365.25*(year + 4716)) + std::floor(30.6001*(month + 1)) + day + B - 1524.5;
  }

  /**
  * Compute the Modified Julian Date (MJD) at 0h of a Gregorian calendar date.
  * \param[in] year Year.
  * \param[in] month Month.
  * \param[in] day Day.
  * \return Modified Julian Date.
  */
  inline Real ModifiedJulianDate(Integer const year, Integer const month, Integer const day)
  {
    return JulianDate(year, month, day) - 2400000.5;
  }

  /**
  * Convert a Julian Date (JD) to the calendar date (the fraction of the day is discarded).
  * \param[in] JD Julian Date.
  * \param[out] year Year.
  * \param[out] month Month.
  * \param[out] day Day.
  */
  inline void JD_To_Date(Real const JD, Integer & year, Integer & month, Integer & day)
  {
    Integer const Z{static_cast<Integer>(std::floor(JD + 0.5))};
    Real const F{(JD + 0.5) - Z};
    Integer A{Z};
    if (Z >= 2299161) {
      Integer const alpha{static_cast<Integer>((Z - 1867216.25)/36524.25)};
      A = Z + 1 + alpha - alpha/4;
    }
    Integer const B{A + 1524};
    Integer const C{static_cast<Integer>((B - 122.1)/365.25)};
    Integer const D{static_cast<Integer>(365.25*C)};
    Integer const E{static_cast<Integer>((B - D)/30.6001)};
    day   = static_cast<Integer>(B - D - std::floor(30.6001*E) + F);
    month = E < 14 ? E - 1 : E - 13;
    year  = month > 2 ? C - 4716 : C - 4715;
  }

  /**
  * Convert a Modified Julian Date (MJD) to the calendar date (the fraction of the day is discarded).
  * \param[in] MJD Modified Julian Date.
  * \param[out] year Year.
  * \param[out] month Month.
  * \param[out] day Day.
  */
  inline void MJD_To_Date(Real const MJD, Integer & year, Integer & month, Integer & day)
  {
    JD_To_Date(MJD + 2400000.5, year, month, day);
  }

} // namespace Astro

#endif // ASTRO_UTILITIES_HH
