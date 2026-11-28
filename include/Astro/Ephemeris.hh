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

#ifndef ASTRO_EPHEMERIS_HH
#define ASTRO_EPHEMERIS_HH

#include "Astro.hh"

namespace Astro
{

  /**
  * \brief Low-precision analytic ephemerides.
  */
  namespace Ephemeris
  {

    /**
    * \brief Direction of the Sun from the Earth, from the low-precision formula of the Astronomical
    * Almanac (accurate to about 0.01 degrees between 1950 and 2050).
    *
    * With \f$ d \f$ the days from J2000.0 (TT), the mean longitude \f$ L = 280.460^\circ +
    * 0.9856474^\circ d \f$, the mean anomaly \f$ g = 357.528^\circ + 0.9856003^\circ d \f$, the
    * ecliptic longitude \f$ \lambda = L + 1.915^\circ\sin g + 0.020^\circ\sin 2g \f$ and the
    * obliquity \f$ \varepsilon = 23.439^\circ - 0.0000004^\circ d \f$, the unit vector in the
    * equatorial (GCRF) frame is \f$ \hat{\mathbf{s}} = [\cos\lambda,\ \cos\varepsilon\sin\lambda,\
    * \sin\varepsilon\sin\lambda]^\top \f$. The time of the problem is converted to days by an epoch
    * and a time unit.
    */
    class SunAnalytic
    {
      Real m_epoch_days;  /**< Days from J2000.0 (TT) at the time zero of the problem. */
      Real m_time_unit;   /**< Seconds per time unit of the problem. */

      static constexpr Real DEG{PI/180.0};

    public:
      /**
      * Class constructor.
      * \param[in] t_epoch_days The days from J2000.0 (TT) at the time zero of the problem.
      * \param[in] t_time_unit The seconds per time unit of the problem.
      */
      SunAnalytic(Real const t_epoch_days, Real const t_time_unit) : m_epoch_days(t_epoch_days), m_time_unit(t_time_unit) {}

      /** \return The days from J2000.0 at the time zero. */
      Real epoch_days() const {return this->m_epoch_days;}

      /**
      * \param[in] t The time of the problem.
      * \return The unit vector \f$ \hat{\mathbf{s}}(t) \f$ towards the Sun (GCRF).
      * \tparam T The scalar type.
      */
      template <typename T>
      Vector3T<T> direction(T const & t) const
      {
        using std::sin; using std::cos;
        T const d{this->m_epoch_days + t*(this->m_time_unit/86400.0)};
        T const g{(357.528 + 0.9856003*d)*DEG};
        T const lambda{(280.460 + 0.9856474*d)*DEG + 1.915*DEG*sin(g) + 0.020*DEG*sin(2.0*g)};
        T const eps{(23.439 - 0.0000004*d)*DEG};
        Vector3T<T> s;
        s << cos(lambda), cos(eps)*sin(lambda), sin(eps)*sin(lambda);
        return s;
      }

      /**
      * \param[in] t The time of the problem.
      * \return The time derivative \f$ \dot{\hat{\mathbf{s}}}(t) \f$ (per time unit of the problem).
      * \tparam T The scalar type.
      */
      template <typename T>
      Vector3T<T> rate(T const & t) const
      {
        using std::sin; using std::cos;
        Real const day{this->m_time_unit/86400.0};
        T const d{this->m_epoch_days + t*day};
        T const g{(357.528 + 0.9856003*d)*DEG};
        T const lambda{(280.460 + 0.9856474*d)*DEG + 1.915*DEG*sin(g) + 0.020*DEG*sin(2.0*g)};
        T const eps{(23.439 - 0.0000004*d)*DEG};
        T const lambda_dot{(0.9856474 + (1.915*cos(g) + 0.040*cos(2.0*g))*0.9856003*DEG)*DEG*day};
        T const eps_dot{-0.0000004*DEG*day};
        Vector3T<T> s_dot;
        s_dot << -sin(lambda)*lambda_dot,
                 cos(eps)*cos(lambda)*lambda_dot - sin(eps)*sin(lambda)*eps_dot,
                 sin(eps)*cos(lambda)*lambda_dot + cos(eps)*sin(lambda)*eps_dot;
        return s_dot;
      }
    };

  } // namespace Ephemeris

} // namespace Astro

#endif // ASTRO_EPHEMERIS_HH
