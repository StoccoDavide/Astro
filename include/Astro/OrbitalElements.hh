/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *\
 * Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                  *
 *                                                                           *
 * The Astro project is distributed under the BSD 2-Clause License.         *
 *                                                                           *
 * Davide Stocco                                           Enrico Bertolazzi *
 * University of Trento                                 University of Trento *
 * e-mail: davide.stocco@unitn.it         e-mail: enrico.bertolazzi@unitn.it *
\* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#pragma once

#ifndef ASTRO_ORBITALELEMENTS_HH
#define ASTRO_ORBITALELEMENTS_HH

#include "Astro.hh"
#include "Astro/Utilities.hh"
#include "Astro/Conversions.hh"

namespace Astro
{
  /** Orbit posigrade/retrograte factor. */
  using Factor = enum class Factor : Integer {
    POSIGRADE = 1, UNDEFINED = 0, RETROGRADE = -1
  };

  /** Orbit type. */
  using Type = enum class Type : Integer {
    UNDEFINED = 0, HYPERBOLIC = 1, ELLIPTIC = 2, CIRCULAR = 3, PARABOLIC = 4
  };

  /**
  * \brief The namespace for the orbital elements definition and conversion.
  *
  * See the page \ref coordinates for the definitions of the coordinates.
  */
  namespace OrbitalElements
  {

    /*\
     |     ____           _            _
     |    / ___|__ _ _ __| |_ ___  ___(_) __ _ _ __
     |   | |   / _` | '__| __/ _ \/ __| |/ _` | '_ \
     |   | |__| (_| | |  | ||  __/\__ \ | (_| | | | |
     |    \____\__,_|_|   \__\___||___/_|\__,_|_| |_|
     |
    \*/

    /**
    * \brief Structure container for the cartesian orbital elements.
    *
    * Structure container for the cartesian orbital elements, which are:
    *   - the position vector \f$ \mathbf{r} \f$ (UA),
    *   - the velocity vector \f$ \mathbf{v} \f$ (UA/day).
    *
    * \note For more information on orbital elements, refer to *"Survey of Orbital Elements"*, by
    * G. R. Hintz, Journal of Guidance, Control, and Dynamics, Vol. 31, No. 3, May-June 2008.
    */
    struct Cartesian
    {
      Vector3 r{NAN_VEC3}; /**< Position vector \f$ \mathbf{r} \f$ (UA). */
      Vector3 v{NAN_VEC3}; /**< Velocity vector \f$ \mathbf{v} \f$ (UA/day). */

      /**
      * Structure constructor for Cartesian orbital elements.
      */
      Cartesian() {}

      /**
      * Structure constructor for Cartesian orbital elements.
      * \param[in] t_r Position vector \f$ \mathbf{r} \f$.
      * \param[in] t_v Velocity vector \f$ \mathbf{v} \f$.
      */
      Cartesian(Vector3 const &t_r, Vector3 const &t_v) : r(t_r), v(t_v) {}

      /**
      * Structure constructor for Cartesian orbital elements.
      * \param[in] t_cart The vector of cartesian orbital elements \f$ [r_x, r_y, r_z, v_x, v_y, v_z]^\top \f$.
      * \note The vector \f$ t_{\text{cartesian}} \f$ must have 6 elements.
      */
      Cartesian(Vector6 const &t_cart) : r(t_cart.head<3>()), v(t_cart.tail<3>()) {}

      /**
      * Structure constructor for Cartesian orbital elements.
      * \param[in] r_x Position vector \f$ x \f$-axis component.
      * \param[in] r_y Position vector \f$ y \f$-axis component.
      * \param[in] r_z Position vector \f$ z \f$-axis component.
      * \param[in] v_x Velocity vector \f$ x \f$-axis component.
      * \param[in] v_y Velocity vector \f$ y \f$-axis component.
      * \param[in] v_z Velocity vector \f$ z \f$-axis component.
      */
      Cartesian(Real r_x, Real r_y, Real r_z, Real v_x, Real v_y, Real v_z) :
        r(r_x, r_y, r_z), v(v_x, v_y, v_z) {}

      /**
      * Enable the default Cartesian orbital elements copy constructor.
      */
      Cartesian(Cartesian const &) = default;

      /**
      * Enable the default Cartesian orbital elements move constructor.
      */
      Cartesian(Cartesian &&) = default;

      /**
      * Enable the default Cartesian orbital elements assignment operator.
      */
      Cartesian & operator=(const Cartesian &) = default;

      /**
      * Enable the default Cartesian orbital elements move assignment operator.
      */
      Cartesian & operator=(Cartesian &&) = default;

      /**
      * Get the cartesian orbital elements as a vector.
      * \return The vector of cartesian orbital elements \f$ [r_x, r_y, r_z, v_x, v_y, v_z]^\top \f$.
      */
      Vector6 vector() const {
        Vector6 vec;
        vec << this->r, this->v;
        return vec;
      }

      /**
      * Print the cartesian orbital elements on a string.
      * \return The cartesian orbital elements string.
      */
      std::string info() const {
        std::ostringstream os;
        os <<
          "r = " << this->r.transpose() << " (UA)" << std::endl <<
          "v = " << this->v.transpose() << " (UA/day)" << std::endl;
          return os.str();
      }

      /**
      * Print the cartesian orbital elements on a stream.
      * \param[in,out] os Output stream.
      */
      void info(std::ostream & os) {os << this->info();}

      /**
      * Reset the cartesian orbital elements to NaN.
      */
      void reset() {
        this->r = NAN_VEC3;
        this->v = NAN_VEC3;
      }

      /**
      * Check if the cartesian orbital elements are valid, *i.e.*, finite.
      */
      bool sanity_check() const {
        #define CMD "Astro::OrbitalElements::Cartesian::sanity_check(...): "

        if (!(this->r.allFinite())) {
          ASTRO_WARNING(CMD "invalid position vector detected." << r.transpose());
          return false;
        }
        if (!(this->v.allFinite())) {
          ASTRO_WARNING(CMD "invalid velocity vector detected.");
          return false;
        }
        return true;

        #undef CMD
      }

      /**
      * Compute the orbital momentum vector \f$ \mathbf{h} = \mathbf{r} \times \mathbf{v} \f$ (UA^2/day).
      * \return The orbital momentum vector \f$ \mathbf{h} \f$.
      */
      Vector3 h() const {return this->r.cross(this->v);}

      /**
      * Compute the eccentricity \f$ e = \left\| \mathbf{e} \right\| \f$ (-), with
      * \f[ \mathbf{e} = \displaystyle\frac{\mathbf{v} \times \mathbf{h}}{\mu} - \displaystyle
      * \frac{\mathbf{r}}{r} \text{.} \f]
      * \param[in] mu The gravitational parameter \f$ \mu \f$.
      * \return The eccentricity \f$ e \f$.
      */
      Real e(Real const mu) const
      {
        return ((this->v.cross(this->h()) / mu) - (this->r / this->r.norm())).norm();
      }

      /**
      * Compute the spherical coordinates of the position vector \f$ \mathbf{r} \f$. The spherical
      * coordinates are given as \f$ (r, \theta, \phi) \f$, where:
      *   - \f$ r \f$ is the distance from the origin to the point (UA),
      *   - \f$ \theta \f$ is the polar angle (colatitude) in radians,
      *   - \f$ \phi \f$ is the azimuthal angle in radians.
      * \return The spherical coordinates of the position vector \f$ \mathbf{r} \f$.
      */
      Vector3 spherical_coordinates() const
      {
        Real r = this->r.norm();
        Real theta = std::acos(this->r.z() / r); // polar angle (colatitude)
        Real phi = std::atan2(this->r.y(), this->r.x()); // azimuthal angle
        return Vector3(r, theta, phi);
      }


    }; // struct Cartesian

    /*\
     |    _  __          _           _
     |   | |/ /___ _ __ | | ___ _ __(_) __ _ _ __
     |   | ' // _ \ '_ \| |/ _ \ '__| |/ _` | '_ \
     |   | . \  __/ |_) | |  __/ |  | | (_| | | | |
     |   |_|\_\___| .__/|_|\___|_|  |_|\__,_|_| |_|
     |            |_|
    \*/

    /**
    * \brief Structure container for the (modified) Keplerian orbital elements.
    *
    * Structure container for the (modified) Keplerian orbital elements, which are:
    *   - the semi-major axis \f$ a \f$ (UA),
    *   - the eccentricity \f$ e \in [0, 1] \f$ (-),
    *   - the inclination \f$ i \f$ (rad),
    *   - the right ascension of the ascending node \f$ \Omega \f$ (rad),
    *   - the argument of periapsis \f$ \omega \f$ (rad).
    * Singular at \f$ e = 0 \f$, or \f$ 1 \f$, \f$ i = 0 \f$, or \f$ \pi \f$.
    *
    * \note For more information on orbital elements, refer to *"Survey of Orbital Elements"*, by
    * G. R. Hintz, Journal of Guidance, Control, and Dynamics, Vol. 31, No. 3, May-June 2008.
    */
    struct Keplerian
    {
      Real a{QUIET_NAN};     /**< Semi-major axis \f$ a \f$ (UA). */
      Real e{QUIET_NAN};     /**< Eccentricity \f$ e \in [0, 1] \f$ (-). */
      Real i{QUIET_NAN};     /**< Inclination \f$ i \f$ (rad). */
      Real Omega{QUIET_NAN}; /**< Right ascension of the ascending node \f$ \Omega \f$ (rad). */
      Real omega{QUIET_NAN}; /**< Argument of periapsis \f$ \omega \f$ (rad). */

      /**
      * Structure constructor for the (modified) Keplerian orbital elements.
      */
      Keplerian() {}

      /**
      * Structure constructor for the (modified) Keplerian orbital elements.
      * \param[in] t_a The semi-major axis \f$ a \f$.
      * \param[in] t_e The eccentricity \f$ e \f$.
      * \param[in] t_i The inclination \f$ i \f$.
      * \param[in] t_Omega The longitude of the ascending node \f$ \Omega \f$.
      * \param[in] t_omega The argument of periapsis \f$ \omega \f$.
      */
      Keplerian(Real const t_a, Real const t_e, Real const t_i, Real const t_Omega, Real const t_omega)
        : a(t_a), e(t_e), i(t_i), Omega(t_Omega), omega(t_omega)
      {}

      /**
      * Structure constructor for the (modified) Keplerian orbital elements.
      * \param[in] t_kepl The vector of Keplerian orbital elements \f$ [a, e, i, \Omega, \omega]^\top \f$.
      * \note The vector \f$ t_{\text{keplerian}} \f$ must have 5 elements.
      */
      Keplerian(Vector5 const & t_kepl)
        : a(t_kepl(0)), e(t_kepl(1)), i(t_kepl(2)), Omega(t_kepl(3)), omega(t_kepl(4))
      {}

      /**
      * Enable the default Keplerian orbital elements copy constructor.
      */
      Keplerian(Keplerian const &) = default;

      /**
      * Enable the default Keplerian orbital elements move constructor.
      */
      Keplerian(Keplerian &&) = default;

      /**
      * Enable the default Keplerian orbital elements assignment operator.
      */
      Keplerian & operator=(const Keplerian &) = default;

      /**
      * Enable the default Keplerian orbital elements move assignment operator.
      */
      Keplerian & operator=(Keplerian &&) = default;

      /**
      * Convert the Keplerian orbital elements to a vector.
      * \return The vector of Keplerian orbital elements \f$ [a, e, i, \Omega, \omega]^\top \f$.
      */
      Vector5 vector () const
      {
        Vector5 vec;
        vec << this->a, this->e, this->i, this->Omega, this->omega;
        return vec;
      }

      /**
      * Print the Keplerian orbital elements on a string.
      * \return The Keplerian orbital elements string.
      */
      std::string info() const {
        std::ostringstream os;
        os <<
          "a : semi-major axis   = " << this->a << " (UA)" << std::endl <<
          "e : eccentricity      = " << this->e << " (-)" << std::endl <<
          "i : inclination       = " << this->i << " (rad) = " << Rad_To_Deg(this->i) << " (deg)" << std::endl <<
          "Ω : right ascension … = " << this->Omega << " (rad) = " << Rad_To_Deg(this->Omega) << " (deg)" << std::endl <<
          "ω : arg. of periapsis = " << this->omega << " (rad) = " << Rad_To_Deg(this->omega) << " (deg)" << std::endl;
          return os.str();
      }

      /**
      * Print the keplerian orbital elements on a stream.
      * \param[in,out] os Output stream.
      */
      void info(std::ostream & os) {os << this->info();}

      /**
      * Reset the Keplerian orbital elements to NaN.
      */
      void reset() {
        this->a = QUIET_NAN;
        this->e = QUIET_NAN;
        this->i = QUIET_NAN;
        this->Omega = QUIET_NAN;
        this->omega = QUIET_NAN;
      }

      /**
      * Check if the keplerian orbital elements are valid, *i.e.*, finite, with \f$ a > 0 \f$ and
      * \f$ 0 \leq e < 1 \f$ (elliptic orbits). Singular orbits (circular, equatorial) are valid.
      * \return True if the keplerian orbital elements are valid, false otherwise.
      */
      bool sanity_check() const
      {
        #define CMD "Astro::OrbitalElements::Keplerian::sanity_check(...): "

        if (!std::isfinite(this->a) || this->a <= 0.0) {
          ASTRO_WARNING(CMD "invalid semi-major axis, a = " << this->a << ".");
          return false;
        }
        if (!std::isfinite(this->e) || this->e < 0.0 || this->e >= 1.0) {
          ASTRO_WARNING(CMD "invalid eccentricity, e = " << this->e << ".");
          return false;
        }
        if (!std::isfinite(this->i)) {
          ASTRO_WARNING(CMD "invalid inclination, i = " << this->i << ".");
          return false;
        }
        if (!std::isfinite(this->Omega)) {
          ASTRO_WARNING(CMD "invalid right ascension of the ascending node, Ω = " << this->Omega << ".");
          return false;
        }
        if (!std::isfinite(this->omega)) {
          ASTRO_WARNING(CMD "invalid argument of periapsis, ω = " << this->omega << ".");
          return false;
        }
        return true;

        #undef CMD
      }

      /**
      * Check if the keplerian orbit is singular, *i.e.*, equatorial (\f$ |\sin i| < \varepsilon_i \f$),
      * circular (\f$ e < \varepsilon_e \f$), or parabolic (\f$ |e - 1| < \varepsilon_e \f$).
      * \param[in] tol_i Tolerance \f$ \varepsilon_i \f$ for the singularity check on the inclination.
      * \param[in] tol_e Tolerance \f$ \varepsilon_e \f$ for the singularity check on the eccentricity.
      * \return True if the keplerian orbit is singular, false otherwise.
      */
      bool is_singular(Real tol_i = EPSILON_LOW, Real tol_e = EPSILON_LOW) const
      {
        return std::abs(std::sin(this->i)) < tol_i || std::abs(this->e) < tol_e || std::abs(this->e - 1.0) < tol_e;
      }

      /**
      * Check if the keplerian orbit is nonsingular (see is_singular()).
      * \param[in] tol_i Tolerance \f$ \varepsilon_i \f$ for the singularity check on the inclination.
      * \param[in] tol_e Tolerance \f$ \varepsilon_e \f$ for the singularity check on the eccentricity.
      * \return True if the keplerian orbit is nonsingular, false otherwise.
      */
      bool is_nonsingular(Real tol_i = EPSILON_LOW, Real tol_e = EPSILON_LOW) const
      {
        return !this->is_singular(tol_i, tol_e);
      }

      /**
      * Compute the longitude of periapsis \f$ \varpi = \omega + \Omega \f$ (posigrade orbits).
      * \return The longitude of periapsis \f$ \varpi \f$.
      */
      Real varpi() const {return this->omega + this->Omega;}

      /**
      * Compute the semi-latus rectum \f$ p = a(1 - e^2) \f$ (UA).
      * \return The semi-latus rectum \f$ p \f$.
      */
      Real p() const {return this->a * (1.0 - this->e * this->e);}

    }; // struct Keplerian

    /*\
     |   _____            _                  _   _       _
     |  | ____|__ _ _   _(_)_ __   ___   ___| |_(_) __ _| |
     |  |  _| / _` | | | | | '_ \ / _ \ / __| __| |/ _` | |
     |  | |__| (_| | |_| | | | | | (_) | (__| |_| | (_| | |
     |  |_____\__, |\__,_|_|_| |_|\___/ \___|\__|_|\__,_|_|
     |           |_|
    \*/

    /**
    * \brief Struct container for the (modified) equinoctial orbital elements.
    *
    * The (modified) equinoctial orbital elements are defined as follows:
    *   - the semi-latus rectum \f$ p \f$ (UA).
    *   - the \f$ x \f$-axis component of the eccentricity vector in the orbital frame \f$ f \f$ (-).
    *   - the \f$ y \f$-axis component of the eccentricity vector in the orbital frame \f$ g \f$ (-).
    *   - the \f$ x \f$-axis component of the node vector in the orbital frame \f$ h \f$ (-).
    *   - the \f$ y \f$-axis component of the node vector in the orbital frame \f$ k \f$ (-).
    *   - the posigrade (+1)/retrograde (-1) factor \f$ I = +1 \f$ (posigrade) or \f$ I = -1 \f$ (retrograde) (-).
    * Singular at \f$ i = \pi \f$.
    *
    * \note For more information on orbital elements, refer to *"Survey of Orbital Elements"*, by
    * G. R. Hintz, Journal of Guidance, Control, and Dynamics, Vol. 31, No. 3, May-June 2008.
    */
    struct Equinoctial
    {
      Real p{QUIET_NAN}; /**< Semi-latus rectum \f$ p \f$ (UA). */
      Real f{QUIET_NAN}; /**< \f$ X \f$-axis component of the eccentricity vector in the orbital frame (-). */
      Real g{QUIET_NAN}; /**< \f$ Y \f$-axis component of the eccentricity vector in the orbital frame (-). */
      Real h{QUIET_NAN}; /**< \f$ X \f$-axis component of the node vector in the orbital frame (-). */
      Real k{QUIET_NAN}; /**< \f$ Y \f$-axis component of the node vector in the orbital frame (-). */

    public:
      /**
      * Struct constructor for the (modified) equinoctial orbit parameters.
      */
      Equinoctial() {}

      /**
      * Struct constructor for the (modified) equinoctial orbit parameters.
      * \param[in] t_p The semi-latus rectum \f$ p \f$.
      * \param[in] t_f The \f$ x \f$-axis component of the eccentricity vector in the orbital frame.
      * \param[in] t_g The \f$ y \f$-axis component of the eccentricity vector in the orbital frame.
      * \param[in] t_h The \f$ x \f$-axis component of the node vector in the orbital frame.
      * \param[in] t_k The \f$ y \f$-axis component of the node vector in the orbital frame.
      */
      Equinoctial(Real const t_p, Real const t_f, Real const t_g, Real const t_h, Real const t_k)
        : p(t_p), f(t_f), g(t_g), h(t_h), k(t_k) {}

      /**
      * Struct constructor for the (modified) equinoctial orbit parameters.
      * \param[in] t_equi The vector of equinoctial orbit parameters \f$ [p, f, g, h, k]^\top \f$.
      * \note The vector \f$ t_{\text{equinoctial}} \f$ must have 5 elements.
      */
      Equinoctial(Vector5 const & t_equi)
        : p(t_equi(0)), f(t_equi(1)), g(t_equi(2)), h(t_equi(3)), k(t_equi(4))
      {}

      /**
      * Enable the default equinoctial orbit parameters copy constructor.
      */
      Equinoctial(Equinoctial const &) = default;

      /**
      * Enable the default equinoctial orbit parameters move constructor.
      */
      Equinoctial(Equinoctial &&) = default;

      /**
      * Enable the default equinoctial orbit parameters assignment operator.
      */
      Equinoctial & operator=(const Equinoctial &) = default;

      /**
      * Enable the default equinoctial orbit parameters move assignment operator.
      */
      Equinoctial & operator=(Equinoctial &&) = default;

      /**
      * Get the equinoctial orbit parameters as a vector.
      * \return The vector of equinoctial orbit parameters \f$ [p, f, g, h, k]^\top \f$.
      */
      Vector5 vector() const {
        Vector5 vec;
        vec << this->p, this->f, this->g, this->h, this->k;
        return vec;
      }

      /**
      * Print the equinoctial orbit parameters on a string.
      * \return Equinoctial orbit parameters string.
      */
      std::string info() const {
        std::ostringstream os;
        os <<
          "p : semi-latus rectum  = " << this->p << " (UA)" << std::endl <<
          "f : x-axis ecc. vector = " << this->f << " (-)" << std::endl <<
          "g : y-axis ecc. vector = " << this->g << " (-)" << std::endl <<
          "h : x-axis node vector = " << this->h << " (-)" << std::endl <<
          "k : y-axis node vector = " << this->k << " (-)" << std::endl;
          return os.str();
      }

      /**
      * Print the equinoctial orbit parameters on a stream.
      * \param[in,out] os Output stream.
      */
      void info(std::ostream & os) {os << this->info();}

      /**
      * Reset the equinoctial orbit parameters to NaN.
      */
      void reset() {
        this->p = QUIET_NAN;
        this->f = QUIET_NAN;
        this->g = QUIET_NAN;
        this->h = QUIET_NAN;
        this->k = QUIET_NAN;
      }

      /**
      * Check if the equinoctial orbit parameters are valid, *i.e.*, finite, with \f$ p > 0 \f$ and
      * \f$ f^2 + g^2 < 1 \f$ (elliptic orbits).
      * \return True if the equinoctial orbit parameters are valid, false otherwise.
      */
      bool sanity_check() const
      {
        #define CMD "Astro::OrbitalElements::Equinoctial::sanity_check(...): "

        if (!std::isfinite(this->p) || this->p <= 0.0) {
          ASTRO_WARNING(CMD "invalid semi-latus rectum, p = " << this->p << ".");
          return false;
        }
        if (!std::isfinite(this->f) || this->e() >= 1.0) {
          ASTRO_WARNING(CMD "invalid x-axis component of the eccentricity vector, f = " << this->f << ".");
          return false;
        }
        if (!std::isfinite(this->g)) {
          ASTRO_WARNING(CMD "invalid y-axis component of the eccentricity vector, g = " << this->g << ".");
          return false;
        }
        if (!std::isfinite(this->h)) {
          ASTRO_WARNING(CMD "invalid x-axis component of the node vector, h = " << this->h << ".");
          return false;
        }
        if (!std::isfinite(this->k)) {
          ASTRO_WARNING(CMD "invalid y-axis component of the node vector, k = " << this->k << ".");
          return false;
        }

        return true;

        #undef CMD
      }

      /**
      * Check if the (posigrade) equinoctial orbit is singular, *i.e.*, retrograde equatorial
      * (\f$ |i - \pi| < \varepsilon_i \f$).
      * \param[in] tol_i Tolerance \f$ \varepsilon_i \f$ for the singularity check on the inclination.
      * \return True if the equinoctial orbit is singular, false otherwise.
      */
      bool is_singular(Real tol_i = EPSILON_LOW) const
      {
        return std::abs(this->i() - PI) < tol_i;
      }

      /**
      * Check if the equinoctial orbit is nonsingular (see is_singular()).
      * \param[in] tol_i Tolerance \f$ \varepsilon_i \f$ for the singularity check on the inclination.
      * \return True if the equinoctial orbit is nonsingular, false otherwise.
      */
      bool is_nonsingular(Real tol_i = EPSILON_LOW) const
      {
        return !this->is_singular(tol_i);
      }

      /**
      * Compute the argument of latitude \f$ u = \omega + \nu = L - \Omega = \arctan\left(h\sin(L) -
      * k\cos(L), h\cos(L) + k\sin(L)\right) \f$ (posigrade, non-equatorial orbits).
      * \param[in] L The true longitude \f$ L \f$.
      * \return The argument of latitude \f$ u \f$.
      */
      Real u(Real L) const
      {
        Real s_L{std::sin(L)}, c_L{std::cos(L)};
        return std::atan2(this->h*s_L - this->k*c_L, this->h*c_L + this->k*s_L);
      }

      /**
      * Compute the semi-major axis \f$ a = \displaystyle\frac{p}{1 - f^2 - g^2} \f$ (UA).
      * \return The semi-major axis \f$ a \f$.
      */
      Real a() const {return this->p / (1.0 - this->f*this->f - this->g*this->g);}

      /**
      * Compute the eccentricity \f$ e = \sqrt{f^2 + g^2} \f$ (-).
      * \return The eccentricity \f$ e \f$.
      */
      Real e() const {return std::hypot(this->f, this->g);}

      /**
      * Compute the inclination \f$ i = \arctan\left(2\sqrt{h^2 + k^2}, 1 - h^2 - k^2\right) \f$ (rad).
      * \return The inclination \f$ i \f$.
      */
      Real i() const
      {
        Real h2{this->h * this->h}, k2{this->k * this->k};
        return std::atan2(2.0*std::sqrt(h2 + k2), 1.0 - h2 - k2);
      }

      /**
      * Compute the argument of periapsis \f$ \omega = \arctan\left(gh - fk, fh + gk\right) \f$ (rad).
      * \return The argument of periapsis \f$ \omega \f$.
      */
      Real omega() const
      {
        return std::atan2(
          this->g*this->h - this->f*this->k,
          this->f*this->h + this->g*this->k
        );
      }

      /**
      * Compute the right ascension of the ascending node \f$ \Omega = \arctan\left(k, h\right) \f$ (rad).
      * \return The right ascension of the ascending node \f$ \Omega \f$.
      */
      Real Omega() const {return std::atan2(this->k, this->h);}

    }; // struct Equinoctial


    /*\
     |    ___              _                  _             _
     |   / _ \ _   _  __ _| |_ ___ _ __ _ __ (_) ___  _ __ (_) ___
     |  | | | | | | |/ _` | __/ _ \ '__| '_ \| |/ _ \| '_ \| |/ __|
     |  | |_| | |_| | (_| | ||  __/ |  | | | | | (_) | | | | | (__
     |   \__\_\\__,_|\__,_|\__\___|_|  |_| |_|_|\___/|_| |_|_|\___|
     |
    \*/

    /**
    * \brief Structure container for the quaternionic orbital elements.
    *
    * Structure container for the quaternionic orbital elements (see Astro::Conversions), which are:
    *   - the semi-latus rectum \f$ p \f$ (UA),
    *   - the \f$ x \f$-axis component of the eccentricity vector in the ideal frame \f$ f \f$ (-),
    *   - the \f$ y \f$-axis component of the eccentricity vector in the ideal frame \f$ g \f$ (-),
    *   - the unit quaternion \f$ \mathbf{q} = [q_0, q_1, q_2, q_3]^\top \f$ (scalar first) of the
    *     rotation from the inertial frame to the ideal frame of the orbital plane (-).
    *
    * Together with the true longitude \f$ \theta \f$ in the ideal frame, they describe any elliptic
    * orbit without singularities. For posigrade orbits with \f$ q_3 = 0 \f$, the ideal frame is the
    * equinoctial frame and \f$ h = q_1/q_0 \f$, \f$ k = q_2/q_0 \f$, \f$ \theta = L \f$.
    *
    * \note The ideal frames are introduced in A. Deprit, *"Ideal frames for perturbed Keplerian
    * motions"*, Celestial Mechanics, Vol. 13, 1976. A related set of quaternionic elements is in
    * J. Roa and N. J. Kasdin, *"Alternative Set of Nonsingular Quaternionic Orbital Elements"*,
    * Journal of Guidance, Control, and Dynamics, Vol. 40, No. 11, 2017.
    */
    struct Quaternionic
    {
      Real    p{QUIET_NAN};    /**< Semi-latus rectum \f$ p \f$ (UA). */
      Real    f{QUIET_NAN};    /**< \f$ x \f$-axis component of the eccentricity vector in the ideal frame (-). */
      Real    g{QUIET_NAN};    /**< \f$ y \f$-axis component of the eccentricity vector in the ideal frame (-). */
      Vector4 q{NAN_VEC4};     /**< Quaternion \f$ [q_0, q_1, q_2, q_3]^\top \f$ (scalar first) of the ideal frame (-). */

      /**
      * Structure constructor for the quaternionic orbital elements.
      */
      Quaternionic() {}

      /**
      * Structure constructor for the quaternionic orbital elements.
      * \param[in] t_p The semi-latus rectum \f$ p \f$.
      * \param[in] t_f The \f$ x \f$-axis component of the eccentricity vector in the ideal frame.
      * \param[in] t_g The \f$ y \f$-axis component of the eccentricity vector in the ideal frame.
      * \param[in] t_q The quaternion \f$ [q_0, q_1, q_2, q_3]^\top \f$ (scalar first) of the ideal frame.
      */
      Quaternionic(Real const t_p, Real const t_f, Real const t_g, Vector4 const & t_q)
        : p(t_p), f(t_f), g(t_g), q(t_q) {}

      /**
      * Structure constructor for the quaternionic orbital elements.
      * \param[in] t_quat The vector \f$ [p, f, g, q_0, q_1, q_2, q_3]^\top \f$.
      */
      Quaternionic(Vector7 const & t_quat)
        : p(t_quat(0)), f(t_quat(1)), g(t_quat(2)), q(t_quat.tail<4>()) {}

      /**
      * Enable the default quaternionic orbital elements copy constructor.
      */
      Quaternionic(Quaternionic const &) = default;

      /**
      * Enable the default quaternionic orbital elements move constructor.
      */
      Quaternionic(Quaternionic &&) = default;

      /**
      * Enable the default quaternionic orbital elements assignment operator.
      */
      Quaternionic & operator=(const Quaternionic &) = default;

      /**
      * Enable the default quaternionic orbital elements move assignment operator.
      */
      Quaternionic & operator=(Quaternionic &&) = default;

      /**
      * Get the quaternionic orbital elements as a vector.
      * \return The vector \f$ [p, f, g, q_0, q_1, q_2, q_3]^\top \f$.
      */
      Vector7 vector() const {
        Vector7 vec;
        vec << this->p, this->f, this->g, this->q;
        return vec;
      }

      /**
      * Get the rotation matrix of the ideal frame.
      * \return The rotation matrix from the ideal frame to the inertial frame.
      */
      Rotation rotation() const {return Conversions::quaternion_to_rotation<Real>(this->q);}

      /**
      * Compute the eccentricity \f$ e = \sqrt{f^2 + g^2} \f$ (-).
      * \return The eccentricity \f$ e \f$.
      */
      Real e() const {return std::hypot(this->f, this->g);}

      /**
      * Compute the semi-major axis \f$ a = p/(1 - f^2 - g^2) \f$ (UA).
      * \return The semi-major axis \f$ a \f$.
      */
      Real a() const {return this->p / (1.0 - this->f*this->f - this->g*this->g);}

      /**
      * Print the quaternionic orbital elements on a string.
      * \return The quaternionic orbital elements string.
      */
      std::string info() const {
        std::ostringstream os;
        os <<
          "p : semi-latus rectum  = " << this->p << " (UA)" << std::endl <<
          "f : x-axis ecc. vector = " << this->f << " (-)" << std::endl <<
          "g : y-axis ecc. vector = " << this->g << " (-)" << std::endl <<
          "q : ideal frame quat.  = " << this->q.transpose() << " (-)" << std::endl;
          return os.str();
      }

      /**
      * Print the quaternionic orbital elements on a stream.
      * \param[in,out] os Output stream.
      */
      void info(std::ostream & os) {os << this->info();}

      /**
      * Reset the quaternionic orbital elements to NaN.
      */
      void reset()
      {
        this->p = QUIET_NAN;
        this->f = QUIET_NAN;
        this->g = QUIET_NAN;
        this->q = NAN_VEC4;
      }

      /**
      * Check if the quaternionic orbital elements are valid, *i.e.*, finite, with \f$ p > 0 \f$,
      * \f$ e < 1 \f$, and a unit quaternion.
      * \param[in] tol Tolerance on the unit norm of the quaternion.
      * \return True if the quaternionic orbital elements are valid, false otherwise.
      */
      bool sanity_check(Real const tol = EPSILON_LOW) const
      {
        #define CMD "Astro::OrbitalElements::Quaternionic::sanity_check(...): "

        if (!std::isfinite(this->p) || this->p <= 0.0) {
          ASTRO_WARNING(CMD "invalid semi-latus rectum, p = " << this->p << ".");
          return false;
        }
        if (!std::isfinite(this->f) || !std::isfinite(this->g) || this->e() >= 1.0) {
          ASTRO_WARNING(CMD "invalid eccentricity vector, f = " << this->f << ", g = " << this->g << ".");
          return false;
        }
        if (!this->q.allFinite() || std::abs(this->q.norm() - 1.0) > tol) {
          ASTRO_WARNING(CMD "invalid quaternion, q = " << this->q.transpose() << ".");
          return false;
        }
        return true;

        #undef CMD
      }

    }; // struct Quaternionic

    /*\
     |   Anomaly conversions (elliptic orbits). The angles are returned in [0, 2π).
    \*/

    /**
    * Compute the eccentric anomaly \f$ E \f$ from the true anomaly \f$ \nu \f$ (see
    * Conversions::true_to_eccentric_anomaly()).
    * \param[in] nu The true anomaly \f$ \nu \f$.
    * \param[in] e The eccentricity \f$ 0 \leq e < 1 \f$.
    * \return The eccentric anomaly \f$ E \in [0, 2\pi) \f$.
    */
    inline Real nu_to_E(Real const nu, Real const e)
    {
      return AngleInRange(Conversions::true_to_eccentric_anomaly<Real>(nu, e));
    }

    /**
    * Compute the eccentric anomaly \f$ E \f$ from the true anomaly \f$ \nu \f$.
    * \param[in] nu The true anomaly \f$ \nu \f$.
    * \param[in] kepl The keplerian orbital elements.
    * \return The eccentric anomaly \f$ E \in [0, 2\pi) \f$.
    */
    inline Real nu_to_E(Real const nu, Keplerian const & kepl) {return nu_to_E(nu, kepl.e);}

    /**
    * Compute the true anomaly \f$ \nu \f$ from the eccentric anomaly \f$ E \f$ (see
    * Conversions::eccentric_to_true_anomaly()).
    * \param[in] E The eccentric anomaly \f$ E \f$.
    * \param[in] e The eccentricity \f$ 0 \leq e < 1 \f$.
    * \return The true anomaly \f$ \nu \in [0, 2\pi) \f$.
    */
    inline Real E_to_nu(Real const E, Real const e)
    {
      return AngleInRange(Conversions::eccentric_to_true_anomaly<Real>(E, e));
    }

    /**
    * Compute the true anomaly \f$ \nu \f$ from the eccentric anomaly \f$ E \f$.
    * \param[in] E The eccentric anomaly \f$ E \f$.
    * \param[in] kepl The keplerian orbital elements.
    * \return The true anomaly \f$ \nu \in [0, 2\pi) \f$.
    */
    inline Real E_to_nu(Real const E, Keplerian const & kepl) {return E_to_nu(E, kepl.e);}

    /**
    * Compute the mean anomaly \f$ M = E - e\sin E \f$ from the eccentric anomaly \f$ E \f$.
    * \param[in] E The eccentric anomaly \f$ E \f$.
    * \param[in] e The eccentricity \f$ 0 \leq e < 1 \f$.
    * \return The mean anomaly \f$ M \in [0, 2\pi) \f$.
    */
    inline Real E_to_M(Real const E, Real const e)
    {
      return AngleInRange(Conversions::eccentric_to_mean_anomaly<Real>(E, e));
    }

    /**
    * Compute the mean anomaly \f$ M = E - e\sin E \f$ from the eccentric anomaly \f$ E \f$.
    * \param[in] E The eccentric anomaly \f$ E \f$.
    * \param[in] kepl The keplerian orbital elements.
    * \return The mean anomaly \f$ M \in [0, 2\pi) \f$.
    */
    inline Real E_to_M(Real const E, Keplerian const & kepl) {return E_to_M(E, kepl.e);}

    /**
    * Compute the mean anomaly \f$ M \f$ from the true anomaly \f$ \nu \f$.
    * \param[in] nu The true anomaly \f$ \nu \f$.
    * \param[in] e The eccentricity \f$ 0 \leq e < 1 \f$.
    * \return The mean anomaly \f$ M \in [0, 2\pi) \f$.
    */
    inline Real nu_to_M(Real const nu, Real const e)
    {
      return E_to_M(Conversions::true_to_eccentric_anomaly<Real>(nu, e), e);
    }

    /**
    * Compute the mean anomaly \f$ M \f$ from the true anomaly \f$ \nu \f$.
    * \param[in] nu The true anomaly \f$ \nu \f$.
    * \param[in] kepl The keplerian orbital elements.
    * \return The mean anomaly \f$ M \in [0, 2\pi) \f$.
    */
    inline Real nu_to_M(Real const nu, Keplerian const & kepl) {return nu_to_M(nu, kepl.e);}

    /**
    * Compute the eccentric anomaly \f$ E \f$ from the mean anomaly \f$ M \f$ by solving Kepler's
    * equation \f$ E - e\sin E = M \f$ with Newton's method (with saturated steps).
    * \param[in] M The mean anomaly \f$ M \f$.
    * \param[in] e The eccentricity \f$ 0 \leq e < 1 \f$.
    * \return The eccentric anomaly \f$ E \in [0, 2\pi) \f$.
    */
    inline Real M_to_E(Real M, Real const e)
    {
      #define CMD "Astro::OrbitalElements::M_to_E(...): "

      M = AngleInRange(M);
      Real E{e < 0.8 ? M : PI}, dE{INFTY};
      for (Integer k{0}; k < 100 && std::abs(dE) > EPSILON_HIGH; ++k) {
        dE = (E - e*std::sin(E) - M) / (1.0 - e*std::cos(E));
        E -= std::clamp(dE, -0.5, 0.5);
      }
      ASTRO_ASSERT(std::abs(dE) <= EPSILON_HIGH, CMD "convergence not reached: E = " << E <<
        ", dE = " << dE << ", M = " << M << ", e = " << e << ".");
      return AngleInRange(E);

      #undef CMD
    }

    /**
    * Compute the eccentric anomaly \f$ E \f$ from the mean anomaly \f$ M \f$.
    * \param[in] M The mean anomaly \f$ M \f$.
    * \param[in] kepl The keplerian orbital elements.
    * \return The eccentric anomaly \f$ E \in [0, 2\pi) \f$.
    */
    inline Real M_to_E(Real const M, Keplerian const & kepl) {return M_to_E(M, kepl.e);}

    /**
    * Compute the hyperbolic anomaly \f$ H \f$ from the mean anomaly \f$ M \f$ by solving Kepler's
    * hyperbolic equation \f$ e\sinh H - H = M \f$ with Newton's method.
    * \note The hyperbolic anomaly is not an angle: neither \f$ M \f$ nor \f$ H \f$ are wrapped.
    * \param[in] M The (hyperbolic) mean anomaly \f$ M \f$.
    * \param[in] e The eccentricity \f$ e > 1 \f$.
    * \return The hyperbolic anomaly \f$ H \f$ (with the same sign as \f$ M \f$).
    */
    inline Real M_to_H(Real const M, Real const e)
    {
      #define CMD "Astro::OrbitalElements::M_to_H(...): "

      Real const abs_M{std::abs(M)};
      Real H{abs_M < 6.0*e ? std::cbrt(6.0*abs_M/e) : std::log(2.0*abs_M/e)}, dH{INFTY};
      if (abs_M == 0.0) {return 0.0;}
      for (Integer k{0}; k < 100 && std::abs(dH) > EPSILON_HIGH*std::max(1.0, std::abs(H)); ++k) {
        dH = (e*std::sinh(H) - H - abs_M) / (e*std::cosh(H) - 1.0);
        H -= dH;
      }
      ASTRO_ASSERT(std::abs(dH) <= EPSILON_HIGH*std::max(1.0, std::abs(H)), CMD "convergence not reached: H = " <<
        H << ", dH = " << dH << ", M = " << M << ", e = " << e << ".");
      return M < 0.0 ? -H : H;

      #undef CMD
    }

    /**
    * Compute the (hyperbolic) mean anomaly \f$ M = e\sinh H - H \f$ from the hyperbolic anomaly \f$ H \f$.
    * \param[in] H The hyperbolic anomaly \f$ H \f$.
    * \param[in] e The eccentricity \f$ e > 1 \f$.
    * \return The (hyperbolic) mean anomaly \f$ M \f$ (not wrapped).
    */
    inline Real H_to_M(Real const H, Real const e) {return e*std::sinh(H) - H;}

    /**
    * Compute the true anomaly \f$ \nu \f$ from the hyperbolic anomaly \f$ H \f$ as
    * \f[ \nu = 2\arctan\left(\sqrt{\frac{e + 1}{e - 1}}\tanh\left(\frac{H}{2}\right)\right) \text{.} \f]
    * \note Refer to R. H. Battin, *"An Introduction to the Mathematics and Methods of
    * Astrodynamics"*, AIAA Education Series, 1999, p. 167.
    * \param[in] H The hyperbolic anomaly \f$ H \f$.
    * \param[in] e The eccentricity \f$ e > 1 \f$.
    * \return The true anomaly \f$ \nu \in (-\nu_\infty, \nu_\infty) \f$.
    */
    inline Real H_to_nu(Real const H, Real const e)
    {
      return 2.0*std::atan(std::sqrt((e + 1.0)/(e - 1.0))*std::tanh(H/2.0));
    }

    /**
    * Compute the true longitude \f$ L = \nu + \omega + I\Omega \f$ from the true anomaly \f$ \nu \f$.
    * \param[in] nu The true anomaly \f$ \nu \f$.
    * \param[in] kepl The keplerian orbital elements.
    * \param[in] I The posigrade (+1)/retrograde (-1) factor.
    * \return The true longitude \f$ L \in [0, 2\pi) \f$.
    */
    inline Real nu_to_L(Real const nu, Keplerian const & kepl, Factor const I)
    {
      return AngleInRange(nu + kepl.omega + static_cast<Real>(I)*kepl.Omega);
    }

    /**
    * Compute the true anomaly \f$ \nu = L - \omega - I\Omega \f$ from the true longitude \f$ L \f$.
    * \param[in] L The true longitude \f$ L \f$.
    * \param[in] kepl The keplerian orbital elements.
    * \param[in] I The posigrade (+1)/retrograde (-1) factor.
    * \return The true anomaly \f$ \nu \in [0, 2\pi) \f$.
    */
    inline Real L_to_nu(Real const L, Keplerian const & kepl, Factor const I)
    {
      return AngleInRange(L - kepl.omega - static_cast<Real>(I)*kepl.Omega);
    }

    /**
    * Compute the mean longitude \f$ \lambda = M + \omega + I\Omega \f$ from the mean anomaly \f$ M \f$.
    * \param[in] M The mean anomaly \f$ M \f$.
    * \param[in] kepl The keplerian orbital elements.
    * \param[in] I The posigrade (+1)/retrograde (-1) factor.
    * \return The mean longitude \f$ \lambda \in [0, 2\pi) \f$.
    */
    inline Real M_to_lambda(Real const M, Keplerian const & kepl, Factor const I)
    {
      return AngleInRange(M + kepl.omega + static_cast<Real>(I)*kepl.Omega);
    }

    /**
    * Compute the mean anomaly \f$ M = \lambda - \omega - I\Omega \f$ from the mean longitude \f$ \lambda \f$.
    * \param[in] lambda The mean longitude \f$ \lambda \f$.
    * \param[in] kepl The keplerian orbital elements.
    * \param[in] I The posigrade (+1)/retrograde (-1) factor.
    * \return The mean anomaly \f$ M \in [0, 2\pi) \f$.
    */
    inline Real lambda_to_M(Real const lambda, Keplerian const & kepl, Factor const I)
    {
      return AngleInRange(lambda - kepl.omega - static_cast<Real>(I)*kepl.Omega);
    }

    /**
    * Compute the mean longitude \f$ \lambda = L - \nu + M \f$ from the true longitude \f$ L \f$.
    * \param[in] L The true longitude \f$ L \f$.
    * \param[in] nu The true anomaly \f$ \nu \f$.
    * \param[in] M The mean anomaly \f$ M \f$.
    * \return The mean longitude \f$ \lambda \in [0, 2\pi) \f$.
    */
    inline Real L_to_lambda(Real const L, Real const nu, Real const M) {return AngleInRange(L - nu + M);}

    /**
    * Compute the true longitude \f$ L = \lambda + \nu - M \f$ from the mean longitude \f$ \lambda \f$.
    * \param[in] lambda The mean longitude \f$ \lambda \f$.
    * \param[in] nu The true anomaly \f$ \nu \f$.
    * \param[in] M The mean anomaly \f$ M \f$.
    * \return The true longitude \f$ L \in [0, 2\pi) \f$.
    */
    inline Real lambda_to_L(Real const lambda, Real const nu, Real const M) {return AngleInRange(lambda + nu - M);}
    /*\
     |      _                                _
     |     / \   _ __   ___  _ __ ___   __ _| |_   _
     |    / _ \ | '_ \ / _ \| '_ ` _ \ / _` | | | | |
     |   / ___ \| | | | (_) | | | | | | (_| | | |_| |
     |  /_/   \_\_| |_|\___/|_| |_| |_|\__,_|_|\__, |
     |                                         |___/
    \*/

    /**
    * \brief Structure container for the orbital anomalies.
    *
    * Structure container for the orbital anomalies, which is made of the following anomalies:
    *   - the true anomaly \f$ \nu \f$ (rad),
    *   - the mean anomaly \f$ M \f$ (rad),
    *   - the eccentric anomaly \f$ E \f$ (rad),
    *   - the hyperbolic anomaly \f$ H \f$ (rad),
    *   - the true longitude \f$ L \f$ (rad),
    *   - the mean longitude \f$ \lambda \f$ (rad).
    */
    struct Anomaly
    {
      Real nu{0.0};     /**< True anomaly \f$ \nu \f$ (rad). */
      Real M{0.0};      /**< Mean anomaly \f$ M \f$ (rad). */
      Real E{0.0};      /**< Eccentric anomaly \f$ E \f$ (rad). */
      Real H{0.0};      /**< Hyperbolic anomaly \f$ H \f$ (rad). */
      Real L{0.0};      /**< True longitude \f$ L \f$ (rad). */
      Real lambda{0.0}; /**< Mean longitude \f$ \lambda \f$ (rad). */

      /**
      * Structure constructor for the orbit anomalies.
      */
      Anomaly() {}

      /**
      * Enable the default orbit anomalies copy constructor.
      */
      Anomaly(Anomaly const &) = default;

      /**
      * Enable the default orbit anomalies move constructor.
      */
      Anomaly(Anomaly &&) = default;

      /**
      * Enable the default orbit anomalies assignment operator.
      */
      Anomaly & operator=(const Anomaly &) = default;

      /**
      * Enable the default orbit anomalies move assignment operator.
      */
      Anomaly & operator=(Anomaly &&) = default;

      /**
      * Set the true anomaly \f$ \nu \f$ and compute the other anomalies accordingly.
      * \param[in] t_nu The true anomaly \f$ \nu \f$.
      * \param[in] kepl The keplerian orbital elements.
      * \param[in] I The posigrade (+1)/retrograde (-1) factor.
      * \tparam Hyperbolic If true, the hyperbolic anomaly \f$ H \f$ is also computed.
      */
      template<bool Hyperbolic = false>
      void set_nu(Real t_nu, Keplerian const & kepl, Factor const I)
      {
        t_nu = AngleInRange(t_nu);
        ASTRO_ASSERT(kepl.sanity_check(), "Astro::OrbitalElements::Anomaly: invalid keplerian orbital elements.");
        this->nu     = t_nu;
        this->M      = nu_to_M(this->nu, kepl);
        this->E      = nu_to_E(this->nu, kepl);
        this->L      = nu_to_L(this->nu, kepl, I);
        this->lambda = M_to_lambda(this->M, kepl, I);
        this->H      = QUIET_NAN;
        if constexpr (Hyperbolic) {this->H = M_to_H(this->M, kepl.e);}
      }


      /**
      * Set the mean anomaly \f$ M \f$.
      * \param[in] t_M The mean anomaly \f$ M \f$.
      * \param[in] kepl The keplerian orbital elements.
      * \param[in] I The posigrade (+1)/retrograde (-1) factor.
      * \tparam Hyperbolic If true, the hyperbolic anomaly \f$ H \f$ is also computed.
      */
      template<bool Hyperbolic = false>
      void set_M(Real t_M, Keplerian const & kepl, Factor const I)
      {
        t_M = AngleInRange(t_M);
        ASTRO_ASSERT(kepl.sanity_check(), "Astro::OrbitalElements::Anomaly: invalid keplerian orbital elements.");
        this->E      = M_to_E(t_M, kepl);
        this->nu     = E_to_nu(this->E, kepl);
        this->M      = t_M;
        this->L      = nu_to_L(this->nu, kepl, I);
        this->lambda = M_to_lambda(this->M, kepl, I);
        this->H      = QUIET_NAN;
        if constexpr (Hyperbolic) {this->H = M_to_H(this->M, kepl.e);}
      }

      /**
      * \brief Set the eccentric anomaly \f$ E \f$.
      *
      * Set the eccentric anomaly \f$ E \f$, and compute the mean anomaly \f$ M \f$ and the true anomaly
      * \f$ \nu \f$ accordingly.
      *
      \note Refer to *"A note on the relations between true and eccentric anomalies in the two-body
      * problem"* by R. Broucke and P. Cefola, Celestial Mechanics, Vol. 7, pp. 300-389, 1973.
      * \param[in] t_E The eccentric anomaly \f$ E \f$.
      * \param[in] kepl The keplerian orbital elements.
      * \param[in] I The posigrade (+1)/retrograde (-1) factor.
      * \tparam Hyperbolic If true, the hyperbolic anomaly \f$ H \f$ is also computed.
      */
      template<bool Hyperbolic = false>
      void set_E(Real t_E, Keplerian const & kepl, Factor const I)
      {
        t_E = AngleInRange(t_E);
        ASTRO_ASSERT(kepl.sanity_check(), "Astro::OrbitalElements::Anomaly: invalid keplerian orbital elements.");
        this->nu     = E_to_nu(t_E, kepl);
        this->M      = E_to_M(t_E, kepl);
        this->E      = t_E;
        this->L      = nu_to_L(this->nu, kepl, I);
        this->lambda = M_to_lambda(this->M, kepl, I);
        this->H      = QUIET_NAN;
        if constexpr (Hyperbolic) {this->H = M_to_H(this->M, kepl.e);}
      }

      /**
      * \brief Set the true longitude \f$ L \f$.
      *
      * Set the true longitude \f$ L \f$, and compute the true anomaly \f$ \nu \f$, the mean anomaly
      * \f$ M \f$, and the eccentric anomaly \f$ E \f$ accordingly.
      * \param[in] t_L The true longitude \f$ L \f$.
      * \param[in] kepl The keplerian orbital elements.
      * \param[in] I The posigrade (+1)/retrograde (-1) factor.
      * \tparam Hyperbolic If true, the hyperbolic anomaly \f$ H \f$ is also computed.
      */
      template<bool Hyperbolic = false>
      void set_L(Real t_L, Keplerian const & kepl, Factor const I)
      {
        #define CMD "Astro::OrbitalElements::Anomaly::L(...): "

        t_L = AngleInRange(t_L);
        this->set_nu<Hyperbolic>(L_to_nu(t_L, kepl, I) , kepl, I);

        ASTRO_ASSERT(std::abs(AngleDifference(this->L, t_L)) < EPSILON_MEDIUM,
          CMD "conversion error, L = " << t_L << " ≠ " << this->L << ".");

        #undef CMD
      }

      /**
      * \brief Set the mean longitude \f$ \lambda \f$.
      *
      * Set the mean longitude \f$ \lambda \f$, and compute the true anomaly \f$ \nu \f$, the mean anomaly
      * \f$ M \f$, and the eccentric anomaly \f$ E \f$ accordingly.
      * \param[in] t_lambda The mean longitude \f$ \lambda \f$.
      * \param[in] kepl The keplerian orbital elements.
      * \param[in] I The posigrade (+1)/retrograde (-1) factor.
      * \tparam Hyperbolic If true, the hyperbolic anomaly \f$ H \f$ is also computed.
      */
      template<bool Hyperbolic = false>
      void set_lambda(Real t_lambda, Keplerian const & kepl, Factor const I)
      {
        #define CMD "Astro::OrbitalElements::Anomaly::lambda(...): "

        t_lambda = AngleInRange(t_lambda);
        this->set_M<Hyperbolic>(lambda_to_M(t_lambda, kepl, I), kepl, I);

        ASTRO_ASSERT(std::abs(AngleDifference(this->lambda, t_lambda)) < EPSILON_MEDIUM,
          CMD "conversion error, lambda = " << t_lambda << " ≠ " << this->lambda << ".");

        #undef CMD
      }

      /**
      * \brief Set the hyperbolic anomaly \f$ H \f$.
      *
      * Set the hyperbolic anomaly \f$ H \f$, and compute the mean anomaly \f$ M \f$ and the true anomaly
      * \f$ \nu \f$ accordingly.
      * \param[in] t_H The hyperbolic anomaly \f$ H \f$.
      * \param[in] kepl The keplerian orbital elements.
      * \param[in] I The posigrade (+1)/retrograde (-1) factor.
      */
      void set_H(Real const t_H, Keplerian const & kepl, Factor const I)
      {
        #define CMD "Astro::OrbitalElements::Anomaly::H(...): "

        this->set_nu<true>(H_to_nu(t_H, kepl.e), kepl, I);

        ASTRO_ASSERT(std::abs(this->H - t_H) < EPSILON_HIGH,
          CMD "conversion error, H = " << t_H << " ≠ " << this->H << ".");

        #undef CMD
      }

      /**
      * Print the orbit anomialies on a string.
      * \return The orbit anomialies parameters string.
      */
      std::string info() const {
        std::ostringstream os;
        os <<
          "v : true anomaly       = " << this->nu << " (rad) = " << Rad_To_Deg(this->nu) << " (deg)" << std::endl <<
          "M : mean anomaly       = " << this->M << " (rad) = " << Rad_To_Deg(this->M) << " (deg)" << std::endl <<
          "E : eccentric anomaly  = " << this->E << " (rad) = " << Rad_To_Deg(this->E) << " (deg)" << std::endl <<
          "L : true longitude     = " << this->L << " (rad) = " << Rad_To_Deg(this->L) << " (deg)" << std::endl <<
          "λ : mean longitude     = " << this->lambda << " (rad) = " << Rad_To_Deg(this->lambda) << " (deg)" << std::endl <<
          "H : hyperbolic anomaly = " << this->H << " (rad) = " << Rad_To_Deg(this->H) << " (deg)" << std::endl;
          return os.str();
      }

      /**
      * Print the orbit anomialies on a stream.
      * \param[in,out] os Output stream.
      */
      void info(std::ostream & os) {os << this->info();}

      /**
      * Reset the orbit anomalies to NaN.
      */
      void reset()
      {
        this->nu     = QUIET_NAN;
        this->M      = QUIET_NAN;
        this->E      = QUIET_NAN;
        this->L      = QUIET_NAN;
        this->lambda = QUIET_NAN;
        this->H      = QUIET_NAN;
      }

      /**
      * Check if the orbit anomalies are valid, *i.e.*, finite.
      * \return True if the orbit anomalies are valid, false otherwise.
      * \tparam Hyperbolic If true, the hyperbolic anomaly \f$ H \f$ is also checked.
      */
      template<bool Hyperbolic = false>
      bool sanity_check() const
      {
        #define CMD "Astro::OrbitalElements::Anomaly::sanity_check(...): "

        if (!(std::isfinite(this->nu))) {
          ASTRO_ERROR(CMD "invalid true anomaly.");
          return false;
        }
        if (!(std::isfinite(this->M))) {
          ASTRO_ERROR(CMD "invalid mean anomaly.");
          return false;
        }
        if (!(std::isfinite(this->E))) {
          ASTRO_ERROR(CMD "invalid eccentric anomaly.");
          return false;
        }
        if (!(std::isfinite(this->L))) {
          ASTRO_ERROR(CMD "invalid true longitude.");
          return false;
        }
        if (!(std::isfinite(this->lambda))) {
          ASTRO_ERROR(CMD "invalid mean longitude.");
          return false;
        }
        if constexpr (Hyperbolic) {
          if (!(std::isfinite(this->H))) {
            ASTRO_ERROR(CMD "invalid hyperbolic anomaly.");
            return false;
          }
        }
        return true;

        #undef CMD
      }

    }; // struct Anomaly

    /*\
     |   Conversions between the orbital elements structures. They are thin wrappers of the
     |   scalar-generic kernels of the Astro::Conversions namespace.
    \*/

    /**
    * Convert the cartesian state (position and velocity) vectors to the keplerian orbital elements
    * (see Conversions::cartesian_to_keplerian() for the conventions on the singular orbits).
    * \param[in] cart The cartesian state (position and velocity) vectors.
    * \param[in] mu The gravitational parameter.
    * \param[out] kepl The keplerian orbital elements.
    * \return The true anomaly \f$ \nu \f$ (rad).
    */
    inline Real cartesian_to_keplerian(Cartesian const & cart, Real const mu, Keplerian & kepl)
    {
      Vector6 const x{Conversions::cartesian_to_keplerian(cart.vector(), mu)};
      kepl = Keplerian(x.head<5>());
      return x(5);
    }

    /**
    * Convert the keplerian orbital elements to the cartesian state (position and velocity) vectors.
    * \param[in] kepl The keplerian orbital elements.
    * \param[in] nu The true anomaly \f$ \nu \f$.
    * \param[in] mu The gravitational parameter.
    * \param[out] cart The cartesian state (position and velocity) vectors.
    */
    inline void keplerian_to_cartesian(Keplerian const & kepl, Real const nu, Real const mu, Cartesian & cart)
    {
      Vector6 x;
      x << kepl.vector(), nu;
      cart = Cartesian(Conversions::keplerian_to_cartesian<Real>(x, mu));
    }

    /**
    * Convert the cartesian state (position and velocity) vectors to the equinoctial orbital elements.
    * \param[in] cart The cartesian state (position and velocity) vectors.
    * \param[in] mu The gravitational parameter.
    * \param[out] equi The equinoctial orbital elements.
    * \param[in] I The posigrade (+1)/retrograde (-1) factor.
    * \return The true longitude \f$ L \f$ (rad).
    */
    inline Real cartesian_to_equinoctial(Cartesian const & cart, Real const mu, Equinoctial & equi,
      Factor const I = Factor::POSIGRADE)
    {
      Vector6 const x{Conversions::cartesian_to_equinoctial(cart.vector(), mu, static_cast<Real>(I))};
      equi = Equinoctial(x.head<5>());
      return x(5);
    }

    /**
    * Convert the equinoctial orbital elements to the cartesian state (position and velocity) vectors.
    * \param[in] equi The equinoctial orbital elements.
    * \param[in] L The true longitude \f$ L \f$.
    * \param[in] mu The gravitational parameter.
    * \param[out] cart The cartesian state (position and velocity) vectors.
    * \param[in] I The posigrade (+1)/retrograde (-1) factor.
    */
    inline void equinoctial_to_cartesian(Equinoctial const & equi, Real const L, Real const mu, Cartesian & cart,
      Factor const I = Factor::POSIGRADE)
    {
      Vector6 x;
      x << equi.vector(), L;
      cart = Cartesian(Conversions::equinoctial_to_cartesian<Real>(x, mu, static_cast<Real>(I)));
    }

    /**
    * Convert the keplerian orbital elements to the equinoctial orbital elements, with
    * \f$ p = a(1 - e^2) \f$, \f$ f = e\cos(\omega + I\Omega) \f$, \f$ g = e\sin(\omega + I\Omega) \f$,
    * \f$ h = \tan^I(i/2)\cos\Omega \f$, and \f$ k = \tan^I(i/2)\sin\Omega \f$.
    * \param[in] kepl The keplerian orbital elements.
    * \param[in] I The posigrade (+1)/retrograde (-1) factor.
    * \param[out] equi The equinoctial orbital elements.
    */
    inline void keplerian_to_equinoctial(Keplerian const & kepl, Factor const I, Equinoctial & equi)
    {
      Real const varpi{kepl.omega + static_cast<Real>(I)*kepl.Omega};
      Real const t{I == Factor::RETROGRADE ? 1.0/std::tan(kepl.i/2.0) : std::tan(kepl.i/2.0)};
      equi = Equinoctial(kepl.p(), kepl.e*std::cos(varpi), kepl.e*std::sin(varpi),
        t*std::cos(kepl.Omega), t*std::sin(kepl.Omega));
    }

    /**
    * Convert the equinoctial orbital elements to the keplerian orbital elements.
    * \param[in] equi The equinoctial orbital elements.
    * \param[out] kepl The keplerian orbital elements.
    * \param[in] I The posigrade (+1)/retrograde (-1) factor.
    */
    inline void equinoctial_to_keplerian(Equinoctial const & equi, Keplerian & kepl, Factor const I = Factor::POSIGRADE)
    {
      Real const t{2.0*std::atan(std::hypot(equi.h, equi.k))};
      Real const i{I == Factor::RETROGRADE ? PI - t : t};
      Real const Omega{std::atan2(equi.k, equi.h)};
      Real const omega{std::atan2(equi.g, equi.f) - static_cast<Real>(I)*Omega};
      kepl = Keplerian(equi.a(), equi.e(), i, AngleInRange(Omega), AngleInRange(omega));
    }

    /**
    * Convert the cartesian state (position and velocity) vectors to the quaternionic orbital elements.
    * \param[in] cart The cartesian state (position and velocity) vectors.
    * \param[in] mu The gravitational parameter.
    * \param[out] quat The quaternionic orbital elements.
    * \return The true longitude \f$ \theta \f$ in the ideal frame (rad).
    */
    inline Real cartesian_to_quaternionic(Cartesian const & cart, Real const mu, Quaternionic & quat)
    {
      Conversions::Vector8 const x{Conversions::cartesian_to_quaternionic(cart.vector(), mu)};
      quat = Quaternionic(x.head<7>());
      return x(7);
    }

    /**
    * Convert the quaternionic orbital elements to the cartesian state (position and velocity) vectors.
    * \param[in] quat The quaternionic orbital elements.
    * \param[in] theta The true longitude \f$ \theta \f$ in the ideal frame.
    * \param[in] mu The gravitational parameter.
    * \param[out] cart The cartesian state (position and velocity) vectors.
    */
    inline void quaternionic_to_cartesian(Quaternionic const & quat, Real const theta, Real const mu, Cartesian & cart)
    {
      Conversions::Vector8 x;
      x << quat.vector(), theta;
      cart = Cartesian(Conversions::quaternionic_to_cartesian<Real>(x, mu));
    }
  } // namespace OrbitalElements

} // namespace Astro

#endif // ASTRO_ORBITALELEMENTS_HH
