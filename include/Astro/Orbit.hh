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

#ifndef ASTRO_ORBIT_HH
#define ASTRO_ORBIT_HH

#include "Astro/OrbitalElements.hh"

namespace Astro
{

  /*\
   |    ___       _     _ _
   |   / _ \ _ __| |__ (_) |_
   |  | | | | '__| '_ \| | __|
   |  | |_| | |  | |_) | | |_
   |   \___/|_|  |_.__/|_|\__|
   |
  \*/

  /**
  * \brief Orbit class container.
  *
  * The Orbit class stores the osculating state of an object in space in all the supported
  * representations: Cartesian, Keplerian, (modified) equinoctial, and quaternionic. Setting the
  * state in one representation updates all the others (through the Cartesian state), together with
  * the corresponding fast angles: the true anomaly \f$ \nu \f$, the true longitude \f$ L \f$, and
  * the true longitude \f$ \theta \f$ in the ideal frame.
  *
  * The gravitational parameter \f$ \mu \f$ must be set before the state. The posigrade/retrograde
  * factor \f$ I \f$ (default posigrade) only affects the equinoctial elements.
  */
  class Orbit
  {
    using Cartesian    = OrbitalElements::Cartesian;
    using Keplerian    = OrbitalElements::Keplerian;
    using Equinoctial  = OrbitalElements::Equinoctial;
    using Quaternionic = OrbitalElements::Quaternionic;
    using Anomaly      = OrbitalElements::Anomaly;

  protected:
    Cartesian    m_cart;                      /**< Cartesian orbit parameters. */
    Keplerian    m_kepl;                      /**< Keplerian orbit parameters. */
    Equinoctial  m_equi;                      /**< Equinoctial orbit parameters. */
    Quaternionic m_quat;                      /**< Quaternionic orbit parameters. */
    Real         m_nu{QUIET_NAN};             /**< True anomaly \f$ \nu \f$ of the state. */
    Real         m_L{QUIET_NAN};              /**< True longitude \f$ L \f$ of the state. */
    Real         m_theta{QUIET_NAN};          /**< True longitude \f$ \theta \f$ in the ideal frame of the state. */
    Type         m_type{Type::UNDEFINED};     /**< Orbit type. */
    Factor       m_factor{Factor::POSIGRADE}; /**< Orbit posigrade (+1)/retrograde (-1) factor. */
    Real         m_mu{QUIET_NAN};             /**< Gravitational constant of the central body. */

  public:
    /**
    * Class constructor for the orbit object.
    */
    Orbit() {}

    /**
    * Enable the default orbit copy constructor.
    */
    Orbit(Orbit const &) = default;

    /**
    * Enable the default orbit move constructor.
    */
    Orbit(Orbit &&) = default;

    /**
    * Enable the default orbit assignment operator.
    */
    Orbit & operator=(const Orbit &) = default;

    /**
    * Enable the default orbit move assignment operator.
    */
    Orbit & operator=(Orbit &&) = default;

    /*\
     |   State setters and getters
    \*/

    /**
    * Get the cartesian orbital elements.
    * \return The cartesian orbital elements.
    */
    Cartesian const & cartesian() const {return this->m_cart;}

    /**
    * Set the cartesian state, and update all the other representations.
    * \param[in] t_cart The cartesian orbital elements.
    */
    void set_cartesian(Cartesian const & t_cart)
    {
      #define CMD "Astro::Orbit::set_cartesian(...): "

      this->sanity_check();
      ASTRO_ASSERT(t_cart.sanity_check(), CMD "invalid cartesian state.");
      this->m_cart  = t_cart;
      this->m_nu    = OrbitalElements::cartesian_to_keplerian(this->m_cart, this->m_mu, this->m_kepl);
      this->m_L     = OrbitalElements::cartesian_to_equinoctial(this->m_cart, this->m_mu, this->m_equi, this->m_factor);
      this->m_theta = OrbitalElements::cartesian_to_quaternionic(this->m_cart, this->m_mu, this->m_quat);
      this->set_type(this->m_kepl.e);

      #undef CMD
    }

    /**
    * Set the cartesian state, and update all the other representations.
    * \param[in] t_r The position vector \f$ \mathbf{r} \f$.
    * \param[in] t_v The velocity vector \f$ \mathbf{v} \f$.
    */
    void set_cartesian(Vector3 const & t_r, Vector3 const & t_v) {this->set_cartesian(Cartesian(t_r, t_v));}

    /**
    * Set the cartesian state, and update all the other representations.
    * \param[in] t_cart The vector of cartesian orbital elements \f$ [r_x, r_y, r_z, v_x, v_y, v_z]^\top \f$.
    */
    void set_cartesian(Vector6 const & t_cart) {this->set_cartesian(Cartesian(t_cart));}

    /**
    * Set the cartesian state, and update all the other representations.
    * \param[in] r_x Position vector \f$ x \f$-axis component.
    * \param[in] r_y Position vector \f$ y \f$-axis component.
    * \param[in] r_z Position vector \f$ z \f$-axis component.
    * \param[in] v_x Velocity vector \f$ x \f$-axis component.
    * \param[in] v_y Velocity vector \f$ y \f$-axis component.
    * \param[in] v_z Velocity vector \f$ z \f$-axis component.
    */
    void set_cartesian(Real r_x, Real r_y, Real r_z, Real v_x, Real v_y, Real v_z)
    {
      this->set_cartesian(Cartesian(r_x, r_y, r_z, v_x, v_y, v_z));
    }

    /**
    * Get the keplerian orbital elements.
    * \return The keplerian orbital elements.
    */
    Keplerian const & keplerian() const {return this->m_kepl;}

    /**
    * Set the keplerian state, and update all the other representations.
    * \param[in] t_kepl The keplerian orbital elements.
    * \param[in] nu The true anomaly \f$ \nu \f$.
    */
    void set_keplerian(Keplerian const & t_kepl, Real const nu)
    {
      #define CMD "Astro::Orbit::set_keplerian(...): "

      this->sanity_check();
      ASTRO_ASSERT(t_kepl.sanity_check(), CMD "invalid keplerian orbital elements.");
      Cartesian cart;
      OrbitalElements::keplerian_to_cartesian(t_kepl, nu, this->m_mu, cart);
      this->set_cartesian(cart);

      #undef CMD
    }

    /**
    * Set the keplerian state, and update all the other representations.
    * \param[in] t_kepl The vector of keplerian orbital elements \f$ [a, e, i, \Omega, \omega]^\top \f$.
    * \param[in] nu The true anomaly \f$ \nu \f$.
    */
    void set_keplerian(Vector5 const & t_kepl, Real const nu) {this->set_keplerian(Keplerian(t_kepl), nu);}

    /**
    * Set the keplerian state, and update all the other representations.
    * \param[in] t_a The semi-major axis \f$ a \f$.
    * \param[in] t_e The eccentricity \f$ e \f$.
    * \param[in] t_i The inclination \f$ i \f$.
    * \param[in] t_Omega The longitude of the ascending node \f$ \Omega \f$.
    * \param[in] t_omega The argument of periapsis \f$ \omega \f$.
    * \param[in] nu The true anomaly \f$ \nu \f$.
    */
    void set_keplerian(Real const t_a, Real const t_e, Real const t_i, Real const t_Omega,
      Real const t_omega, Real const nu)
    {
      this->set_keplerian(Keplerian(t_a, t_e, t_i, t_Omega, t_omega), nu);
    }

    /**
    * Get the equinoctial orbital elements.
    * \return The equinoctial orbital elements.
    */
    Equinoctial const & equinoctial() const {return this->m_equi;}

    /**
    * Set the equinoctial state, and update all the other representations.
    * \param[in] t_equi The equinoctial orbital elements.
    * \param[in] L The true longitude \f$ L \f$.
    */
    void set_equinoctial(Equinoctial const & t_equi, Real const L)
    {
      #define CMD "Astro::Orbit::set_equinoctial(...): "

      this->sanity_check();
      ASTRO_ASSERT(t_equi.sanity_check(), CMD "invalid equinoctial orbital elements.");
      Cartesian cart;
      OrbitalElements::equinoctial_to_cartesian(t_equi, L, this->m_mu, cart, this->m_factor);
      this->set_cartesian(cart);

      #undef CMD
    }

    /**
    * Set the equinoctial state, and update all the other representations.
    * \param[in] t_equi The vector of equinoctial orbit parameters \f$ [p, f, g, h, k]^\top \f$.
    * \param[in] L The true longitude \f$ L \f$.
    */
    void set_equinoctial(Vector5 const & t_equi, Real const L) {this->set_equinoctial(Equinoctial(t_equi), L);}

    /**
    * Set the equinoctial state, and update all the other representations.
    * \param[in] t_p The semi-latus rectum \f$ p \f$.
    * \param[in] t_f The \f$ x \f$-axis component of the eccentricity vector in the orbital frame.
    * \param[in] t_g The \f$ y \f$-axis component of the eccentricity vector in the orbital frame.
    * \param[in] t_h The \f$ x \f$-axis component of the node vector in the orbital frame.
    * \param[in] t_k The \f$ y \f$-axis component of the node vector in the orbital frame.
    * \param[in] L The true longitude \f$ L \f$.
    */
    void set_equinoctial(Real const t_p, Real const t_f, Real const t_g, Real const t_h, Real const t_k, Real const L)
    {
      this->set_equinoctial(Equinoctial(t_p, t_f, t_g, t_h, t_k), L);
    }

    /**
    * Get the quaternionic orbital elements.
    * \return The quaternionic orbital elements.
    */
    Quaternionic const & quaternionic() const {return this->m_quat;}

    /**
    * Set the quaternionic state, and update all the other representations.
    * \param[in] t_quat The quaternionic orbital elements.
    * \param[in] theta The true longitude \f$ \theta \f$ in the ideal frame.
    */
    void set_quaternionic(Quaternionic const & t_quat, Real const theta)
    {
      #define CMD "Astro::Orbit::set_quaternionic(...): "

      this->sanity_check();
      ASTRO_ASSERT(t_quat.sanity_check(), CMD "invalid quaternionic orbital elements.");
      Cartesian cart;
      OrbitalElements::quaternionic_to_cartesian(t_quat, theta, this->m_mu, cart);
      this->set_cartesian(cart);

      #undef CMD
    }

    /** \return The true anomaly \f$ \nu \f$ of the current state. */
    Real nu() const {return this->m_nu;}

    /** \return The true longitude \f$ L \f$ of the current state. */
    Real L() const {return this->m_L;}

    /** \return The true longitude \f$ \theta \f$ in the ideal frame of the current state. */
    Real theta() const {return this->m_theta;}

    /*\
     |   Orbit properties
    \*/

    /**
    * Get the type of the orbit.
    * \return The type of the orbit.
    */
    Type type() const {return this->m_type;}

    /**
    * Set the type of the orbit from its eccentricity.
    * \param[in] e The eccentricity of the orbit.
    */
    void set_type(Real const e)
    {
      #define CMD "Astro::Orbit::set_type(...): "

      ASTRO_ASSERT(std::isfinite(e) && e >= 0.0, CMD "invalid eccentricity detected: e = " << e);
      if (e < EPSILON_MEDIUM) {this->m_type = Type::CIRCULAR;}
      else if (e < 1.0 - EPSILON_MEDIUM) {this->m_type = Type::ELLIPTIC;}
      else if (e < 1.0 + EPSILON_MEDIUM) {this->m_type = Type::PARABOLIC;}
      else {this->m_type = Type::HYPERBOLIC;}

      #undef CMD
    }

    /**
    * Get the posigrade (+1)/retrograde (-1) factor \f$ I \f$.
    * \return The posigrade (+1)/retrograde (-1) factor \f$ I \f$.
    */
    Factor factor() const {return this->m_factor;}

    /**
    * Set the posigrade (+1)/retrograde (-1) factor \f$ I \f$ (call it before setting the state).
    * \param[in] t_factor The posigrade (+1)/retrograde (-1) factor \f$ I \f$.
    */
    void set_factor(Factor const t_factor)
    {
      ASTRO_ASSERT(t_factor != Factor::UNDEFINED, "Astro::Orbit::set_factor(...): undefined factor.");
      this->m_factor = t_factor;
    }

    /**
    * Get the gravitational constant of the central body.
    * \return The gravitational constant of the central body.
    */
    Real mu() const {return this->m_mu;}

    /**
    * Set the gravitational constant of the central body (call it before setting the state).
    * \param[in] t_mu The gravitational constant of the central body.
    */
    void set_mu(Real const t_mu)
    {
      ASTRO_ASSERT(t_mu > 0.0, "Astro::Orbit::set_mu(...): the gravitational constant must be positive.");
      this->m_mu = t_mu;
    }

    /**
    * Print the orbit information on a string.
    * \return The orbit information string.
    */
    std::string info() const {
      auto const type_name = [] (Type const t) {
        switch (t) {
          case Type::CIRCULAR:   return "circular";
          case Type::ELLIPTIC:   return "elliptic";
          case Type::PARABOLIC:  return "parabolic";
          case Type::HYPERBOLIC: return "hyperbolic";
          default:               return "undefined";
        }
      };
      std::ostringstream os;
      os <<
        "Cartesian orbit parameters:" << std::endl << this->m_cart.info() << std::endl <<
        "Keplerian orbit parameters:" << std::endl << this->m_kepl.info() <<
        "ν : true anomaly      = " << this->m_nu << " (rad)" << std::endl << std::endl <<
        "Equinoctial orbit parameters:" << std::endl << this->m_equi.info() <<
        "L : true longitude     = " << this->m_L << " (rad)" << std::endl << std::endl <<
        "Quaternionic orbit parameters:" << std::endl << this->m_quat.info() <<
        "θ : ideal longitude    = " << this->m_theta << " (rad)" << std::endl << std::endl <<
        "Orbit:" << std::endl <<
        "µ: grav. const. = " << this->m_mu << " (UA³/day²)" << std::endl <<
        "type            = " << type_name(this->m_type) << std::endl <<
        "factor          = " << (this->m_factor == Factor::RETROGRADE ? "retrograde" : "posigrade") << std::endl;
      return os.str();
    }

    /**
    * Print the orbit information on a stream.
    * \param[in,out] os Output stream.
    */
    void info(std::ostream & os) {os << this->info();}

    /**
    * Reset the orbit state (the gravitational constant and the factor are kept).
    */
    void reset() {
      this->m_cart.reset();
      this->m_kepl.reset();
      this->m_equi.reset();
      this->m_quat.reset();
      this->m_nu    = QUIET_NAN;
      this->m_L     = QUIET_NAN;
      this->m_theta = QUIET_NAN;
      this->m_type  = Type::UNDEFINED;
    }

    /**
    * Check if the orbit can accept a state, *i.e.*, if the gravitational constant is set.
    * \return True if the orbit can accept a state (throws an error otherwise).
    */
    bool sanity_check() const
    {
      ASTRO_ASSERT(std::isfinite(this->m_mu) && this->m_mu > 0.0,
        "Astro::Orbit::sanity_check(...): gravitational constant is not set.");
      return true;
    }

    /*\
     |   Reference frames
    \*/

    /**
    * Compute the perifocal frame of the orbit through the keplerian orbital elements.
    * \return The rotation matrix from the perifocal frame to the reference frame.
    */
    Rotation keplerian_to_reference() const
    {
      return Conversions::perifocal_frame<Real>(this->m_kepl.i, this->m_kepl.Omega, this->m_kepl.omega);
    }

    /**
    * Compute the equinoctial frame of the orbit through the equinoctial orbital elements.
    * \return The rotation matrix from the equinoctial frame to the reference frame.
    */
    Rotation equinoctial_to_reference() const
    {
      return Conversions::equinoctial_frame<Real>(this->m_equi.h, this->m_equi.k, static_cast<Real>(this->m_factor));
    }

    /**
    * Compute the ideal frame of the orbit through the quaternionic orbital elements.
    * \return The rotation matrix from the ideal frame to the reference frame.
    */
    Rotation quaternionic_to_reference() const {return this->m_quat.rotation();}

    /**
    * Compute the radial-transverse-normal (RTN) frame given the cartesian state.
    * \param[in] r The position vector \f$ \mathbf{r} \f$.
    * \param[in] v The velocity vector \f$ \mathbf{v} \f$.
    * \return The rotation matrix \f$ [\hat{\mathbf{r}}, \hat{\mathbf{t}}, \hat{\mathbf{n}}] \f$ from
    * the RTN frame to the reference frame.
    */
    Rotation cartesian_to_frenet_rtn(Vector3 const & r, Vector3 const & v) const
    {
      ASTRO_ASSERT(r.allFinite() && v.allFinite(),
        "Astro::Orbit::cartesian_to_frenet_rtn(...): invalid input vectors detected.");
      return Conversions::rtn_frame<Real>(r, v);
    }

    /**
    * Compute the radial-transverse-normal (RTN) frame through the equinoctial orbital elements, as
    * the equinoctial frame rotated by the true longitude \f$ L \f$ about its third axis.
    * \param[in] L The true longitude \f$ L \f$.
    * \return The rotation matrix from the RTN frame to the reference frame.
    */
    Rotation equinoctial_to_frenet_rtn(Real const L) const
    {
      return this->equinoctial_to_reference() * AngleAxis(L, Vector3::UnitZ()).toRotationMatrix();
    }

    /**
    * Transform a vector from the RTN frame to the reference frame given the cartesian state.
    * \param[in] r The position vector \f$ \mathbf{r} \f$.
    * \param[in] v The velocity vector \f$ \mathbf{v} \f$.
    * \param[in] vec The vector in the RTN frame.
    * \return The vector in the reference frame.
    */
    Vector3 cartesian_rtn_to_xyz(Vector3 const & r, Vector3 const & v, Vector3 const & vec) const
    {
      return this->cartesian_to_frenet_rtn(r, v) * vec;
    }

    /**
    * Transform a vector from the RTN frame to the reference frame through the equinoctial elements.
    * \param[in] L The true longitude \f$ L \f$.
    * \param[in] vec The vector in the RTN frame.
    * \return The vector in the reference frame.
    */
    Vector3 equinoctial_rtn_to_xyz(Real const L, Vector3 const & vec) const
    {
      return this->equinoctial_to_frenet_rtn(L) * vec;
    }

    /**
    * Transform a vector from the reference frame to the RTN frame given the cartesian state.
    * \param[in] r The position vector \f$ \mathbf{r} \f$.
    * \param[in] v The velocity vector \f$ \mathbf{v} \f$.
    * \param[in] vec The vector in the reference frame.
    * \return The vector in the RTN frame.
    */
    Vector3 cartesian_xyz_to_rtn(Vector3 const & r, Vector3 const & v, Vector3 const & vec) const
    {
      return this->cartesian_to_frenet_rtn(r, v).transpose() * vec;
    }

    /**
    * Transform a vector from the reference frame to the RTN frame through the equinoctial elements.
    * \param[in] L The true longitude \f$ L \f$.
    * \param[in] vec The vector in the reference frame.
    * \return The vector in the RTN frame.
    */
    Vector3 equinoctial_xyz_to_rtn(Real const L, Vector3 const & vec) const
    {
      return this->equinoctial_to_frenet_rtn(L).transpose() * vec;
    }

    /*\
     |   Invariants of the Keplerian motion
    \*/

    /**
    * Compute the angular momentum vector \f$ \mathbf{h} = \sqrt{\mu p}\,\hat{\mathbf{w}} \f$ from the
    * equinoctial elements.
    * \return The angular momentum vector.
    */
    Vector3 invariant_L() const
    {
      return std::sqrt(this->m_equi.p*this->m_mu) * this->equinoctial_to_reference().col(2);
    }

    /**
    * Compute the Laplace (eccentricity) vector \f$ \mathbf{A} = \mu(f\hat{\mathbf{f}} +
    * g\hat{\mathbf{g}}) \f$ from the equinoctial elements.
    * \return The Laplace vector.
    */
    Vector3 invariant_A() const
    {
      Rotation const R{this->equinoctial_to_reference()};
      return this->m_mu * (this->m_equi.f*R.col(0) + this->m_equi.g*R.col(1));
    }

    /**
    * Compute the specific orbital energy \f$ \mathcal{E} = \mu(f^2 + g^2 - 1)/(2p) = -\mu/(2a) \f$
    * from the equinoctial elements.
    * \return The orbital energy.
    */
    Real energy() const
    {
      return this->m_mu * (this->m_equi.f*this->m_equi.f + this->m_equi.g*this->m_equi.g - 1.0) / (2.0*this->m_equi.p);
    }

    /**
    * Compute the mean motion \f$ n = \sqrt{\mu/a^3} \f$ (elliptic orbits).
    * \return The mean motion.
    */
    Real mean_motion() const {return std::sqrt(this->m_mu/Power3(this->m_kepl.a));}

    /**
    * Compute the orbit period \f$ T = 2\pi/n \f$ (elliptic orbits).
    * \return The orbit period.
    */
    Real period() const
    {
      ASTRO_ASSERT(this->m_type == Type::ELLIPTIC || this->m_type == Type::CIRCULAR,
        "Astro::Orbit::period(...): the orbit period is defined only for elliptic and circular orbits.");
      return PIMUL2 / this->mean_motion();
    }

    /**
    * Compute the mean longitude \f$ \lambda(t) = \lambda_0 + n\,\Delta t \f$ of the unperturbed
    * (Keplerian) motion, where \f$ \lambda_0 \f$ is the mean longitude at the epoch.
    * \param[in] dt The time elapsed since the epoch \f$ \Delta t \f$.
    * \param[in] epoch_anom The anomalies at the epoch.
    * \return The mean longitude \f$ \lambda \in [0, 2\pi) \f$.
    */
    Real compute_lambda(Real const dt, Anomaly const & epoch_anom) const
    {
      ASTRO_ASSERT(this->m_type == Type::ELLIPTIC || this->m_type == Type::CIRCULAR,
        "Astro::Orbit::compute_lambda(...): the mean longitude is defined only for elliptic and circular orbits.");
      return AngleInRange(epoch_anom.lambda + this->mean_motion()*dt);
    }

  }; // class Orbit

} // namespace Astro

#endif // ASTRO_ORBIT_HH
