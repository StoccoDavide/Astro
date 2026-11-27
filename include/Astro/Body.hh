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

#ifndef ASTRO_BODY_HH
#define ASTRO_BODY_HH

#include "Astro/Orbit.hh"
#include "Astro/Dynamics.hh"

// Sandals library
#include <Sandals/RungeKutta.hh>
#include <Sandals/Solution.hh>
#include <Sandals/FiniteDifferences.hh>

namespace Astro
{

  /*\
   |   ____            _
   |  | __ )  ___   __| |_   _
   |  |  _ \ / _ \ / _` | | | |
   |  | |_) | (_) | (_| | |_| |
   |  |____/ \___/ \__,_|\__, |
   |                     |___/
  \*/

  /**
  * \brief Astronomical body class container.
  *
  * The astronomical body class container models a body in space: its name, mass, and size, its
  * osculating orbit, and the orbital anomalies at a reference epoch. The unperturbed (Keplerian)
  * motion is available in closed form at any time, while the perturbed motion (e.g., under thrust)
  * can be integrated numerically in any of the supported coordinates.
  *
  * \note The times passed to the methods are the times elapsed since the epoch.
  */
  class Body
  {
  public:
    using Anomaly = OrbitalElements::Anomaly;

    /**
    * Thrust law, *i.e.*, the thrust force in the RTN frame as a function of the time and of the
    * Cartesian state of the body.
    */
    using ThrustLaw = std::function<Vector3(Real const t, Vector6 const & cartesian)>;

  private:
    std::string m_name{"(undefined)"}; /**< Name of the astronomical body. */
    Real        m_epoch{0.0};          /**< Epoch of the orbital elements (in days). */
    Anomaly     m_epoch_anom;          /**< Orbital anomalies at the epoch. */
    Orbit       m_orbit;               /**< Orbit parameters of the astronomical body. */
    Real        m_radius{QUIET_NAN};   /**< Occupancy radius of the astronomical body (in AU). */
    Real        m_mass{QUIET_NAN};     /**< Mass of the astronomical body. */

  public:
    /**
    * Class constructor for the astronomical body object.
    */
    Body() {}

    /**
    * Class constructor for the astronomical body object.
    * \param[in] t_name The name of the astronomical body.
    * \param[in] t_mass The mass of the astronomical body.
    * \param[in] t_radius The radius of the astronomical body.
    */
    Body(std::string const & t_name, Real const t_mass, Real const t_radius = 0.0)
    {
      this->name(t_name);
      this->mass(t_mass);
      this->radius(t_radius);
    }

    /**
    * Enable the default astronomical body copy constructor.
    */
    Body(Body const &) = default;

    /**
    * Enable the default astronomical body move constructor.
    */
    Body(Body &&) = default;

    /**
    * Enable the default astronomical body assignment operator.
    */
    Body & operator=(const Body &) = default;

    /**
    * Enable the default astronomical body move assignment operator.
    */
    Body & operator=(Body &&) = default;

    /*\
     |   Properties
    \*/

    /**
    * Get the name of the astronomical body.
    * \return The name of the astronomical body.
    */
    std::string name() const {return this->m_name;}

    /**
    * Set the name of the astronomical body.
    * \param[in] t_name The name of the astronomical body.
    */
    void name(std::string const & t_name)
    {
      ASTRO_ASSERT(!t_name.empty(), "Astro::Body::name(...): name cannot be empty.");
      this->m_name = t_name;
    }

    /**
    * Get the mass of the astronomical body.
    * \return The mass of the astronomical body.
    */
    Real mass() const {return this->m_mass;}

    /**
    * Set the mass of the astronomical body.
    * \param[in] t_mass The mass of the astronomical body.
    */
    void mass(Real const t_mass)
    {
      ASTRO_ASSERT(t_mass > 0.0, "Astro::Body::mass(...): mass must be positive.");
      this->m_mass = t_mass;
    }

    /**
    * Get the radius of the astronomical body.
    * \return The radius of the astronomical body.
    */
    Real radius() const {return this->m_radius;}

    /**
    * Set the radius of the astronomical body.
    * \param[in] t_radius The radius of the astronomical body.
    */
    void radius(Real const t_radius)
    {
      ASTRO_ASSERT(t_radius >= 0.0, "Astro::Body::radius(...): radius must be non-negative.");
      this->m_radius = t_radius;
    }

    /*\
     |   Orbit and epoch
    \*/

    /**
    * Get the orbit of the astronomical body.
    * \return The orbit of the astronomical body.
    */
    Orbit const & orbit() const {return this->m_orbit;}

    /**
    * Get the orbit of the astronomical body, to modify it.
    * \return The orbit of the astronomical body.
    */
    Orbit & set_orbit() {return this->m_orbit;}

    /**
    * Get the epoch of the orbital elements (in days).
    * \return The epoch of the orbital elements (in days).
    */
    Real epoch() const {return this->m_epoch;}

    /**
    * Set the epoch of the orbital elements (in days).
    * \param[in] t_epoch The epoch of the orbital elements (in days).
    */
    void set_epoch(Real const t_epoch) {this->m_epoch = t_epoch;}

    /**
    * Get the orbital anomalies at the epoch.
    * \return The orbital anomalies at the epoch.
    */
    Anomaly const & epoch_anomaly() const {return this->m_epoch_anom;}

    /**
    * Get the orbital anomalies at the epoch, to modify them.
    * \return The orbital anomalies at the epoch.
    */
    Anomaly & set_epoch_anomaly() {return this->m_epoch_anom;}

    /**
    * Set the orbital anomalies at the epoch.
    * \param[in] t_epoch_anomaly The orbital anomalies at the epoch.
    */
    void set_epoch_anomaly(Anomaly const & t_epoch_anomaly)
    {
      ASTRO_ASSERT(t_epoch_anomaly.sanity_check(),
        "Astro::Body::set_epoch_anomaly(...): invalid orbital anomalies detected.");
      this->m_epoch_anom = t_epoch_anomaly;
    }

    /*\
     |   Unperturbed (Keplerian) motion
    \*/

    /**
    * Compute the anomalies of the unperturbed motion at a given time.
    * \param[in] t The time elapsed since the epoch.
    * \return The anomalies at time \f$ t \f$.
    */
    Anomaly anomaly(Real const t) const
    {
      Anomaly anom;
      anom.set_lambda(this->m_orbit.compute_lambda(t, this->m_epoch_anom), this->m_orbit.keplerian(),
        this->m_orbit.factor());
      return anom;
    }

    /**
    * Get the cartesian state of the stored orbit.
    * \return The cartesian state \f$ [\mathbf{r}; \mathbf{v}] \f$.
    */
    Vector6 cartesian_state() const
    {
      Vector6 const cart(this->m_orbit.cartesian().vector());
      ASTRO_ASSERT(cart.allFinite(), "Astro::Body::cartesian_state(...): invalid cartesian state detected.");
      return cart;
    }

    /**
    * Get the cartesian state of the unperturbed motion at a given time.
    * \param[in] t The time elapsed since the epoch.
    * \return The cartesian state \f$ [\mathbf{r}; \mathbf{v}] \f$.
    */
    Vector6 cartesian_state(Real const t) const
    {
      OrbitalElements::Cartesian cart;
      OrbitalElements::equinoctial_to_cartesian(this->m_orbit.equinoctial(), this->anomaly(t).L,
        this->m_orbit.mu(), cart, this->m_orbit.factor());
      return cart.vector();
    }

    /**
    * Get the cartesian position of the unperturbed motion at a given time.
    * \param[in] t The time elapsed since the epoch.
    * \return The position vector \f$ \mathbf{r} \f$.
    */
    Vector3 cartesian_position(Real const t) const {return this->cartesian_state(t).head<3>();}

    /**
    * Get the cartesian velocity of the unperturbed motion at a given time.
    * \param[in] t The time elapsed since the epoch.
    * \return The velocity vector \f$ \mathbf{v} \f$.
    */
    Vector3 cartesian_velocity(Real const t) const {return this->cartesian_state(t).tail<3>();}

    /**
    * Set the orbit from a cartesian state.
    * \param[in] cart The cartesian state \f$ [\mathbf{r}; \mathbf{v}] \f$.
    */
    void set_cartesian_state(Vector6 const & cart) {this->m_orbit.set_cartesian(cart);}

    /**
    * Get the keplerian state \f$ [a, e, i, \Omega, \omega, M]^\top \f$ of the unperturbed motion at
    * a given time.
    * \param[in] t The time elapsed since the epoch.
    * \return The keplerian state (with the mean anomaly).
    */
    Vector6 keplerian_state(Real const t) const
    {
      Vector6 kepl;
      kepl << this->m_orbit.keplerian().vector(), this->anomaly(t).M;
      ASTRO_ASSERT(kepl.allFinite(), "Astro::Body::keplerian_state(...): invalid keplerian state detected.");
      return kepl;
    }

    /**
    * Set the orbit from a keplerian state \f$ [a, e, i, \Omega, \omega, M]^\top \f$.
    * \param[in] state The keplerian state (with the mean anomaly).
    */
    void set_keplerian_state(Vector6 const & state)
    {
      Real const nu{OrbitalElements::E_to_nu(OrbitalElements::M_to_E(state(5), state(1)), state(1))};
      this->m_orbit.set_keplerian(Vector5(state.head<5>()), nu);
    }

    /**
    * Get the equinoctial state \f$ [p, f, g, h, k, L]^\top \f$ of the unperturbed motion at a given time.
    * \param[in] t The time elapsed since the epoch.
    * \return The equinoctial state.
    */
    Vector6 equinoctial_state(Real const t) const
    {
      Vector6 equi;
      equi << this->m_orbit.equinoctial().vector(), this->anomaly(t).L;
      ASTRO_ASSERT(equi.allFinite(), "Astro::Body::equinoctial_state(...): invalid equinoctial state detected.");
      return equi;
    }

    /**
    * Set the orbit from an equinoctial state \f$ [p, f, g, h, k, L]^\top \f$.
    * \param[in] state The equinoctial state.
    */
    void set_equinoctial_state(Vector6 const & state)
    {
      this->m_orbit.set_equinoctial(Vector5(state.head<5>()), state(5));
    }

    /*\
     |   Perturbed motion
    \*/

    /**
    * Compute the equations of motion in the given coordinates, under a thrust force given in the
    * RTN frame (see the Astro::Dynamics namespace).
    * \param[in] x The state in the given coordinates.
    * \param[in] thrust_rtn The thrust force in the RTN frame (divided by the mass of the body).
    * \return The time derivative of the state.
    * \tparam C The coordinates.
    */
    template <Coordinates C>
    Dynamics::State<C, Real> eom(Dynamics::State<C, Real> const & x, Vector3 const & thrust_rtn) const
    {
      return Dynamics::eom<C, Real>(x, Vector3(thrust_rtn/this->m_mass), this->m_orbit.mu());
    }

    /**
    * Compute the Cartesian equations of motion (see Dynamics::cartesian_eom()).
    * \param[in] x The cartesian state \f$ [\mathbf{r}; \mathbf{v}] \f$.
    * \param[in] thrust_rtn The thrust force in the RTN frame.
    * \return The time derivative of the state.
    */
    Vector6 cartesian_eom(Vector6 const & x, Vector3 const & thrust_rtn) const
    {
      return this->eom<Coordinates::CARTESIAN>(x, thrust_rtn);
    }

    /**
    * Compute the keplerian equations of motion (see Dynamics::keplerian_eom()).
    * \param[in] x The keplerian state \f$ [a, e, i, \Omega, \omega, M]^\top \f$.
    * \param[in] thrust_rtn The thrust force in the RTN frame.
    * \return The time derivative of the state.
    */
    Vector6 keplerian_eom(Vector6 const & x, Vector3 const & thrust_rtn) const
    {
      return this->eom<Coordinates::KEPLERIAN>(x, thrust_rtn);
    }

    /**
    * Compute the equinoctial equations of motion (see Dynamics::equinoctial_eom()).
    * \param[in] x The equinoctial state \f$ [p, f, g, h, k, L]^\top \f$.
    * \param[in] thrust_rtn The thrust force in the RTN frame.
    * \return The time derivative of the state.
    */
    Vector6 equinoctial_eom(Vector6 const & x, Vector3 const & thrust_rtn) const
    {
      return this->eom<Coordinates::EQUINOCTIAL>(x, thrust_rtn);
    }

    /**
    * Integrate the equations of motion with a Runge-Kutta method, and express the solution in the
    * requested output coordinates (the conversion goes through the Cartesian state). The body itself
    * is not modified.
    * \param[in] rk The Runge-Kutta integrator (its system is replaced by the equations of motion).
    * \param[in] t_mesh The time mesh for the integration.
    * \param[in] ics The initial state, in the integration coordinates.
    * \param[out] sol The solution, in the output coordinates.
    * \param[in] adaptive If true, use the adaptive step-size control of the integrator.
    * \param[in] thrust The thrust law (default: no thrust).
    * \return True if the integration succeeded, false otherwise.
    * \tparam IntCoords The coordinates in which the equations of motion are integrated.
    * \tparam OutCoords The coordinates of the solution.
    * \tparam S The number of stages of the Runge-Kutta method.
    */
    template <Coordinates IntCoords, Coordinates OutCoords = IntCoords, Integer S>
    bool integrate(
      Sandals::RungeKutta<Real, S, Dynamics::Traits<IntCoords>::SIZE, 0> & rk,
      VectorX const & t_mesh,
      Dynamics::State<IntCoords, Real> const & ics,
      Sandals::Solution<Real, Dynamics::Traits<OutCoords>::SIZE, 0> & sol,
      bool const adaptive = false,
      ThrustLaw const & thrust = nullptr
    ) const
    {
      constexpr Integer N{Dynamics::Traits<IntCoords>::SIZE};
      using VectorN = Dynamics::State<IntCoords, Real>;
      using MatrixN = Eigen::Matrix<Real, N, N>;
      Real const mu{this->m_orbit.mu()};

      auto const f = [this, mu, &thrust] (VectorN const & x, Real const t) -> VectorN {
        Vector3 const thrust_rtn{thrust ? thrust(t, Dynamics::to_cartesian<IntCoords, Real>(x, mu)) : ZEROS_VEC3};
        return this->eom<IntCoords>(x, thrust_rtn);
      };
      auto const Jf_x = [&f] (VectorN const & x, Real const t) -> MatrixN {
        return Sandals::finite_differences_jacobian<Real, N, N>([&f, t] (VectorN const & z) {return f(z, t);}, x);
      };
      rk.explicit_system(Dynamics::Traits<IntCoords>::name(), f, Jf_x);

      Sandals::Solution<Real, N, 0> sol_int;
      bool const ok{adaptive ? rk.adaptive_solve(t_mesh, ics, sol_int) : rk.solve(t_mesh, ics, sol_int)};

      // Express the solution in the output coordinates
      sol.resize(sol_int.size());
      sol.t = sol_int.t;
      for (Integer i{0}; i < sol_int.size(); ++i) {
        VectorN const x{sol_int.x.col(i)};
        if constexpr (IntCoords == OutCoords) {sol.x.col(i) = x;}
        else {sol.x.col(i) = Dynamics::from_cartesian<OutCoords>(Dynamics::to_cartesian<IntCoords, Real>(x, mu), mu);}
      }
      return ok;
    }

  }; // class Body

} // namespace Astro

#endif // ASTRO_BODY_HH
