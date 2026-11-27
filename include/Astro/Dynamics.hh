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

#ifndef ASTRO_DYNAMICS_HH
#define ASTRO_DYNAMICS_HH

#include "Astro/Conversions.hh"

namespace Astro
{

  /** Coordinates (state representation) of an orbit. */
  enum class Coordinates : Integer {CARTESIAN = 0, KEPLERIAN = 1, EQUINOCTIAL = 2, QUATERNIONIC = 3};

  /**
  * \brief Scalar-generic equations of motion of a body orbiting a point mass, perturbed by an
  * acceleration given in the radial-transverse-normal (RTN) frame.
  *
  * The perturbing acceleration \f$ \mathbf{a} = [a_r, a_t, a_n]^\top \f$ (e.g., the thrust divided
  * by the mass) is always expressed in the RTN frame of the current state (see
  * Conversions::rtn_frame()). The states are ordered as in the Astro::Conversions namespace, except
  * for the Keplerian elements, which use the mean anomaly \f$ M \f$ instead of the true anomaly.
  * All the functions are templated on the scalar type \c T and free of data-dependent branches, so
  * that they can be differentiated exactly by an automatic differentiation tool.
  */
  namespace Dynamics
  {

    using Conversions::Vector8T;

    /**
    * \brief Properties of the orbit coordinates.
    * \tparam C The coordinates.
    */
    template <Coordinates C>
    struct Traits
    {
      /** The number of states. */
      static constexpr Integer SIZE{C == Coordinates::QUATERNIONIC ? 8 : 6};
      /** The number of invariants of the states (the unit norm of the quaternion). */
      static constexpr Integer INVARIANTS{C == Coordinates::QUATERNIONIC ? 1 : 0};
      /** The index of the fast angle (true/mean anomaly or longitude), or -1 if there is none. */
      static constexpr Integer ANGLE{C == Coordinates::CARTESIAN ? -1 : SIZE - 1};
      /** \return The name of the coordinates. */
      static constexpr char const * name()
      {
        if constexpr (C == Coordinates::CARTESIAN) {return "Cartesian";}
        else if constexpr (C == Coordinates::KEPLERIAN) {return "Keplerian";}
        else if constexpr (C == Coordinates::EQUINOCTIAL) {return "Equinoctial";}
        else {return "Quaternionic";}
      }
    };

    /**
    * Compute the Cartesian equations of motion \f$ \dot{\mathbf{r}} = \mathbf{v} \f$,
    * \f$ \dot{\mathbf{v}} = -\mu\mathbf{r}/r^3 + \mathbf{R}_{RTN}\mathbf{a} \f$.
    * \param[in] x The Cartesian state \f$ [\mathbf{r}; \mathbf{v}] \f$.
    * \param[in] a The perturbing acceleration in the RTN frame.
    * \param[in] mu The gravitational parameter \f$ \mu \f$.
    * \return The time derivative of the state.
    * \tparam T The scalar type.
    */
    template <typename T>
    Vector6T<T> cartesian_eom(Vector6T<T> const & x, Vector3T<T> const & a, Real const mu)
    {
      using std::sqrt;
      Vector3T<T> const r{x.template head<3>()}, v{x.template tail<3>()};
      T const r_norm{sqrt(r.dot(r))};
      Vector6T<T> x_dot;
      x_dot << v, -mu/(r_norm*r_norm*r_norm)*r + Conversions::rtn_frame<T>(r, v)*a;
      return x_dot;
    }

    /**
    * Compute the Gauss variational equations of the Keplerian elements
    * \f$ [a, e, i, \Omega, \omega, M]^\top \f$ (with the mean anomaly \f$ M \f$).
    * \warning The equations are singular for circular (\f$ e = 0 \f$) and equatorial (\f$ i = 0, \pi
    * \f$) orbits: prefer the equinoctial or the quaternionic elements in these cases.
    * \note Refer to R. H. Battin, *"An Introduction to the Mathematics and Methods of
    * Astrodynamics"*, AIAA Education Series, 1999, Section 10.3.
    * \param[in] x The Keplerian state.
    * \param[in] a The perturbing acceleration in the RTN frame.
    * \param[in] mu The gravitational parameter \f$ \mu \f$.
    * \return The time derivative of the state.
    * \tparam T The scalar type.
    */
    template <typename T>
    Vector6T<T> keplerian_eom(Vector6T<T> const & x, Vector3T<T> const & a, Real const mu)
    {
      using std::sin; using std::cos; using std::sqrt;
      T const & sma{x(0)}; T const & e{x(1)}; T const & i{x(2)}; T const & omega{x(4)}; T const & M{x(5)};

      T const eta{sqrt(1.0 - e*e)};                // sqrt(1 - e^2)
      T const p{sma*eta*eta};                      // semi-latus rectum
      T const h{sqrt(mu*p)};                       // angular momentum
      T const n{sqrt(mu/(sma*sma*sma))};           // mean motion
      T const E{Conversions::mean_to_eccentric_anomaly<T>(M, e)};
      T const nu{Conversions::eccentric_to_true_anomaly<T>(E, e)};
      T const c_nu{cos(nu)}, s_nu{sin(nu)};
      T const r{p/(1.0 + e*c_nu)};
      T const u{omega + nu};                       // argument of latitude
      T const s_u{sin(u)}, c_u{cos(u)}, s_i{sin(i)};
      T const & a_r{a(0)}; T const & a_t{a(1)}; T const & a_n{a(2)};

      T const Omega_dot{r*s_u*a_n/(h*s_i)};
      Vector6T<T> x_dot;
      x_dot <<
        /* da/dt */ 2.0*sma*sma/h*(e*s_nu*a_r + p/r*a_t),
        /* de/dt */ (p*s_nu*a_r + ((p + r)*c_nu + r*e)*a_t)/h,
        /* di/dt */ r*c_u*a_n/h,
        /* dΩ/dt */ Omega_dot,
        /* dω/dt */ (-p*c_nu*a_r + (p + r)*s_nu*a_t)/(h*e) - cos(i)*Omega_dot,
        /* dM/dt */ n + eta/(h*e)*((p*c_nu - 2.0*e*r)*a_r - (p + r)*s_nu*a_t);
      return x_dot;
    }

    /**
    * Compute the Gauss variational equations of the (posigrade) modified equinoctial elements
    * \f$ [p, f, g, h, k, L]^\top \f$, with \f$ w = 1 + f\cos L + g\sin L \f$, \f$ s^2 = 1 + h^2 +
    * k^2 \f$, and \f$ \chi = h\sin L - k\cos L \f$:
    * \f[
    * \begin{array}{ll}
    * \dot{p} = 2\sqrt{p/\mu}\,(p/w)\,a_t, &
    * \dot{f} = \sqrt{p/\mu}\left(a_r\sin L + ((w + 1)\cos L + f)a_t/w - g\chi a_n/w\right), \\
    * \dot{h} = \sqrt{p/\mu}\,s^2\cos L\,a_n/(2w), &
    * \dot{g} = \sqrt{p/\mu}\left(-a_r\cos L + ((w + 1)\sin L + g)a_t/w + f\chi a_n/w\right), \\
    * \dot{k} = \sqrt{p/\mu}\,s^2\sin L\,a_n/(2w), &
    * \dot{L} = \sqrt{\mu p}\,(w/p)^2 + \sqrt{p/\mu}\,\chi a_n/w \text{.}
    * \end{array}
    * \f]
    * \warning The equations are singular for \f$ i = \pi \f$.
    * \note Refer to M. J. H. Walker, B. Ireland, and J. Owens, *"A set of modified equinoctial orbit
    * elements"*, Celestial Mechanics, Vol. 36, 1985 (and its 1986 erratum).
    * \param[in] x The equinoctial state.
    * \param[in] a The perturbing acceleration in the RTN frame.
    * \param[in] mu The gravitational parameter \f$ \mu \f$.
    * \return The time derivative of the state.
    * \tparam T The scalar type.
    */
    template <typename T>
    Vector6T<T> equinoctial_eom(Vector6T<T> const & x, Vector3T<T> const & a, Real const mu)
    {
      using std::sin; using std::cos; using std::sqrt;
      T const & p{x(0)}; T const & f{x(1)}; T const & g{x(2)}; T const & h{x(3)}; T const & k{x(4)}; T const & L{x(5)};
      T const & a_r{a(0)}; T const & a_t{a(1)}; T const & a_n{a(2)};

      T const s_L{sin(L)}, c_L{cos(L)};
      T const w{1.0 + f*c_L + g*s_L};
      T const s2{1.0 + h*h + k*k};
      T const chi{h*s_L - k*c_L};
      T const q{sqrt(p/mu)};

      Vector6T<T> x_dot;
      x_dot <<
        /* dp/dt */ 2.0*q*p/w*a_t,
        /* df/dt */ q*(a_r*s_L + ((w + 1.0)*c_L + f)*a_t/w - g*chi*a_n/w),
        /* dg/dt */ q*(-a_r*c_L + ((w + 1.0)*s_L + g)*a_t/w + f*chi*a_n/w),
        /* dh/dt */ q*s2*c_L*a_n/(2.0*w),
        /* dk/dt */ q*s2*s_L*a_n/(2.0*w),
        /* dL/dt */ sqrt(mu*p)*(w/p)*(w/p) + q*chi*a_n/w;
      return x_dot;
    }

    /**
    * Compute the equations of motion of the quaternionic elements \f$ [p, f, g, \mathbf{q},
    * \theta]^\top \f$ (see Astro::Conversions). The in-plane elements obey the planar equinoctial
    * equations (in the ideal frame the out-of-plane acceleration produces no twist), while the ideal
    * frame rotates about the radial direction \f$ \hat{\mathbf{r}}_I = [\cos\theta, \sin\theta, 0]^\top
    * \f$ with angular velocity \f$ \boldsymbol{\omega}_I = (r a_n/h)\,\hat{\mathbf{r}}_I \f$:
    * \f[
    * \begin{array}{ll}
    * \dot{p} = 2\sqrt{p/\mu}\,(p/w)\,a_t, &
    * \dot{\mathbf{q}} = \frac{1}{2}\,\mathbf{q} \otimes [0; \boldsymbol{\omega}_I], \\
    * \dot{f} = \sqrt{p/\mu}\left(a_r\sin\theta + ((w + 1)\cos\theta + f)a_t/w\right), &
    * \dot{\theta} = \sqrt{\mu p}\,(w/p)^2, \\
    * \dot{g} = \sqrt{p/\mu}\left(-a_r\cos\theta + ((w + 1)\sin\theta + g)a_t/w\right), &
    * \end{array}
    * \f]
    * with \f$ w = 1 + f\cos\theta + g\sin\theta \f$, \f$ r = p/w \f$, and \f$ h = \sqrt{\mu p} \f$.
    * The equations are nonsingular for any inclination and eccentricity \f$ e < 1 \f$, and they
    * preserve the norm of the quaternion.
    * \param[in] x The quaternionic state.
    * \param[in] a The perturbing acceleration in the RTN frame.
    * \param[in] mu The gravitational parameter \f$ \mu \f$.
    * \return The time derivative of the state.
    * \tparam T The scalar type.
    */
    template <typename T>
    Vector8T<T> quaternionic_eom(Vector8T<T> const & x, Vector3T<T> const & a, Real const mu)
    {
      using std::sin; using std::cos; using std::sqrt;
      T const & p{x(0)}; T const & f{x(1)}; T const & g{x(2)}; T const & theta{x(7)};
      T const & q0{x(3)}; T const & q1{x(4)}; T const & q2{x(5)}; T const & q3{x(6)};
      T const & a_r{a(0)}; T const & a_t{a(1)}; T const & a_n{a(2)};

      T const s_t{sin(theta)}, c_t{cos(theta)};
      T const w{1.0 + f*c_t + g*s_t};
      T const q{sqrt(p/mu)};

      // Angular velocity of the ideal frame, in the ideal frame: (r a_n / h) [cos(theta), sin(theta), 0]
      T const omega{q/w*a_n}; // r/h = (p/w)/sqrt(mu p) = sqrt(p/mu)/w
      T const w1{omega*c_t}, w2{omega*s_t};

      Vector8T<T> x_dot;
      x_dot <<
        /* dp/dt  */ 2.0*q*p/w*a_t,
        /* df/dt  */ q*(a_r*s_t + ((w + 1.0)*c_t + f)*a_t/w),
        /* dg/dt  */ q*(-a_r*c_t + ((w + 1.0)*s_t + g)*a_t/w),
        /* dq0/dt */ -0.5*(q1*w1 + q2*w2),
        /* dq1/dt */  0.5*(q0*w1 - q3*w2),
        /* dq2/dt */  0.5*(q0*w2 + q3*w1),
        /* dq3/dt */  0.5*(q1*w2 - q2*w1),
        /* dθ/dt  */ sqrt(mu*p)*(w/p)*(w/p);
      return x_dot;
    }

    /*\
     |   ____  _                 _       _
     |  |  _ \(_)___ _ __   __ _| |_ ___| |__
     |  | | | | / __| '_ \ / _` | __/ __| '_ \
     |  | |_| | \__ \ |_) | (_| | || (__| | | |
     |  |____/|_|___/ .__/ \__,_|\__\___|_| |_|
     |              |_|
    \*/

    /** State vector of the coordinates C, with scalar type T. */
    template <Coordinates C, typename T> using State = VectorT<T, Traits<C>::SIZE>;

    /** Invariants vector of the coordinates C, with scalar type T. */
    template <Coordinates C, typename T> using Invariants = VectorT<T, Traits<C>::INVARIANTS>;

    /**
    * Compute the equations of motion in the given coordinates.
    * \param[in] x The state.
    * \param[in] a The perturbing acceleration in the RTN frame.
    * \param[in] mu The gravitational parameter \f$ \mu \f$.
    * \return The time derivative of the state.
    * \tparam C The coordinates.
    * \tparam T The scalar type.
    */
    template <Coordinates C, typename T>
    State<C, T> eom(State<C, T> const & x, Vector3T<T> const & a, Real const mu)
    {
      if constexpr (C == Coordinates::CARTESIAN) {return cartesian_eom<T>(x, a, mu);}
      else if constexpr (C == Coordinates::KEPLERIAN) {return keplerian_eom<T>(x, a, mu);}
      else if constexpr (C == Coordinates::EQUINOCTIAL) {return equinoctial_eom<T>(x, a, mu);}
      else {return quaternionic_eom<T>(x, a, mu);}
    }

    /**
    * Convert a state in the given coordinates to the Cartesian state.
    * \param[in] x The state.
    * \param[in] mu The gravitational parameter \f$ \mu \f$.
    * \return The Cartesian state \f$ [\mathbf{r}; \mathbf{v}] \f$.
    * \tparam C The coordinates.
    * \tparam T The scalar type.
    */
    template <Coordinates C, typename T>
    Vector6T<T> to_cartesian(State<C, T> const & x, Real const mu)
    {
      if constexpr (C == Coordinates::CARTESIAN) {return x;}
      else if constexpr (C == Coordinates::KEPLERIAN) {
        Vector6T<T> kepl{x};
        kepl(5) = Conversions::eccentric_to_true_anomaly<T>(Conversions::mean_to_eccentric_anomaly<T>(x(5), x(1)), x(1));
        return Conversions::keplerian_to_cartesian<T>(kepl, mu);
      }
      else if constexpr (C == Coordinates::EQUINOCTIAL) {return Conversions::equinoctial_to_cartesian<T>(x, mu);}
      else {return Conversions::quaternionic_to_cartesian<T>(x, mu);}
    }

    /**
    * Convert a Cartesian state to the given coordinates (the equinoctial elements are posigrade).
    * \param[in] cart The Cartesian state \f$ [\mathbf{r}; \mathbf{v}] \f$.
    * \param[in] mu The gravitational parameter \f$ \mu \f$.
    * \return The state in the given coordinates.
    * \tparam C The coordinates.
    */
    template <Coordinates C>
    State<C, Real> from_cartesian(Vector6 const & cart, Real const mu)
    {
      if constexpr (C == Coordinates::CARTESIAN) {return cart;}
      else if constexpr (C == Coordinates::KEPLERIAN) {
        Vector6 kepl{Conversions::cartesian_to_keplerian(cart, mu)};
        Real const E{Conversions::true_to_eccentric_anomaly<Real>(kepl(5), kepl(1))};
        kepl(5) = AngleInRange(Conversions::eccentric_to_mean_anomaly<Real>(E, kepl(1)));
        return kepl;
      }
      else if constexpr (C == Coordinates::EQUINOCTIAL) {return Conversions::cartesian_to_equinoctial(cart, mu);}
      else {return Conversions::cartesian_to_quaternionic(cart, mu);}
    }

    /**
    * Evaluate the invariants of the state in the given coordinates, *i.e.*, \f$ \|\mathbf{q}\|^2 - 1
    * \f$ for the quaternionic elements (none for the other coordinates).
    * \param[in] x The state.
    * \return The invariants (zero on the admissible states).
    * \tparam C The coordinates.
    * \tparam T The scalar type.
    */
    template <Coordinates C, typename T>
    Invariants<C, T> invariants(State<C, T> const & x)
    {
      Invariants<C, T> h;
      if constexpr (C == Coordinates::QUATERNIONIC) {h(0) = x.template segment<4>(3).squaredNorm() - 1.0;}
      return h;
    }

  } // namespace Dynamics

} // namespace Astro

#endif // ASTRO_DYNAMICS_HH
