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

#ifndef ASTRO_FORMATION_HH
#define ASTRO_FORMATION_HH

#include "Astro/Dynamics.hh"

// Sandals library: optimal control of DAEs with automatic (CppAD) derivatives
#include <Sandals/OptimalControlAD.hh>

namespace Astro
{

  /**
  * \brief Satellite formations as differential-algebraic systems, and their optimal control.
  *
  * A formation of \f$ K \f$ satellites orbits a point mass. Each satellite is described in any of
  * the supported coordinates (Cartesian, equinoctial, or quaternionic elements), while the geometry
  * of the formation is imposed in Cartesian coordinates. The models never write the equations in
  * closed form: they evaluate the residual \f$ \mathbf{F}(\mathbf{x}, \mathbf{x}', \mathbf{u}, t) \f$
  * by composing the scalar-generic conversions and equations of motion of the Astro::Conversions and
  * Astro::Dynamics namespaces, and the residual is recorded by CppAD (through
  * Sandals::OptimalControlProblemAD), which provides its exact first and second derivatives.
  *
  * See the page \ref formation "Formation flying as a DAE" for the mathematical formulation.
  */
  namespace Formation
  {

    /*\
     |   ____  _
     |  / ___|| |__   __ _ _ __   ___  ___
     |  \___ \| '_ \ / _` | '_ \ / _ \/ __|
     |   ___) | | | | (_| | |_) |  __/\__ \
     |  |____/|_| |_|\__,_| .__/ \___||___/
     |                    |_|
    \*/

    /** Offsets of the satellites from the formation center, in the reference (LVLH) frame. */
    using Offsets = std::vector<Vector3>;

    /** Plane of a planar formation, spanned by two axes of the reference (RTN) frame. */
    enum class Plane : Integer {
      ALONG_CROSS  = 0, /**< Along-track (T) and cross-track (N) plane. */
      RADIAL_ALONG = 1, /**< Radial (R) and along-track (T) plane. */
      RADIAL_CROSS = 2  /**< Radial (R) and cross-track (N) plane. */
    };

    /**
    * Map planar coordinates \f$ (\xi, \eta) \f$ to the reference frame.
    * \param[in] plane The plane of the formation.
    * \param[in] xi The coordinate along the first axis of the plane.
    * \param[in] eta The coordinate along the second axis of the plane.
    * \return The offset in the reference frame.
    */
    inline Vector3 in_plane(Plane const plane, Real const xi, Real const eta)
    {
      switch (plane) {
        case Plane::ALONG_CROSS:  return Vector3(0.0, xi, eta);
        case Plane::RADIAL_ALONG: return Vector3(xi, eta, 0.0);
        default:                  return Vector3(xi, 0.0, eta);
      }
    }

    /**
    * Offsets of an in-line formation ("string of pearls") of \f$ K \f$ equally spaced satellites
    * along a direction of the reference frame, centered on the formation center.
    * \param[in] K The number of satellites.
    * \param[in] spacing The distance between consecutive satellites.
    * \param[in] direction The direction of the line (default along-track).
    * \return The offsets of the satellites.
    */
    inline Offsets in_line(Integer const K, Real const spacing, Vector3 const & direction = Vector3::UnitY())
    {
      Offsets offsets;
      for (Integer i{0}; i < K; ++i) {offsets.push_back((i - 0.5*(K - 1))*spacing*direction.normalized());}
      return offsets;
    }

    /**
    * Offsets of a rhombus formation of four satellites, with the vertices on the axes of the plane:
    * the diagonals are \f$ 2s\cos(\alpha/2) \f$ (first axis) and \f$ 2s\sin(\alpha/2) \f$ (second
    * axis), where \f$ s \f$ is the side and \f$ \alpha \f$ the angle at the vertices on the first axis.
    * \param[in] side The side of the rhombus \f$ s \f$.
    * \param[in] angle The interior angle \f$ \alpha \in (0, \pi) \f$ at the vertices on the first axis.
    * \param[in] plane The plane of the formation.
    * \return The offsets of the satellites (counterclockwise in the plane).
    */
    inline Offsets rhombus(Real const side, Real const angle, Plane const plane = Plane::ALONG_CROSS)
    {
      ASTRO_ASSERT(side > 0.0 && angle > 0.0 && angle < PI, "Astro::Formation::rhombus(...): invalid geometry.");
      Real const a{side*std::cos(angle/2.0)}, b{side*std::sin(angle/2.0)};
      return {in_plane(plane, a, 0.0), in_plane(plane, 0.0, b), in_plane(plane, -a, 0.0), in_plane(plane, 0.0, -b)};
    }

    /**
    * Offsets of a square formation of four satellites (a rhombus with right angles, rotated so that
    * its sides are parallel to the axes of the plane).
    * \param[in] side The side of the square.
    * \param[in] plane The plane of the formation.
    * \return The offsets of the satellites (counterclockwise in the plane).
    */
    inline Offsets square(Real const side, Plane const plane = Plane::ALONG_CROSS)
    {
      Real const h{side/2.0};
      return {in_plane(plane, h, -h), in_plane(plane, h, h), in_plane(plane, -h, h), in_plane(plane, -h, -h)};
    }

    /*\
     |   ____       __                                  ___       _     _ _
     |  |  _ \ ___ / _| ___ _ __ ___ _ __   ___ ___    / _ \ _ __| |__ (_) |_
     |  | |_) / _ \ |_ / _ \ '__/ _ \ '_ \ / __/ _ \  | | | | '__| '_ \| | __|
     |  |  _ <  __/  _|  __/ | |  __/ | | | (_|  __/  | |_| | |  | |_) | | |_
     |  |_| \_\___|_|  \___|_|  \___|_| |_|\___\___|   \___/|_|  |_.__/|_|\__|
     |
    \*/

    /**
    * \brief Circular reference orbit, whose rotating (LVLH) frame orients the formation.
    *
    * The reference frame at time \f$ t \f$ is \f$ \mathbf{R}(t) = \mathbf{R}_3(\Omega)\mathbf{R}_1(i)
    * \mathbf{R}_3(u_0 + nt) \f$, with columns \f$ [\hat{\mathbf{r}}, \hat{\mathbf{t}},
    * \hat{\mathbf{n}}] \f$ (radial, along-track, cross-track), and mean motion
    * \f$ n = \sqrt{\mu/a^3} \f$. Its time derivative is \f$ \dot{\mathbf{R}} = n[\hat{\mathbf{t}},
    * -\hat{\mathbf{r}}, \mathbf{0}] \f$.
    */
    struct ReferenceOrbit
    {
      Real mu{1.0};          /**< Gravitational parameter \f$ \mu \f$. */
      Real radius{1.0};      /**< Radius \f$ a \f$ of the circular orbit. */
      Real inclination{0.0}; /**< Inclination \f$ i \f$. */
      Real raan{0.0};        /**< Right ascension of the ascending node \f$ \Omega \f$. */
      Real latitude{0.0};    /**< Argument of latitude \f$ u_0 \f$ at \f$ t = 0 \f$. */

      /** \return The mean motion \f$ n = \sqrt{\mu/a^3} \f$. */
      Real mean_motion() const {return std::sqrt(this->mu/Power3(this->radius));}

      /**
      * \param[in] t The time.
      * \return The rotation matrix \f$ \mathbf{R}(t) \f$ from the reference frame to the inertial frame.
      * \tparam T The scalar type.
      */
      template <typename T>
      Matrix3T<T> frame(T const & t) const
      {
        return Conversions::perifocal_frame<T>(T(this->inclination), T(this->raan), this->latitude + this->mean_motion()*t);
      }

      /**
      * \param[in] t The time.
      * \return The time derivative \f$ \dot{\mathbf{R}}(t) \f$ of the reference frame.
      * \tparam T The scalar type.
      */
      template <typename T>
      Matrix3T<T> frame_rate(T const & t) const
      {
        Matrix3T<T> const R{this->frame<T>(t)};
        Matrix3T<T> R_dot;
        R_dot << R.col(1), -R.col(0), Vector3T<T>::Zero();
        return this->mean_motion()*R_dot;
      }

      /**
      * \param[in] t The time.
      * \return The Cartesian state \f$ [\mathbf{r}; \mathbf{v}] \f$ on the reference orbit.
      */
      Vector6 cartesian(Real const t) const
      {
        Rotation const R{this->frame<Real>(t)};
        Vector6 cart;
        cart << this->radius*R.col(0), this->radius*this->mean_motion()*R.col(1);
        return cart;
      }

      /**
      * Compute the Cartesian state of a point at a fixed offset \f$ \boldsymbol{\rho} \f$ from the
      * reference orbit in the rotating frame: \f$ \mathbf{r} = \mathbf{r}_{\text{ref}} +
      * \mathbf{R}\boldsymbol{\rho} \f$, \f$ \mathbf{v} = \mathbf{v}_{\text{ref}} + \dot{\mathbf{R}}
      * \boldsymbol{\rho} \f$.
      * \param[in] t The time.
      * \param[in] offset The offset \f$ \boldsymbol{\rho} \f$ in the reference frame.
      * \return The Cartesian state.
      */
      Vector6 cartesian(Real const t, Vector3 const & offset) const
      {
        Vector6 cart{this->cartesian(t)};
        cart.head<3>() += this->frame<Real>(t)*offset;
        cart.tail<3>() += this->frame_rate<Real>(t)*offset;
        return cart;
      }
    };

    /*\
     |   __  __           _      _
     |  |  \/  | ___   __| | ___| |
     |  | |\/| |/ _ \ / _` |/ _ \ |
     |  | |  | | (_) | (_| |  __/ |
     |  |_|  |_|\___/ \__,_|\___|_|
     |
    \*/

    /**
    * \brief Model of \f$ K \f$ satellites, each one described in the coordinates \c C.
    *
    * The states of the satellites are stacked, \f$ \mathbf{x} = [\mathbf{x}_1; \ldots;
    * \mathbf{x}_K] \f$ (the stack may be followed by other variables, which are ignored). The
    * satellites are controlled by thrust accelerations in their own RTN frames.
    * \tparam C The coordinates of the satellites.
    * \tparam K The number of satellites.
    */
    template <Coordinates C, Integer K>
    class Model
    {
      static_assert(K >= 2, "Astro::Formation::Model: a formation needs at least two satellites.");
      static_assert(C != Coordinates::KEPLERIAN,
        "Astro::Formation::Model: the Keplerian elements are singular for circular orbits, use the "
        "equinoctial or the quaternionic elements instead.");

    public:
      static constexpr Coordinates COORDINATES{C};                          /**< Coordinates of the satellites. */
      static constexpr Integer SATELLITES{K};                               /**< Number of satellites. */
      static constexpr Integer SIZE{Dynamics::Traits<C>::SIZE};             /**< States of one satellite. */
      static constexpr Integer INVARIANTS{Dynamics::Traits<C>::INVARIANTS}; /**< Invariants of one satellite. */
      static constexpr Integer STATES{K*SIZE};                              /**< States of all the satellites. */

    private:
      Real m_mu;                         /**< Gravitational parameter \f$ \mu \f$. */
      Eigen::Vector<Real, K> m_masses;   /**< Masses of the satellites (they weight the constraint forces). */

    public:
      /**
      * Class constructor.
      * \param[in] t_mu The gravitational parameter \f$ \mu \f$.
      * \param[in] t_masses The masses of the satellites (default unitary).
      */
      explicit Model(Real const t_mu, Eigen::Vector<Real, K> const & t_masses = Eigen::Vector<Real, K>::Ones())
        : m_mu(t_mu), m_masses(t_masses)
      {
        ASTRO_ASSERT(t_mu > 0.0 && (t_masses.array() > 0.0).all(),
          "Astro::Formation::Model: the gravitational parameter and the masses must be positive.");
      }

      /** \return The gravitational parameter \f$ \mu \f$. */
      Real mu() const {return this->m_mu;}

      /** \param[in] i The satellite index. \return The mass of the satellite. */
      Real mass(Integer const i) const {return this->m_masses(i);}

      /**
      * \param[in] x The stacked states (possibly followed by other variables).
      * \param[in] i The satellite index.
      * \return The state of the satellite \f$ i \f$.
      * \tparam T The scalar type.
      */
      template <typename T, typename Vector>
      Dynamics::State<C, T> satellite(Vector const & x, Integer const i) const
      {
        return x.template segment<SIZE>(i*SIZE);
      }

      /**
      * \param[in] x The stacked states (possibly followed by other variables).
      * \param[in] i The satellite index.
      * \return The Cartesian state \f$ [\mathbf{r}_i; \mathbf{v}_i] \f$ of the satellite \f$ i \f$.
      * \tparam T The scalar type.
      */
      template <typename T, typename Vector>
      Vector6T<T> cartesian(Vector const & x, Integer const i) const
      {
        return Dynamics::to_cartesian<C, T>(this->satellite<T>(x, i), this->m_mu);
      }

      /**
      * Residual of the equations of motion of the satellites, \f$ \mathbf{x}_i' - \mathbf{f}(
      * \mathbf{x}_i, \mathbf{u}_i + \mathbf{R}_{RTN,i}^\top\mathbf{c}_i) \f$, where \f$ \mathbf{u}_i
      * \f$ is the thrust acceleration (RTN frame) and \f$ \mathbf{c}_i \f$ an additional acceleration
      * in the inertial frame (e.g., a constraint force divided by the mass).
      * \param[in] x The stacked states.
      * \param[in] x_dot The stacked states derivatives.
      * \param[in] u The stacked thrust accelerations in the RTN frames (\f$ 3K \f$).
      * \param[in] c The stacked inertial accelerations (\f$ 3K \f$).
      * \return The residual (\f$ KN_s \f$).
      * \tparam T The scalar type.
      */
      template <typename T, typename VectorX, typename VectorXDot, typename VectorU, typename VectorC>
      VectorT<T, STATES> residual(VectorX const & x, VectorXDot const & x_dot, VectorU const & u, VectorC const & c) const
      {
        VectorT<T, STATES> F;
        for (Integer i{0}; i < K; ++i) {
          Dynamics::State<C, T> const x_i{this->satellite<T>(x, i)};
          Vector6T<T> const cart{Dynamics::to_cartesian<C, T>(x_i, this->m_mu)};
          Matrix3T<T> const rtn{Conversions::rtn_frame<T>(cart.template head<3>(), cart.template tail<3>())};
          Vector3T<T> const a_i{u.template segment<3>(3*i) + rtn.transpose()*c.template segment<3>(3*i)};
          F.template segment<SIZE>(i*SIZE) = x_dot.template segment<SIZE>(i*SIZE) - Dynamics::eom<C, T>(x_i, a_i, this->m_mu);
        }
        return F;
      }

      /**
      * \param[in] x The stacked states.
      * \return The invariants of the satellites states (the quaternion norms), \f$ K n_h \f$.
      * \tparam T The scalar type.
      */
      template <typename T, typename Vector>
      VectorT<T, K*INVARIANTS> invariants(Vector const & x) const
      {
        VectorT<T, K*INVARIANTS> h;
        for (Integer i{0}; i < K; ++i) {
          h.template segment<INVARIANTS>(i*INVARIANTS) = Dynamics::invariants<C, T>(this->satellite<T>(x, i));
        }
        return h;
      }

      /**
      * Stack the states of the satellites from their Cartesian states.
      * \param[in] cart The Cartesian states of the satellites.
      * \return The stacked states.
      */
      VectorT<Real, STATES> states(std::vector<Vector6> const & cart) const
      {
        ASTRO_ASSERT(static_cast<Integer>(cart.size()) == K, "Astro::Formation::Model::states(...): wrong size.");
        VectorT<Real, STATES> x;
        for (Integer i{0}; i < K; ++i) {x.template segment<SIZE>(i*SIZE) = Dynamics::from_cartesian<C>(cart[i], this->m_mu);}
        return x;
      }

      /**
      * Typical magnitudes of the states of a satellite on an orbit of the given radius (for scaling).
      * \param[in] radius The radius of the orbit.
      * \return The magnitudes of the stacked states.
      */
      VectorT<Real, STATES> nominal(Real const radius) const
      {
        Dynamics::State<C, Real> one;
        if constexpr (C == Coordinates::CARTESIAN) {
          one << Vector3::Constant(radius), Vector3::Constant(std::sqrt(this->m_mu/radius));
        } else {
          one.setOnes();
          one(0) = radius; // semi-latus rectum (the other elements are of order one)
        }
        return one.replicate(K, 1);
      }
    };

    /*\
     |   _  __                _
     |  | |/ /___  ___ _ __ (_)_ __   __ _
     |  | ' // _ \/ _ \ '_ \| | '_ \ / _` |
     |  | . \  __/  __/ |_) | | | | | (_| |
     |  |_|\_\___|\___| .__/|_|_| |_|\__, |
     |                |_|            |___/
    \*/

    /** Orientation of the formation with respect to the rotating frame of the reference orbit. */
    enum class Orientation
    {
      FIXED, /**< The formation keeps the orientation of the rotating frame. */
      FREE   /**< The formation may rotate: its attitude is a state, its angular acceleration a control. */
    };

    /** Sizes of the formation-keeping problem. */
    template <Coordinates C, Integer K, Integer Index, Orientation O>
    struct KeepingSizes
    {
      static_assert(Index == 2 || Index == 3, "Astro::Formation::Keeping: the index must be 2 or 3.");
      static constexpr bool FREE{O == Orientation::FREE};                 /**< The formation may rotate. */
      static constexpr Integer SATELLITE_STATES{Model<C, K>::STATES};    /**< States of the satellites. */
      static constexpr Integer ATTITUDE_STATES{FREE ? 7 : 0};            /**< Quaternion and angular velocity of the formation. */
      static constexpr Integer CONSTRAINTS{3*(K - 1)};                   /**< Formation constraints (and multipliers). */
      static constexpr Integer N{SATELLITE_STATES + ATTITUDE_STATES + CONSTRAINTS}; /**< States of the DAE. */
      static constexpr Integer U{FREE ? 6 : 3};                          /**< Controls (common and angular accelerations). */
      static constexpr Integer M{K*Model<C, K>::INVARIANTS + (FREE ? 1 : 0) + (Index == 2 ? CONSTRAINTS : 0)}; /**< Invariants. */
      static constexpr Integer NB{N};                                    /**< Boundary conditions (initial states). */
    };

    /**
    * \brief Formation keeping as an optimal control problem of a DAE with Lagrange multipliers.
    *
    * The formation keeps a rigid geometry in the rotating frame \f$ \mathbf{R}(t) \f$ of a circular
    * reference orbit, *i.e.*, the holonomic constraints (in Cartesian coordinates)
    * \f[ \mathbf{g}_j(\mathbf{x}, t) = \mathbf{R}(t)^\top(\mathbf{r}_j - \mathbf{r}_0) -
    * (\boldsymbol{\rho}_j - \boldsymbol{\rho}_0) = \mathbf{0}, \quad j = 1, \ldots, K-1 \text{,} \f]
    * where \f$ \mathbf{r}_i = \mathbf{r}_i(\mathbf{x}_i) \f$ is the position of the satellite
    * \f$ i \f$, computed from its coordinates, and \f$ \boldsymbol{\rho}_i \f$ its offset in the
    * formation (see in_line(), square(), rhombus()). The constraints are enforced by the forces
    * \f$ \mathbf{G}^\top\boldsymbol{\lambda} \f$, with \f$ \mathbf{G} = \partial\mathbf{g}/\partial
    * \mathbf{r} \f$ and the Lagrange multipliers \f$ \boldsymbol{\lambda} \f$ (algebraic states),
    * *i.e.*, \f$ \mathbf{c}_j = \mathbf{R}\boldsymbol{\lambda}_j/m_j \f$ and \f$ \mathbf{c}_0 =
    * -\mathbf{R}\sum_j\boldsymbol{\lambda}_j/m_0 \f$.
    *
    * These internal accelerations (\f$ \sum_i m_i\mathbf{c}_i = \mathbf{0} \f$) span \f$ 3(K-1) \f$
    * of the \f$ 3K \f$ thrust components: once the relative positions are fixed, they are not free
    * but determined by the DAE. The remaining three components move the formation as a whole, and they
    * are the controls: the common acceleration \f$ \mathbf{u} \f$, in the rotating frame. The thrust
    * acceleration of each satellite is then
    * \f[ \mathbf{T}_i = \mathbf{R}\mathbf{u} + \mathbf{c}_i \text{,} \f]
    * and any distribution of thrust among the satellites is represented by exactly one pair
    * \f$ (\mathbf{u}, \boldsymbol{\lambda}) \f$. The DAE is
    * \f[
    * \mathbf{F}(\mathbf{x}, \mathbf{x}', \mathbf{u}, t) = \begin{bmatrix}
    * \mathbf{x}_i' - \mathbf{f}_i(\mathbf{x}_i, \mathbf{R}_{RTN,i}^\top\mathbf{T}_i) \\
    * \mathbf{g}(\mathbf{x}, t) \text{ (index 3) or } \dot{\mathbf{g}}(\mathbf{x}, t) \text{ (index 2)}
    * \end{bmatrix} = \mathbf{0}
    * \f]
    * has index 3, or index 2 when the constraints are differentiated once, in which case
    * \f$ \mathbf{g} \f$ becomes an invariant of the system (as the quaternion norms, if any). The
    * cost is the physical thrust effort, weighted by the masses,
    * \f[ J = \frac{1}{2}\int\sum_i m_i\|\mathbf{T}_i\|^2\,dt = \frac{1}{2}\int\Big(M\|\mathbf{u}\|^2 +
    * \sum_i m_i\|\mathbf{c}_i\|^2\Big)dt, \quad M = \sum_i m_i \text{,} \f]
    * which splits because the constraint forces are internal. The optimizer chooses how the formation
    * moves as a whole (its center of mass is not constrained), and this fixes the thrust needed to
    * hold its shape.
    *
    * The states are \f$ \mathbf{x} = [\mathbf{x}_1; \ldots; \mathbf{x}_K; \boldsymbol{\lambda}] \f$,
    * and the initial states are fixed (the initial multipliers are a gauge of the Runge-Kutta
    * transcriptions, fixed to zero).
    *
    * With Orientation::FREE the formation may also rotate rigidly with respect to the rotating frame:
    * the constraints are written in the formation frame \f$ \mathbf{A} = \mathbf{R}(t)\mathbf{Q}(
    * \mathbf{q}) \f$, where the unit quaternion \f$ \mathbf{q} \f$ and the angular velocity
    * \f$ \boldsymbol{\omega} \f$ (formation frame) are states, \f$ \mathbf{q}' = \frac{1}{2}\mathbf{q}
    * \otimes [0; \boldsymbol{\omega}] \f$, and the angular acceleration \f$ \boldsymbol{\omega}' =
    * \boldsymbol{\alpha} \f$ is a further control. The states become \f$ [\mathbf{x}_1; \ldots;
    * \mathbf{x}_K; \mathbf{q}; \boldsymbol{\omega}; \boldsymbol{\lambda}] \f$, the controls
    * \f$ [\mathbf{u}; \boldsymbol{\alpha}] \f$, and \f$ \|\mathbf{q}\|^2 - 1 \f$ is an invariant. The
    * cost is still the thrust effort: the optimizer turns the formation towards the orientations
    * that are cheaper to hold, as long as the turn itself pays off.
    *
    * \warning With orbital elements, the index-3 formulation is not in Hessenberg form: the elements
    * are osculating, \f$ (\partial\mathbf{r}/\partial\mathbf{x})(\partial\mathbf{f}/\partial
    * \mathbf{a}) = \mathbf{0} \f$, so the multipliers do not enter the stage equations of the
    * positions at first order, and the Runge-Kutta stage Jacobian is numerically singular. Use the
    * index-2 formulation (the default) with the orbital elements; the index-3 one is well posed in
    * Cartesian coordinates.
    * \tparam C The coordinates of the satellites.
    * \tparam K The number of satellites.
    * \tparam Index The differentiation index of the DAE (2, the default, or 3).
    * \tparam O The orientation of the formation (fixed, the default, or free).
    */
    template <Coordinates C, Integer K, Integer Index = 2, Orientation O = Orientation::FIXED>
    class Keeping : public Sandals::OptimalControlProblemAD<Keeping<C, K, Index, O>, KeepingSizes<C, K, Index, O>::N,
      KeepingSizes<C, K, Index, O>::U, KeepingSizes<C, K, Index, O>::M, KeepingSizes<C, K, Index, O>::NB>
    {
    public:
      using Sizes = KeepingSizes<C, K, Index, O>;
      using Base  = Sandals::OptimalControlProblemAD<Keeping<C, K, Index, O>, Sizes::N, Sizes::U, Sizes::M, Sizes::NB>;
      template <typename T> using StateVector     = typename Base::template StateVector<T>;
      template <typename T> using ControlVector   = typename Base::template ControlVector<T>;
      template <typename T> using InvariantVector = typename Base::template InvariantVector<T>;
      template <typename T> using BoundaryVector  = typename Base::template BoundaryVector<T>;
      using VectorF = typename Base::VectorF;
      using VectorU = typename Base::VectorU;

      static constexpr bool    FREE{Sizes::FREE};                          /**< The formation may rotate. */
      static constexpr Integer SATELLITE_STATES{Sizes::SATELLITE_STATES}; /**< States of the satellites (they come first). */
      static constexpr Integer ATTITUDE{SATELLITE_STATES};                /**< Index of the formation attitude (if free). */
      static constexpr Integer ATTITUDE_STATES{Sizes::ATTITUDE_STATES};   /**< Quaternion and angular velocity (if free). */
      static constexpr Integer MULTIPLIERS{ATTITUDE + ATTITUDE_STATES};   /**< Index of the first multiplier. */
      static constexpr Integer CONSTRAINTS{Sizes::CONSTRAINTS};           /**< Number of formation constraints. */

    private:
      Model<C, K>    m_model;     /**< The satellites. */
      ReferenceOrbit m_reference; /**< The reference orbit orienting the formation. */
      Offsets        m_offsets;   /**< Offsets of the satellites in the reference frame. */
      VectorF        m_x_ini;     /**< Initial states. */

    public:
      /**
      * Class constructor. The formation starts on the reference orbit, with the satellites at their
      * offsets and at rest in the rotating frame (a consistent initial state).
      * \param[in] t_model The satellites.
      * \param[in] t_reference The reference orbit orienting the formation.
      * \param[in] t_offsets The offsets of the satellites in the reference frame.
      * \param[in] t_t_end The final time (the initial time is zero).
      */
      Keeping(Model<C, K> const & t_model, ReferenceOrbit const & t_reference, Offsets const & t_offsets, Real const t_t_end)
        : Base(std::string("FormationKeeping") + Dynamics::Traits<C>::name() + "Index" + std::to_string(Index) +
            (FREE ? "FreeOrientation" : ""), 0.0, t_t_end),
          m_model(t_model), m_reference(t_reference), m_offsets(t_offsets)
      {
        ASTRO_ASSERT(static_cast<Integer>(t_offsets.size()) == K, "Astro::Formation::Keeping: wrong number of offsets.");
        ASTRO_ASSERT(std::abs(t_model.mu() - t_reference.mu) < EPSILON_HIGH*t_model.mu(),
          "Astro::Formation::Keeping: the model and the reference orbit have different gravitational parameters.");
        std::vector<Vector6> cart;
        for (Vector3 const & offset : t_offsets) {cart.push_back(t_reference.cartesian(0.0, offset));}
        this->m_x_ini = this->rigid(this->m_model.states(cart));

        // Scaling: the multipliers and the accelerations are of the order of the gravity gradient
        // across the formation, the angular velocity of the order of the mean motion
        Real const size{this->size()}, n{t_reference.mean_motion()};
        VectorF x_nominal;
        x_nominal.template head<SATELLITE_STATES>() = this->m_model.nominal(t_reference.radius);
        x_nominal.template tail<CONSTRAINTS>().setConstant(n*n*size);
        VectorU u_nominal{VectorU::Constant(n*n*size)};
        if constexpr (FREE) {
          x_nominal.template segment<7>(ATTITUDE) << 1.0, 1.0, 1.0, 1.0, n, n, n;
          u_nominal.template tail<3>().setConstant(n*n);
        }
        this->nominal(x_nominal, u_nominal);
      }

      /** \return The satellites model. */
      Model<C, K> const & model() const {return this->m_model;}

      /** \return The reference orbit. */
      ReferenceOrbit const & reference() const {return this->m_reference;}

      /** \return The offsets of the satellites in the reference frame. */
      Offsets const & offsets() const {return this->m_offsets;}

      /** \return The (consistent) initial states. */
      VectorF const & x_ini() const {return this->m_x_ini;}

      /**
      * Stack the states of the satellites with the attitude of a formation aligned with the rotating
      * frame (if free) and zero multipliers.
      * \param[in] satellites The stacked states of the satellites.
      * \return The states.
      */
      VectorF rigid(VectorT<Real, SATELLITE_STATES> const & satellites) const
      {
        VectorF x{VectorF::Zero()};
        x.template head<SATELLITE_STATES>() = satellites;
        if constexpr (FREE) {x(ATTITUDE) = 1.0;} // identity quaternion, at rest
        return x;
      }

      /** \return The size of the formation (largest offset from the center). */
      Real size() const
      {
        Real size{0.0};
        for (Vector3 const & offset : this->m_offsets) {size = std::max(size, offset.norm());}
        return size;
      }

      /**
      * Compute the states of the formation moving rigidly with the reference frame, *i.e.*, the
      * satellites at their offsets and at rest in the rotating frame, the formation aligned with the
      * rotating frame (if its orientation is free), and zero multipliers. The
      * states satisfy the formation constraints (but not exactly the dynamics), so they are a good
      * initial guess for the transcriptions. The fast angles are unwrapped (continuous in time).
      * \param[in] t The time.
      * \return The states.
      */
      VectorF rigid_motion(Real const t) const
      {
        std::vector<Vector6> cart;
        for (Vector3 const & offset : this->m_offsets) {cart.push_back(this->m_reference.cartesian(t, offset));}
        VectorF x{this->rigid(this->m_model.states(cart))};
        constexpr Integer ANGLE{Dynamics::Traits<C>::ANGLE};
        if constexpr (ANGLE >= 0) {
          Real const advance{this->m_reference.mean_motion()*t};
          for (Integer i{0}; i < K; ++i) {
            Integer const k{i*Model<C, K>::SIZE + ANGLE};
            Real const expected{this->m_x_ini(k) + advance};
            x(k) = expected + AngleDifference(x(k), expected);
          }
        }
        return x;
      }

      /*\
       |  Formation geometry
      \*/

      /**
      * Compute the formation frame \f$ \mathbf{A} = \mathbf{R}(t)\mathbf{Q}(\mathbf{q}) \f$, *i.e.*,
      * the rotating frame of the reference orbit, turned by the attitude of the formation (if free).
      * \param[in] x The states.
      * \param[in] t The time.
      * \return The formation frame.
      * \tparam T The scalar type.
      */
      template <typename T>
      Matrix3T<T> formation_frame(StateVector<T> const & x, T const & t) const
      {
        Matrix3T<T> const R{this->m_reference.template frame<T>(t)};
        if constexpr (FREE) {return R*Conversions::quaternion_to_rotation<T>(x.template segment<4>(ATTITUDE));}
        else {return R;}
      }

      /**
      * Compute the time derivative of the formation frame, \f$ \dot{\mathbf{A}} = \dot{\mathbf{R}}
      * \mathbf{Q} + \mathbf{R}\mathbf{Q}[\boldsymbol{\omega}]_\times \f$.
      * \param[in] x The states.
      * \param[in] t The time.
      * \return The formation frame derivative.
      * \tparam T The scalar type.
      */
      template <typename T>
      Matrix3T<T> formation_frame_rate(StateVector<T> const & x, T const & t) const
      {
        Matrix3T<T> const R_dot{this->m_reference.template frame_rate<T>(t)};
        if constexpr (FREE) {
          Matrix3T<T> const Q{Conversions::quaternion_to_rotation<T>(x.template segment<4>(ATTITUDE))};
          Vector3T<T> const w{x.template segment<3>(ATTITUDE + 4)};
          Matrix3T<T> w_hat;
          w_hat << T(0.0), -w(2), w(1),
                   w(2), T(0.0), -w(0),
                   -w(1), w(0), T(0.0);
          return R_dot*Q + this->m_reference.template frame<T>(t)*Q*w_hat;
        } else {
          return R_dot;
        }
      }

      /**
      * Evaluate the attitude kinematics of the formation, \f$ [\mathbf{q}'; \boldsymbol{\omega}'] =
      * [\frac{1}{2}\mathbf{q} \otimes [0; \boldsymbol{\omega}]; \boldsymbol{\alpha}] \f$ (only with a
      * free orientation).
      * \param[in] x The states.
      * \param[in] u The controls.
      * \return The derivatives of the quaternion and of the angular velocity.
      * \tparam T The scalar type.
      */
      template <typename T>
      VectorT<T, 7> attitude_rate(StateVector<T> const & x, ControlVector<T> const & u) const
      {
        static_assert(FREE, "Astro::Formation::Keeping::attitude_rate(...): the orientation is fixed.");
        VectorT<T, 4> const q{x.template segment<4>(ATTITUDE)};
        Vector3T<T> const w{x.template segment<3>(ATTITUDE + 4)};
        VectorT<T, 7> rate;
        rate << -0.5*(q(1)*w(0) + q(2)*w(1) + q(3)*w(2)),
                 0.5*(q(0)*w(0) + q(2)*w(2) - q(3)*w(1)),
                 0.5*(q(0)*w(1) + q(3)*w(0) - q(1)*w(2)),
                 0.5*(q(0)*w(2) + q(1)*w(1) - q(2)*w(0)),
                 u.template tail<3>();
        return rate;
      }

      /**
      * Evaluate the formation constraints \f$ \mathbf{g}(\mathbf{x}, t) = \mathbf{A}^\top(\mathbf{r}_j -
      * \mathbf{r}_0) - (\boldsymbol{\rho}_j - \boldsymbol{\rho}_0) \f$ (positions).
      * \param[in] x The states.
      * \param[in] t The time.
      * \return The constraints (\f$ 3(K-1) \f$).
      * \tparam T The scalar type.
      */
      template <typename T>
      VectorT<T, CONSTRAINTS> constraints(StateVector<T> const & x, T const & t) const
      {
        Matrix3T<T> const R{this->formation_frame<T>(x, t)};
        Vector3T<T> const r_0{this->m_model.template cartesian<T>(x, 0).template head<3>()};
        VectorT<T, CONSTRAINTS> g;
        for (Integer j{1}; j < K; ++j) {
          Vector3T<T> const r_j{this->m_model.template cartesian<T>(x, j).template head<3>()};
          g.template segment<3>(3*(j - 1)) = R.transpose()*(r_j - r_0) - (this->m_offsets[j] - this->m_offsets[0]).template cast<T>();
        }
        return g;
      }

      /**
      * Evaluate the time derivative of the formation constraints \f$ \dot{\mathbf{g}} = \dot{\mathbf{A}}^\top
      * (\mathbf{r}_j - \mathbf{r}_0) + \mathbf{A}^\top(\mathbf{v}_j - \mathbf{v}_0) \f$ (velocities).
      * \param[in] x The states.
      * \param[in] t The time.
      * \return The constraints derivatives (\f$ 3(K-1) \f$).
      * \tparam T The scalar type.
      */
      template <typename T>
      VectorT<T, CONSTRAINTS> constraints_rate(StateVector<T> const & x, T const & t) const
      {
        Matrix3T<T> const R{this->formation_frame<T>(x, t)};
        Matrix3T<T> const R_dot{this->formation_frame_rate<T>(x, t)};
        Vector6T<T> const c_0{this->m_model.template cartesian<T>(x, 0)};
        VectorT<T, CONSTRAINTS> g_dot;
        for (Integer j{1}; j < K; ++j) {
          Vector6T<T> const d{this->m_model.template cartesian<T>(x, j) - c_0};
          g_dot.template segment<3>(3*(j - 1)) = R_dot.transpose()*d.template head<3>() + R.transpose()*d.template tail<3>();
        }
        return g_dot;
      }

      /**
      * Evaluate the constraint accelerations \f$ \mathbf{c}_i \f$ (inertial frame) of the multipliers,
      * \f$ \mathbf{c}_j = \mathbf{A}\boldsymbol{\lambda}_j/m_j \f$, \f$ \mathbf{c}_0 = -\mathbf{A}\sum_j
      * \boldsymbol{\lambda}_j/m_0 \f$.
      * \param[in] x The states.
      * \param[in] t The time.
      * \return The stacked constraint accelerations (\f$ 3K \f$).
      * \tparam T The scalar type.
      */
      template <typename T>
      VectorT<T, 3*K> constraint_accelerations(StateVector<T> const & x, T const & t) const
      {
        Matrix3T<T> const R{this->formation_frame<T>(x, t)};
        VectorT<T, 3*K> c;
        Vector3T<T> sum{Vector3T<T>::Zero()};
        for (Integer j{1}; j < K; ++j) {
          Vector3T<T> const lambda_j{x.template segment<3>(MULTIPLIERS + 3*(j - 1))};
          c.template segment<3>(3*j) = R*lambda_j/this->m_model.mass(j);
          sum += lambda_j;
        }
        c.template segment<3>(0) = -R*sum/this->m_model.mass(0);
        return c;
      }

      /**
      * Evaluate the thrust accelerations \f$ \mathbf{T}_i = \mathbf{R}\mathbf{u} + \mathbf{c}_i \f$
      * (inertial frame) of the satellites: the common acceleration plus the constraint accelerations.
      * \param[in] x The states.
      * \param[in] u The controls (the first three are the common acceleration in the rotating frame).
      * \param[in] t The time.
      * \return The stacked thrust accelerations (\f$ 3K \f$).
      * \tparam T The scalar type.
      */
      template <typename T>
      VectorT<T, 3*K> thrust_accelerations(StateVector<T> const & x, ControlVector<T> const & u, T const & t) const
      {
        Vector3T<T> const common{this->m_reference.template frame<T>(t)*u.template head<3>()};
        VectorT<T, 3*K> thrust{this->constraint_accelerations<T>(x, t)};
        for (Integer i{0}; i < K; ++i) {thrust.template segment<3>(3*i) += common;}
        return thrust;
      }

      /*\
       |  DAE and optimal control problem (recorded by CppAD)
      \*/

      /**
      * Evaluate the residual of the DAE \f$ \mathbf{F}(\mathbf{x}, \mathbf{x}', \mathbf{u}, t) \f$.
      * \param[in] x The states.
      * \param[in] x_dot The states derivatives.
      * \param[in] u The controls (common acceleration in the rotating frame, and angular acceleration
      * of the formation if its orientation is free).
      * \param[in] t The time.
      * \return The residual.
      * \tparam T The scalar type.
      */
      template <typename T>
      StateVector<T> dae(StateVector<T> const & x, StateVector<T> const & x_dot, ControlVector<T> const & u, T const & t) const
      {
        StateVector<T> F;
        F.template head<SATELLITE_STATES>() = this->m_model.template residual<T>(x, x_dot,
          VectorT<T, 3*K>::Zero(), this->thrust_accelerations<T>(x, u, t));
        if constexpr (FREE) {
          F.template segment<7>(ATTITUDE) = x_dot.template segment<7>(ATTITUDE) - this->attitude_rate<T>(x, u);
        }
        if constexpr (Index == 3) {F.template tail<CONSTRAINTS>() = this->constraints<T>(x, t);}
        else {F.template tail<CONSTRAINTS>() = this->constraints_rate<T>(x, t);}
        return F;
      }

      /**
      * Evaluate the invariants: the quaternion norms of the satellites and of the formation attitude
      * (if free) and, for index 2, the formation constraints.
      * \param[in] x The states.
      * \param[in] t The time.
      * \return The invariants.
      * \tparam T The scalar type.
      */
      template <typename T>
      InvariantVector<T> invariants(StateVector<T> const & x, T const & t) const
      {
        constexpr Integer MQ{K*Model<C, K>::INVARIANTS};
        InvariantVector<T> h;
        if constexpr (MQ > 0) {h.template head<MQ>() = this->m_model.template invariants<T>(x);}
        if constexpr (FREE) {h(MQ) = x.template segment<4>(ATTITUDE).squaredNorm() - 1.0;}
        if constexpr (Index == 2) {h.template tail<CONSTRAINTS>() = this->constraints<T>(x, t);}
        return h;
      }

      /**
      * Evaluate the running cost \f$ \frac{1}{2}\sum_i m_i\|\mathbf{T}_i\|^2 \f$ (thrust effort).
      * \param[in] x The states.
      * \param[in] u The controls.
      * \param[in] t The time.
      * \return The running cost.
      * \tparam T The scalar type.
      */
      template <typename T>
      T running_cost(StateVector<T> const & x, ControlVector<T> const & u, T const & t) const
      {
        VectorT<T, 3*K> const thrust{this->thrust_accelerations<T>(x, u, t)};
        T cost{0.0};
        for (Integer i{0}; i < K; ++i) {cost += this->m_model.mass(i)*thrust.template segment<3>(3*i).squaredNorm();}
        return 0.5*cost;
      }

      /**
      * Evaluate the boundary conditions \f$ \mathbf{x}(0) - \mathbf{x}_0 = \mathbf{0} \f$.
      * \param[in] x_ini The initial states.
      * \return The boundary conditions.
      * \tparam T The scalar type.
      */
      template <typename T>
      BoundaryVector<T> boundary(StateVector<T> const & x_ini, StateVector<T> const &) const
      {
        return x_ini - this->m_x_ini.template cast<T>();
      }

      /**
      * Evaluate the residual of the DAE with real numbers (the value of the DAE at a given time,
      * states, states derivatives, and controls).
      * \param[in] x The states.
      * \param[in] x_dot The states derivatives.
      * \param[in] u The controls.
      * \param[in] t The time.
      * \return The residual.
      */
      VectorF residual(VectorF const & x, VectorF const & x_dot, VectorU const & u, Real const t) const
      {
        return this->dae<Real>(x, x_dot, u, t);
      }
    };

    /*\
     |   ____                       __ _                       _   _
     |  |  _ \ ___  ___ ___  _ __  / _(_) __ _ _   _ _ __ __ _| |_(_) ___  _ __
     |  | |_) / _ \/ __/ _ \| '_ \| |_| |/ _` | | | | '__/ _` | __| |/ _ \| '_ \
     |  |  _ <  __/ (_| (_) | | | |  _| | (_| | |_| | | | (_| | |_| | (_) | | | |
     |  |_| \_\___|\___\___/|_| |_|_| |_|\__, |\__,_|_|  \__,_|\__|_|\___/|_| |_|
     |                                   |___/
    \*/

    /** Sizes of the formation-reconfiguration problem. */
    template <Coordinates C, Integer K>
    struct ReconfigurationSizes
    {
      static constexpr Integer N{Model<C, K>::STATES};          /**< States. */
      static constexpr Integer U{3*K};                          /**< Controls. */
      static constexpr Integer M{K*Model<C, K>::INVARIANTS};    /**< Invariants (quaternion norms). */
      static constexpr Integer NB{N + 6*(K - 1)};               /**< Initial states and final geometry. */
      static constexpr Integer NG{K*(K - 1)/2};                 /**< Pairwise distances (collision avoidance). */
    };

    /**
    * \brief Minimum-energy reconfiguration of a formation, with constraints in Cartesian coordinates.
    *
    * The satellites start from given states (e.g., in a formation) and must reach, at the final time,
    * a target geometry at rest in the rotating frame of the reference orbit:
    * \f[ \mathbf{R}^\top(\mathbf{r}_j - \mathbf{r}_0) = \boldsymbol{\rho}_j - \boldsymbol{\rho}_0, \quad
    * \dot{\mathbf{R}}^\top(\mathbf{r}_j - \mathbf{r}_0) + \mathbf{R}^\top(\mathbf{v}_j - \mathbf{v}_0)
    * = \mathbf{0} \text{,} \f]
    * while keeping the pairwise distances above a safety distance, \f$ \|\mathbf{r}_i -
    * \mathbf{r}_j\|^2 \geq d_{\min}^2 \f$ (path constraints), and minimizing
    * \f$ \frac{1}{2}\int\sum_i\|\mathbf{u}_i\|^2\,dt \f$. The quaternion norms, if any, are invariants.
    * \tparam C The coordinates of the satellites.
    * \tparam K The number of satellites.
    */
    template <Coordinates C, Integer K>
    class Reconfiguration : public Sandals::OptimalControlProblemAD<Reconfiguration<C, K>, ReconfigurationSizes<C, K>::N,
      ReconfigurationSizes<C, K>::U, ReconfigurationSizes<C, K>::M, ReconfigurationSizes<C, K>::NB, ReconfigurationSizes<C, K>::NG>
    {
    public:
      using Sizes = ReconfigurationSizes<C, K>;
      using Base  = Sandals::OptimalControlProblemAD<Reconfiguration<C, K>, Sizes::N, Sizes::U, Sizes::M, Sizes::NB, Sizes::NG>;
      template <typename T> using StateVector     = typename Base::template StateVector<T>;
      template <typename T> using ControlVector   = typename Base::template ControlVector<T>;
      template <typename T> using InvariantVector = typename Base::template InvariantVector<T>;
      template <typename T> using BoundaryVector  = typename Base::template BoundaryVector<T>;
      template <typename T> using PathVector      = typename Base::template PathVector<T>;
      using VectorF = typename Base::VectorF;
      using VectorU = typename Base::VectorU;
      using VectorX = typename Base::VectorX;

    private:
      Model<C, K>    m_model;        /**< The satellites. */
      ReferenceOrbit m_reference;    /**< The reference orbit orienting the target geometry. */
      Offsets        m_target;       /**< Target offsets of the satellites in the reference frame. */
      VectorF        m_x_ini;        /**< Initial states. */
      Real           m_d_min{0.0};   /**< Safety distance between the satellites. */

    public:
      /**
      * Class constructor.
      * \param[in] t_model The satellites.
      * \param[in] t_reference The reference orbit orienting the target geometry.
      * \param[in] t_x_ini The initial states.
      * \param[in] t_target The target offsets of the satellites in the reference frame.
      * \param[in] t_t_end The final time (the initial time is zero).
      * \param[in] t_d_min The safety distance between the satellites (zero to disable).
      */
      Reconfiguration(Model<C, K> const & t_model, ReferenceOrbit const & t_reference, VectorF const & t_x_ini,
        Offsets const & t_target, Real const t_t_end, Real const t_d_min = 0.0)
        : Base(std::string("FormationReconfiguration") + Dynamics::Traits<C>::name(), 0.0, t_t_end),
          m_model(t_model), m_reference(t_reference), m_target(t_target), m_x_ini(t_x_ini), m_d_min(t_d_min)
      {
        ASTRO_ASSERT(static_cast<Integer>(t_target.size()) == K, "Astro::Formation::Reconfiguration: wrong number of offsets.");
        Real size{0.0};
        for (Vector3 const & offset : t_target) {size = std::max(size, offset.norm());}
        Real const n{t_reference.mean_motion()};
        this->nominal(this->m_model.nominal(t_reference.radius), VectorU::Constant(n*n*size));
      }

      /** \return The satellites model. */
      Model<C, K> const & model() const {return this->m_model;}

      /** \return The reference orbit. */
      ReferenceOrbit const & reference() const {return this->m_reference;}

      /** \return The initial states. */
      VectorF const & x_ini() const {return this->m_x_ini;}

      /** \return The safety distance between the satellites. */
      Real d_min() const {return this->m_d_min;}

      /**
      * Evaluate the residual of the DAE \f$ \mathbf{x}_i' - \mathbf{f}_i(\mathbf{x}_i, \mathbf{u}_i) \f$.
      * \param[in] x The states.
      * \param[in] x_dot The states derivatives.
      * \param[in] u The controls (thrust accelerations in the RTN frames).
      * \return The residual.
      * \tparam T The scalar type.
      */
      template <typename T>
      StateVector<T> dae(StateVector<T> const & x, StateVector<T> const & x_dot, ControlVector<T> const & u, T const &) const
      {
        return this->m_model.template residual<T>(x, x_dot, u, VectorT<T, 3*K>::Zero().eval());
      }

      /**
      * \param[in] x The states.
      * \return The invariants (quaternion norms).
      * \tparam T The scalar type.
      */
      template <typename T>
      InvariantVector<T> invariants(StateVector<T> const & x, T const &) const
      {
        return this->m_model.template invariants<T>(x);
      }

      /**
      * \param[in] u The controls.
      * \return The running cost \f$ \frac{1}{2}\|\mathbf{u}\|^2 \f$.
      * \tparam T The scalar type.
      */
      template <typename T>
      T running_cost(StateVector<T> const &, ControlVector<T> const & u, T const &) const {return 0.5*u.squaredNorm();}

      /**
      * Evaluate the boundary conditions: initial states, and target geometry at rest in the rotating
      * frame at the final time.
      * \param[in] x_ini The initial states.
      * \param[in] x_end The final states.
      * \return The boundary conditions.
      * \tparam T The scalar type.
      */
      template <typename T>
      BoundaryVector<T> boundary(StateVector<T> const & x_ini, StateVector<T> const & x_end) const
      {
        T const t_end{this->t_end()};
        Matrix3T<T> const R{this->m_reference.template frame<T>(t_end)};
        Matrix3T<T> const R_dot{this->m_reference.template frame_rate<T>(t_end)};
        Vector6T<T> const c_0{this->m_model.template cartesian<T>(x_end, 0)};

        BoundaryVector<T> b;
        b.template head<Sizes::N>() = x_ini - this->m_x_ini.template cast<T>();
        for (Integer j{1}; j < K; ++j) {
          Vector6T<T> const d{this->m_model.template cartesian<T>(x_end, j) - c_0};
          Integer const row{Sizes::N + 6*(j - 1)};
          b.template segment<3>(row) = R.transpose()*d.template head<3>() - (this->m_target[j] - this->m_target[0]).template cast<T>();
          b.template segment<3>(row + 3) = R_dot.transpose()*d.template head<3>() + R.transpose()*d.template tail<3>();
        }
        return b;
      }

      /**
      * Evaluate the path constraints: the squared pairwise distances \f$ \|\mathbf{r}_i -
      * \mathbf{r}_j\|^2 \f$, \f$ i < j \f$.
      * \param[in] x The states.
      * \return The squared distances.
      * \tparam T The scalar type.
      */
      template <typename T>
      PathVector<T> path(StateVector<T> const & x, ControlVector<T> const &, T const &) const
      {
        std::vector<Vector3T<T>> r;
        for (Integer i{0}; i < K; ++i) {r.push_back(this->m_model.template cartesian<T>(x, i).template head<3>());}
        PathVector<T> g;
        Integer k{0};
        for (Integer i{0}; i < K; ++i) {
          for (Integer j{i + 1}; j < K; ++j) {g(k++) = (r[i] - r[j]).squaredNorm();}
        }
        return g;
      }

      /** \return The path constraints lower bounds \f$ d_{\min}^2 \f$. */
      VectorX path_constraints_lower() const override {return VectorX::Constant(Sizes::NG, this->m_d_min*this->m_d_min);}

      /** \return The path constraints upper bounds (none). */
      VectorX path_constraints_upper() const override {return VectorX::Constant(Sizes::NG, INFTY);}

      /**
      * Evaluate the residual of the DAE with real numbers.
      * \param[in] x The states.
      * \param[in] x_dot The states derivatives.
      * \param[in] u The controls.
      * \param[in] t The time.
      * \return The residual.
      */
      VectorF residual(VectorF const & x, VectorF const & x_dot, VectorU const & u, Real const t) const
      {
        return this->dae<Real>(x, x_dot, u, t);
      }
    };

    /*\
     |   __  __                  _     _
     |  |  \/  | ___  _ __ _ __ | |__ (_)_ __   __ _
     |  | |\/| |/ _ \| '__| '_ \| '_ \| | '_ \ / _` |
     |  | |  | | (_) | |  | |_) | | | | | | | | (_| |
     |  |_|  |_|\___/|_|  | .__/|_| |_|_|_| |_|\__, |
     |                    |_|                  |___/
    \*/

    /** Sizes of the formation-morphing problem. */
    template <Coordinates C, Integer K, Integer Index>
    struct MorphingSizes
    {
      static_assert(Index == 2 || Index == 3, "Astro::Formation::Morphing: the index must be 2 or 3.");
      static constexpr Integer SATELLITE_STATES{Model<C, K>::STATES}; /**< States of the satellites. */
      static constexpr Integer SHAPE_STATES{2};                       /**< Shape parameter and its rate. */
      static constexpr Integer CONSTRAINTS{3*(K - 1)};                /**< Formation constraints (and multipliers). */
      static constexpr Integer N{SATELLITE_STATES + SHAPE_STATES + CONSTRAINTS}; /**< States of the DAE. */
      static constexpr Integer U{4};                                  /**< Controls (common and shape accelerations). */
      static constexpr Integer M{K*Model<C, K>::INVARIANTS + (Index == 2 ? CONSTRAINTS : 0)}; /**< Invariants. */
      static constexpr Integer NB{N + SHAPE_STATES};                  /**< Initial states and final shape. */
    };

    /**
    * \brief Formation reconfiguration as a DAE: a virtual structure that changes its shape.
    *
    * The formation is a virtual structure, as in Keeping, but its shape moves from the initial offsets
    * \f$ \boldsymbol{\rho}_i^a \f$ to the target offsets \f$ \boldsymbol{\rho}_i^b \f$ along
    * \f[ \boldsymbol{\rho}_i(\sigma) = \boldsymbol{\rho}_i^a + \sigma\,(\boldsymbol{\rho}_i^b -
    * \boldsymbol{\rho}_i^a) \text{,} \f]
    * where the shape parameter \f$ \sigma \f$ is a state, driven by the shape acceleration
    * \f$ \sigma'' = w \f$ (a control). The holonomic constraints of Keeping become
    * \f[ \mathbf{g}_j(\mathbf{x}, t) = \mathbf{R}(t)^\top(\mathbf{r}_j - \mathbf{r}_0) -
    * (\boldsymbol{\rho}_j(\sigma) - \boldsymbol{\rho}_0(\sigma)) = \mathbf{0}, \quad j = 1, \ldots, K-1
    * \text{,} \f]
    * enforced by the same internal forces \f$ \mathbf{c}_i \f$ of the Lagrange multipliers, and
    * \f$ \mathbf{T}_i = \mathbf{R}\mathbf{u} + \mathbf{c}_i \f$. The DAE is
    * \f[
    * \mathbf{F}(\mathbf{x}, \mathbf{x}', \mathbf{u}, t) = \begin{bmatrix}
    * \mathbf{x}_i' - \mathbf{f}_i(\mathbf{x}_i, \mathbf{R}_{RTN,i}^\top\mathbf{T}_i) \\
    * \sigma' - \dot{\sigma} \\
    * \dot{\sigma}' - w \\
    * \mathbf{g}(\mathbf{x}, t) \text{ (index 3) or } \dot{\mathbf{g}}(\mathbf{x}, t) \text{ (index 2)}
    * \end{bmatrix} = \mathbf{0}, \qquad
    * \dot{\mathbf{g}}_j = \dot{\mathbf{R}}^\top(\mathbf{r}_j - \mathbf{r}_0) + \mathbf{R}^\top(\mathbf{v}_j
    * - \mathbf{v}_0) - (\Delta\boldsymbol{\rho}_j - \Delta\boldsymbol{\rho}_0)\,\dot{\sigma} \text{,}
    * \f]
    * with \f$ \Delta\boldsymbol{\rho}_i = \boldsymbol{\rho}_i^b - \boldsymbol{\rho}_i^a \f$. The states
    * are \f$ \mathbf{x} = [\mathbf{x}_1; \ldots; \mathbf{x}_K; \sigma; \dot{\sigma}; \boldsymbol{\lambda}]
    * \f$, the controls \f$ [\mathbf{u}; w] \f$, and the cost is the thrust effort of Keeping,
    * \f$ \frac{1}{2}\int\sum_i m_i\|\mathbf{T}_i\|^2\,dt \f$. The formation starts at rest in the initial
    * shape (\f$ \sigma = \dot{\sigma} = 0 \f$, zero multipliers as a gauge) and ends in the target shape
    * at rest, \f$ \sigma(t_f) = 1 \f$ and \f$ \dot{\sigma}(t_f) = 0 \f$: with \f$ \dot{\mathbf{g}} =
    * \mathbf{0} \f$ these are the final conditions of Reconfiguration.
    *
    * Compared with Reconfiguration, which leaves the satellites free (an ODE), the relative motion is
    * restricted to the straight paths between the two shapes, so the cost can only be higher; in
    * exchange the relative positions are known at all times (the separations follow from the shapes,
    * with no path constraints) and the controls are 4 instead of \f$ 3K \f$.
    * \tparam C The coordinates of the satellites.
    * \tparam K The number of satellites.
    * \tparam Index The differentiation index of the DAE (2, the default, or 3; see the warning of
    * Keeping about the index 3 with orbital elements).
    */
    template <Coordinates C, Integer K, Integer Index = 2>
    class Morphing : public Sandals::OptimalControlProblemAD<Morphing<C, K, Index>, MorphingSizes<C, K, Index>::N,
      MorphingSizes<C, K, Index>::U, MorphingSizes<C, K, Index>::M, MorphingSizes<C, K, Index>::NB>
    {
    public:
      using Sizes = MorphingSizes<C, K, Index>;
      using Base  = Sandals::OptimalControlProblemAD<Morphing<C, K, Index>, Sizes::N, Sizes::U, Sizes::M, Sizes::NB>;
      template <typename T> using StateVector     = typename Base::template StateVector<T>;
      template <typename T> using ControlVector   = typename Base::template ControlVector<T>;
      template <typename T> using InvariantVector = typename Base::template InvariantVector<T>;
      template <typename T> using BoundaryVector  = typename Base::template BoundaryVector<T>;
      using VectorF = typename Base::VectorF;
      using VectorU = typename Base::VectorU;

      static constexpr Integer SATELLITE_STATES{Sizes::SATELLITE_STATES}; /**< States of the satellites (they come first). */
      static constexpr Integer SHAPE{SATELLITE_STATES};                   /**< Index of the shape parameter. */
      static constexpr Integer MULTIPLIERS{SHAPE + Sizes::SHAPE_STATES};  /**< Index of the first multiplier. */
      static constexpr Integer CONSTRAINTS{Sizes::CONSTRAINTS};           /**< Number of formation constraints. */

    private:
      Model<C, K>    m_model;     /**< The satellites. */
      ReferenceOrbit m_reference; /**< The reference orbit orienting the formation. */
      Offsets        m_initial;   /**< Initial offsets of the satellites in the reference frame. */
      Offsets        m_target;    /**< Target offsets of the satellites in the reference frame. */
      VectorF        m_x_ini;     /**< Initial states. */

    public:
      /**
      * Class constructor. The formation starts on the reference orbit, in the initial shape and at
      * rest in the rotating frame (a consistent initial state).
      * \param[in] t_model The satellites.
      * \param[in] t_reference The reference orbit orienting the formation.
      * \param[in] t_initial The initial offsets of the satellites in the reference frame.
      * \param[in] t_target The target offsets of the satellites in the reference frame.
      * \param[in] t_t_end The final time (the initial time is zero).
      */
      Morphing(Model<C, K> const & t_model, ReferenceOrbit const & t_reference, Offsets const & t_initial,
        Offsets const & t_target, Real const t_t_end)
        : Base(std::string("FormationMorphing") + Dynamics::Traits<C>::name() + "Index" + std::to_string(Index), 0.0, t_t_end),
          m_model(t_model), m_reference(t_reference), m_initial(t_initial), m_target(t_target)
      {
        ASTRO_ASSERT(static_cast<Integer>(t_initial.size()) == K && static_cast<Integer>(t_target.size()) == K,
          "Astro::Formation::Morphing: wrong number of offsets.");
        ASTRO_ASSERT(std::abs(t_model.mu() - t_reference.mu) < EPSILON_HIGH*t_model.mu(),
          "Astro::Formation::Morphing: the model and the reference orbit have different gravitational parameters.");
        this->m_x_ini = this->shape_motion(0.0, 0.0, 0.0);

        // Scaling: as in Keeping, with the shape parameter of order one and its rate of order n
        Real const size{this->size()}, n{t_reference.mean_motion()};
        VectorF x_nominal;
        x_nominal.template head<SATELLITE_STATES>() = this->m_model.nominal(t_reference.radius);
        x_nominal.template segment<2>(SHAPE) << 1.0, n;
        x_nominal.template tail<CONSTRAINTS>().setConstant(n*n*size);
        VectorU u_nominal;
        u_nominal << VectorT<Real, 3>::Constant(n*n*size), n*n;
        this->nominal(x_nominal, u_nominal);
      }

      /** \return The satellites model. */
      Model<C, K> const & model() const {return this->m_model;}

      /** \return The reference orbit. */
      ReferenceOrbit const & reference() const {return this->m_reference;}

      /** \return The (consistent) initial states. */
      VectorF const & x_ini() const {return this->m_x_ini;}

      /** \return The size of the formation (largest offset from the center, in either shape). */
      Real size() const
      {
        Real size{0.0};
        for (Integer i{0}; i < K; ++i) {size = std::max({size, this->m_initial[i].norm(), this->m_target[i].norm()});}
        return size;
      }

      /**
      * \param[in] sigma The shape parameter \f$ \sigma \f$.
      * \return The offsets \f$ \boldsymbol{\rho}_i(\sigma) \f$ of the interpolated shape.
      */
      Offsets offsets(Real const sigma) const
      {
        Offsets offsets;
        for (Integer i{0}; i < K; ++i) {offsets.push_back(this->m_initial[i] + sigma*(this->m_target[i] - this->m_initial[i]));}
        return offsets;
      }

      /**
      * Compute the states of the formation in the interpolated shape \f$ \sigma \f$, changing at the
      * rate \f$ \dot{\sigma} \f$, with its center on the reference orbit and zero multipliers. The
      * states satisfy the formation constraints and their rates (but not exactly the dynamics), so
      * they are a good initial guess for the transcriptions. The fast angles are unwrapped.
      * \param[in] t The time.
      * \param[in] sigma The shape parameter \f$ \sigma \f$.
      * \param[in] sigma_dot The shape rate \f$ \dot{\sigma} \f$.
      * \return The states.
      */
      VectorF shape_motion(Real const t, Real const sigma, Real const sigma_dot) const
      {
        Rotation const R{this->m_reference.template frame<Real>(t)};
        std::vector<Vector6> cart;
        for (Integer i{0}; i < K; ++i) {
          Vector6 c{this->m_reference.cartesian(t, this->m_initial[i] + sigma*(this->m_target[i] - this->m_initial[i]))};
          c.tail<3>() += sigma_dot*R*(this->m_target[i] - this->m_initial[i]); // the shape rate, in the rotating frame
          cart.push_back(c);
        }
        VectorF x{VectorF::Zero()};
        x.template head<SATELLITE_STATES>() = this->m_model.states(cart);
        x.template segment<2>(SHAPE) << sigma, sigma_dot;
        constexpr Integer ANGLE{Dynamics::Traits<C>::ANGLE};
        if constexpr (ANGLE >= 0) {
          if (t != 0.0) {
            Real const advance{this->m_reference.mean_motion()*t};
            for (Integer i{0}; i < K; ++i) {
              Integer const k{i*Model<C, K>::SIZE + ANGLE};
              Real const expected{this->m_x_ini(k) + advance};
              x(k) = expected + AngleDifference(x(k), expected);
            }
          }
        }
        return x;
      }

      /*\
       |  Formation geometry
      \*/

      /**
      * Evaluate the formation constraints \f$ \mathbf{g}(\mathbf{x}, t) = \mathbf{R}^\top(\mathbf{r}_j -
      * \mathbf{r}_0) - (\boldsymbol{\rho}_j(\sigma) - \boldsymbol{\rho}_0(\sigma)) \f$ (positions).
      * \param[in] x The states.
      * \param[in] t The time.
      * \return The constraints (\f$ 3(K-1) \f$).
      * \tparam T The scalar type.
      */
      template <typename T>
      VectorT<T, CONSTRAINTS> constraints(StateVector<T> const & x, T const & t) const
      {
        Matrix3T<T> const R{this->m_reference.template frame<T>(t)};
        T const sigma{x(SHAPE)};
        Vector3T<T> const r_0{this->m_model.template cartesian<T>(x, 0).template head<3>()};
        VectorT<T, CONSTRAINTS> g;
        for (Integer j{1}; j < K; ++j) {
          Vector3T<T> const r_j{this->m_model.template cartesian<T>(x, j).template head<3>()};
          Vector3T<T> const a{(this->m_initial[j] - this->m_initial[0]).template cast<T>()};
          Vector3T<T> const d{(this->m_target[j] - this->m_target[0] - this->m_initial[j] + this->m_initial[0]).template cast<T>()};
          g.template segment<3>(3*(j - 1)) = R.transpose()*(r_j - r_0) - a - sigma*d;
        }
        return g;
      }

      /**
      * Evaluate the time derivative of the formation constraints \f$ \dot{\mathbf{g}} =
      * \dot{\mathbf{R}}^\top(\mathbf{r}_j - \mathbf{r}_0) + \mathbf{R}^\top(\mathbf{v}_j - \mathbf{v}_0) -
      * (\Delta\boldsymbol{\rho}_j - \Delta\boldsymbol{\rho}_0)\dot{\sigma} \f$ (velocities).
      * \param[in] x The states.
      * \param[in] t The time.
      * \return The constraints derivatives (\f$ 3(K-1) \f$).
      * \tparam T The scalar type.
      */
      template <typename T>
      VectorT<T, CONSTRAINTS> constraints_rate(StateVector<T> const & x, T const & t) const
      {
        Matrix3T<T> const R{this->m_reference.template frame<T>(t)};
        Matrix3T<T> const R_dot{this->m_reference.template frame_rate<T>(t)};
        T const sigma_dot{x(SHAPE + 1)};
        Vector6T<T> const c_0{this->m_model.template cartesian<T>(x, 0)};
        VectorT<T, CONSTRAINTS> g_dot;
        for (Integer j{1}; j < K; ++j) {
          Vector6T<T> const e{this->m_model.template cartesian<T>(x, j) - c_0};
          Vector3T<T> const d{(this->m_target[j] - this->m_target[0] - this->m_initial[j] + this->m_initial[0]).template cast<T>()};
          g_dot.template segment<3>(3*(j - 1)) = R_dot.transpose()*e.template head<3>() + R.transpose()*e.template tail<3>() - sigma_dot*d;
        }
        return g_dot;
      }

      /**
      * Evaluate the constraint accelerations \f$ \mathbf{c}_j = \mathbf{R}\boldsymbol{\lambda}_j/m_j \f$,
      * \f$ \mathbf{c}_0 = -\mathbf{R}\sum_j\boldsymbol{\lambda}_j/m_0 \f$ (inertial frame).
      * \param[in] x The states.
      * \param[in] t The time.
      * \return The stacked constraint accelerations (\f$ 3K \f$).
      * \tparam T The scalar type.
      */
      template <typename T>
      VectorT<T, 3*K> constraint_accelerations(StateVector<T> const & x, T const & t) const
      {
        Matrix3T<T> const R{this->m_reference.template frame<T>(t)};
        VectorT<T, 3*K> c;
        Vector3T<T> sum{Vector3T<T>::Zero()};
        for (Integer j{1}; j < K; ++j) {
          Vector3T<T> const lambda_j{x.template segment<3>(MULTIPLIERS + 3*(j - 1))};
          c.template segment<3>(3*j) = R*lambda_j/this->m_model.mass(j);
          sum += lambda_j;
        }
        c.template segment<3>(0) = -R*sum/this->m_model.mass(0);
        return c;
      }

      /**
      * Evaluate the thrust accelerations \f$ \mathbf{T}_i = \mathbf{R}\mathbf{u} + \mathbf{c}_i \f$
      * (inertial frame) of the satellites.
      * \param[in] x The states.
      * \param[in] u The controls (the first three are the common acceleration in the rotating frame).
      * \param[in] t The time.
      * \return The stacked thrust accelerations (\f$ 3K \f$).
      * \tparam T The scalar type.
      */
      template <typename T>
      VectorT<T, 3*K> thrust_accelerations(StateVector<T> const & x, ControlVector<T> const & u, T const & t) const
      {
        Vector3T<T> const common{this->m_reference.template frame<T>(t)*u.template head<3>()};
        VectorT<T, 3*K> thrust{this->constraint_accelerations<T>(x, t)};
        for (Integer i{0}; i < K; ++i) {thrust.template segment<3>(3*i) += common;}
        return thrust;
      }

      /*\
       |  DAE and optimal control problem (recorded by CppAD)
      \*/

      /**
      * Evaluate the residual of the DAE \f$ \mathbf{F}(\mathbf{x}, \mathbf{x}', \mathbf{u}, t) \f$.
      * \param[in] x The states.
      * \param[in] x_dot The states derivatives.
      * \param[in] u The controls (common acceleration in the rotating frame, and shape acceleration).
      * \param[in] t The time.
      * \return The residual.
      * \tparam T The scalar type.
      */
      template <typename T>
      StateVector<T> dae(StateVector<T> const & x, StateVector<T> const & x_dot, ControlVector<T> const & u, T const & t) const
      {
        StateVector<T> F;
        F.template head<SATELLITE_STATES>() = this->m_model.template residual<T>(x, x_dot,
          VectorT<T, 3*K>::Zero(), this->thrust_accelerations<T>(x, u, t));
        F(SHAPE) = x_dot(SHAPE) - x(SHAPE + 1);
        F(SHAPE + 1) = x_dot(SHAPE + 1) - u(3);
        if constexpr (Index == 3) {F.template tail<CONSTRAINTS>() = this->constraints<T>(x, t);}
        else {F.template tail<CONSTRAINTS>() = this->constraints_rate<T>(x, t);}
        return F;
      }

      /**
      * Evaluate the invariants: the quaternion norms of the satellites (if any) and, for index 2, the
      * formation constraints.
      * \param[in] x The states.
      * \param[in] t The time.
      * \return The invariants.
      * \tparam T The scalar type.
      */
      template <typename T>
      InvariantVector<T> invariants(StateVector<T> const & x, T const & t) const
      {
        InvariantVector<T> h;
        constexpr Integer H{K*Model<C, K>::INVARIANTS};
        if constexpr (H > 0) {h.template head<H>() = this->m_model.template invariants<T>(x);}
        if constexpr (Index == 2) {h.template tail<CONSTRAINTS>() = this->constraints<T>(x, t);}
        return h;
      }

      /**
      * Evaluate the running cost \f$ \frac{1}{2}\sum_i m_i\|\mathbf{T}_i\|^2 \f$ (thrust effort).
      * \param[in] x The states.
      * \param[in] u The controls.
      * \param[in] t The time.
      * \return The running cost.
      * \tparam T The scalar type.
      */
      template <typename T>
      T running_cost(StateVector<T> const & x, ControlVector<T> const & u, T const & t) const
      {
        VectorT<T, 3*K> const thrust{this->thrust_accelerations<T>(x, u, t)};
        T cost{0.0};
        for (Integer i{0}; i < K; ++i) {cost += this->m_model.mass(i)*thrust.template segment<3>(3*i).squaredNorm();}
        return 0.5*cost;
      }

      /**
      * Evaluate the boundary conditions: the initial states, and the target shape at rest,
      * \f$ \sigma(t_f) = 1 \f$ and \f$ \dot{\sigma}(t_f) = 0 \f$.
      * \param[in] x_ini The initial states.
      * \param[in] x_end The final states.
      * \return The boundary conditions.
      * \tparam T The scalar type.
      */
      template <typename T>
      BoundaryVector<T> boundary(StateVector<T> const & x_ini, StateVector<T> const & x_end) const
      {
        BoundaryVector<T> b;
        b.template head<Sizes::N>() = x_ini - this->m_x_ini.template cast<T>();
        b(Sizes::N) = x_end(SHAPE) - T(1.0);
        b(Sizes::N + 1) = x_end(SHAPE + 1);
        return b;
      }

      /**
      * Evaluate the residual of the DAE with real numbers.
      * \param[in] x The states.
      * \param[in] x_dot The states derivatives.
      * \param[in] u The controls.
      * \param[in] t The time.
      * \return The residual.
      */
      VectorF residual(VectorF const & x, VectorF const & x_dot, VectorU const & u, Real const t) const
      {
        return this->dae<Real>(x, x_dot, u, t);
      }
    };


    /**
    * \brief Sizes of the multistage formation reconfiguration problem.
    * \tparam C The coordinates of the satellites.
    * \tparam K The number of satellites.
    * \tparam S The number of stages (changes of shape).
    * \tparam Index The differentiation index of the DAE.
    */
    template <Coordinates C, Integer K, Integer S, Integer Index>
    struct MultistageMorphingSizes
    {
      static_assert(Index == 2 || Index == 3, "Astro::Formation::MultistageMorphing: the index must be 2 or 3.");
      static_assert(S >= 1, "Astro::Formation::MultistageMorphing: at least one stage is required.");
      static constexpr Integer SATELLITE_STATES{Model<C, K>::STATES}; /**< States of the satellites. */
      static constexpr Integer SHAPE_STATES{2*S};                     /**< Shape parameters and their rates. */
      static constexpr Integer CONSTRAINTS{3*(K - 1)};                /**< Formation constraints (and multipliers). */
      static constexpr Integer N{SATELLITE_STATES + SHAPE_STATES + CONSTRAINTS}; /**< States of the DAE. */
      static constexpr Integer U{3 + S};                              /**< Controls (common and shape accelerations). */
      static constexpr Integer M{K*Model<C, K>::INVARIANTS + (Index == 2 ? CONSTRAINTS : 0)}; /**< Invariants. */
      static constexpr Integer NB{N + SHAPE_STATES};                  /**< Initial states and final shapes. */
    };

    /**
    * \brief Multistage formation reconfiguration as a single DAE: a virtual structure that goes
    * through a sequence of shapes, each change in its own time window.
    *
    * The formation goes through the shapes \f$ \boldsymbol{\rho}^0, \boldsymbol{\rho}^1, \ldots,
    * \boldsymbol{\rho}^S \f$: the \f$ s \f$-th stage changes the shape from \f$ \boldsymbol{\rho}^{s-1}
    * \f$ to \f$ \boldsymbol{\rho}^s \f$ within the time window \f$ [a_s, b_s] \f$, and between the
    * windows the shape is kept. Each stage has its own shape parameter \f$ \sigma_s \f$, so that
    * \f[ \boldsymbol{\rho}_i(\boldsymbol{\sigma}) = \boldsymbol{\rho}_i^0 + \sum_{s=1}^S \sigma_s\,
    * (\boldsymbol{\rho}_i^s - \boldsymbol{\rho}_i^{s-1}) \text{,} \f]
    * driven by \f$ \sigma_s'' = \chi_s(t)\,w_s \f$, with the indicator \f$ \chi_s \f$ of the window
    * (one inside, zero outside). The stages are thus linked inside one DAE, with no interior-point
    * conditions: \f$ \sigma_s \f$ starts at rest at zero, cannot move before its window, and must be at
    * rest at one at the final time, so (since it moves linearly after its window) it reaches one at
    * rest by the end of the window. The windows must be separated by mesh nodes, so that the
    * indicators are constant on each interval of the transcription.
    *
    * The constraints, forces and costs are those of Morphing, with
    * \f[ \dot{\mathbf{g}}_j = \dot{\mathbf{R}}^\top(\mathbf{r}_j - \mathbf{r}_0) + \mathbf{R}^\top(
    * \mathbf{v}_j - \mathbf{v}_0) - \sum_{s=1}^S (\Delta\boldsymbol{\rho}_j^s - \Delta\boldsymbol{\rho}_0^s)
    * \,\dot{\sigma}_s \text{,} \f]
    * and the running cost is the thrust effort plus \f$ \frac{1}{2}m\sum_s (1 - \chi_s)(\ell w_s)^2 \f$
    * (with the total mass \f$ m \f$ and the formation size \f$ \ell \f$), which only fixes the
    * shape accelerations outside their windows, where they have no effect, to zero. The states are
    * \f$ \mathbf{x} = [\mathbf{x}_1; \ldots; \mathbf{x}_K; \sigma_1; \dot{\sigma}_1; \ldots; \sigma_S;
    * \dot{\sigma}_S; \boldsymbol{\lambda}] \f$ and the controls \f$ [\mathbf{u}; w_1; \ldots; w_S] \f$.
    * \tparam C The coordinates of the satellites.
    * \tparam K The number of satellites.
    * \tparam S The number of stages.
    * \tparam Index The differentiation index of the DAE (2, the default, or 3).
    */
    template <Coordinates C, Integer K, Integer S, Integer Index = 2>
    class MultistageMorphing : public Sandals::OptimalControlProblemAD<MultistageMorphing<C, K, S, Index>,
      MultistageMorphingSizes<C, K, S, Index>::N, MultistageMorphingSizes<C, K, S, Index>::U,
      MultistageMorphingSizes<C, K, S, Index>::M, MultistageMorphingSizes<C, K, S, Index>::NB>
    {
    public:
      using Sizes = MultistageMorphingSizes<C, K, S, Index>;
      using Base  = Sandals::OptimalControlProblemAD<MultistageMorphing<C, K, S, Index>, Sizes::N, Sizes::U, Sizes::M, Sizes::NB>;
      template <typename T> using StateVector     = typename Base::template StateVector<T>;
      template <typename T> using ControlVector   = typename Base::template ControlVector<T>;
      template <typename T> using InvariantVector = typename Base::template InvariantVector<T>;
      template <typename T> using BoundaryVector  = typename Base::template BoundaryVector<T>;
      using VectorF = typename Base::VectorF;
      using VectorU = typename Base::VectorU;
      using Window  = std::pair<Real, Real>; /**< Time window \f$ [a_s, b_s] \f$ of a stage. */

      static constexpr Integer STAGES{S};                                 /**< Number of stages. */
      static constexpr Integer SATELLITE_STATES{Sizes::SATELLITE_STATES}; /**< States of the satellites (they come first). */
      static constexpr Integer SHAPE{SATELLITE_STATES};                   /**< Index of the first shape parameter. */
      static constexpr Integer MULTIPLIERS{SHAPE + Sizes::SHAPE_STATES};  /**< Index of the first multiplier. */
      static constexpr Integer CONSTRAINTS{Sizes::CONSTRAINTS};           /**< Number of formation constraints. */

    private:
      Model<C, K>         m_model;     /**< The satellites. */
      ReferenceOrbit      m_reference; /**< The reference orbit orienting the formation. */
      std::vector<Offsets> m_shapes;   /**< Offsets of the satellites in the S+1 shapes. */
      std::vector<Window> m_windows;   /**< Time windows of the stages. */
      Real                m_size{0.0}; /**< Size of the formation (largest offset from the center). */
      VectorF             m_x_ini;     /**< Initial states. */

    public:
      /**
      * Class constructor. The formation starts on the reference orbit, in the first shape and at rest
      * in the rotating frame (a consistent initial state).
      * \param[in] t_model The satellites.
      * \param[in] t_reference The reference orbit orienting the formation.
      * \param[in] t_shapes The offsets of the satellites in the reference frame, for the S+1 shapes.
      * \param[in] t_windows The time windows of the S stages (ordered, disjoint, within the horizon).
      * \param[in] t_t_end The final time (the initial time is zero).
      */
      MultistageMorphing(Model<C, K> const & t_model, ReferenceOrbit const & t_reference,
        std::vector<Offsets> const & t_shapes, std::vector<Window> const & t_windows, Real const t_t_end)
        : Base(std::string("FormationMultistageMorphing") + Dynamics::Traits<C>::name() + "Index" + std::to_string(Index), 0.0, t_t_end),
          m_model(t_model), m_reference(t_reference), m_shapes(t_shapes), m_windows(t_windows)
      {
        #define CMD "Astro::Formation::MultistageMorphing::MultistageMorphing(...): "
        ASTRO_ASSERT(static_cast<Integer>(t_shapes.size()) == S + 1 && static_cast<Integer>(t_windows.size()) == S,
          CMD "wrong number of shapes or windows.");
        for (Offsets const & shape : t_shapes) {
          ASTRO_ASSERT(static_cast<Integer>(shape.size()) == K, CMD "wrong number of offsets.");
          for (Vector3 const & offset : shape) {this->m_size = std::max(this->m_size, offset.norm());}
        }
        for (Integer s{0}; s < S; ++s) {
          ASTRO_ASSERT(t_windows[s].first < t_windows[s].second && t_windows[s].first >= (s > 0 ? t_windows[s-1].second : 0.0)
            && t_windows[s].second <= t_t_end, CMD "the windows must be ordered, disjoint and within the horizon.");
        }
        ASTRO_ASSERT(std::abs(t_model.mu() - t_reference.mu) < EPSILON_HIGH*t_model.mu(),
          CMD "the model and the reference orbit have different gravitational parameters.");
        #undef CMD
        this->m_x_ini = this->shape_motion(0.0, VectorT<Real, S>::Zero(), VectorT<Real, S>::Zero());

        // Scaling: as in Morphing, with the shape rates and accelerations of the length of each window
        Real const n{t_reference.mean_motion()};
        VectorF x_nominal;
        x_nominal.template head<SATELLITE_STATES>() = this->m_model.nominal(t_reference.radius);
        VectorU u_nominal;
        u_nominal.template head<3>().setConstant(n*n*this->m_size);
        for (Integer s{0}; s < S; ++s) {
          Real const rate{1.0/(t_windows[s].second - t_windows[s].first)};
          x_nominal.template segment<2>(SHAPE + 2*s) << 1.0, rate;
          u_nominal(3 + s) = rate*rate;
        }
        x_nominal.template tail<CONSTRAINTS>().setConstant(n*n*this->m_size);
        this->nominal(x_nominal, u_nominal);
      }

      /** \return The satellites model. */
      Model<C, K> const & model() const {return this->m_model;}

      /** \return The reference orbit. */
      ReferenceOrbit const & reference() const {return this->m_reference;}

      /** \return The (consistent) initial states. */
      VectorF const & x_ini() const {return this->m_x_ini;}

      /** \return The shapes. */
      std::vector<Offsets> const & shapes() const {return this->m_shapes;}

      /** \return The time windows of the stages. */
      std::vector<Window> const & windows() const {return this->m_windows;}

      /** \return The size of the formation (largest offset from the center, in any shape). */
      Real size() const {return this->m_size;}

      /**
      * \param[in] sigma The shape parameters \f$ \boldsymbol{\sigma} \f$.
      * \return The offsets \f$ \boldsymbol{\rho}_i(\boldsymbol{\sigma}) \f$ of the interpolated shape.
      */
      Offsets offsets(VectorT<Real, S> const & sigma) const
      {
        Offsets offsets(this->m_shapes[0]);
        for (Integer i{0}; i < K; ++i) {
          for (Integer s{0}; s < S; ++s) {offsets[i] += sigma(s)*(this->m_shapes[s+1][i] - this->m_shapes[s][i]);}
        }
        return offsets;
      }

      /**
      * Compute the states of the formation in the interpolated shape \f$ \boldsymbol{\sigma} \f$,
      * changing at the rates \f$ \dot{\boldsymbol{\sigma}} \f$, with its center on the reference orbit
      * and zero multipliers (a good initial guess, see Morphing::shape_motion). The fast angles are
      * unwrapped.
      * \param[in] t The time.
      * \param[in] sigma The shape parameters.
      * \param[in] sigma_dot The shape rates.
      * \return The states.
      */
      VectorF shape_motion(Real const t, VectorT<Real, S> const & sigma, VectorT<Real, S> const & sigma_dot) const
      {
        Rotation const R{this->m_reference.template frame<Real>(t)};
        Offsets const rho{this->offsets(sigma)};
        std::vector<Vector6> cart;
        for (Integer i{0}; i < K; ++i) {
          Vector6 c{this->m_reference.cartesian(t, rho[i])};
          for (Integer s{0}; s < S; ++s) {c.tail<3>() += sigma_dot(s)*R*(this->m_shapes[s+1][i] - this->m_shapes[s][i]);}
          cart.push_back(c);
        }
        VectorF x{VectorF::Zero()};
        x.template head<SATELLITE_STATES>() = this->m_model.states(cart);
        for (Integer s{0}; s < S; ++s) {x.template segment<2>(SHAPE + 2*s) << sigma(s), sigma_dot(s);}
        constexpr Integer ANGLE{Dynamics::Traits<C>::ANGLE};
        if constexpr (ANGLE >= 0) {
          if (t != 0.0) {
            Real const advance{this->m_reference.mean_motion()*t};
            for (Integer i{0}; i < K; ++i) {
              Integer const k{i*Model<C, K>::SIZE + ANGLE};
              Real const expected{this->m_x_ini(k) + advance};
              x(k) = expected + AngleDifference(x(k), expected);
            }
          }
        }
        return x;
      }

      /**
      * Evaluate the indicator \f$ \chi_s(t) \f$ of the window of a stage: one for \f$ a_s < t \leq b_s
      * \f$ (up to a small tolerance, so that the stage points of the intervals in the window, which
      * include their right ends, are inside), zero otherwise.
      * \param[in] s The stage (from zero).
      * \param[in] t The time.
      * \return The indicator.
      * \tparam T The scalar type.
      */
      template <typename T>
      T indicator(Integer const s, T const & t) const
      {
        Real const tolerance{1.0e-9*this->t_end()};
        T const a{this->m_windows[s].first + tolerance}, b{this->m_windows[s].second + tolerance};
        T const one{1.0}, zero{0.0};
        if constexpr (std::is_same_v<T, Real>) {return (t > a && t <= b) ? one : zero;}
        else {return CppAD::CondExpGt(t, a, CppAD::CondExpLe(t, b, one, zero), zero);}
      }

      /*\
       |  Formation geometry
      \*/

      /**
      * Evaluate the formation constraints \f$ \mathbf{g}(\mathbf{x}, t) = \mathbf{R}^\top(\mathbf{r}_j -
      * \mathbf{r}_0) - (\boldsymbol{\rho}_j(\boldsymbol{\sigma}) - \boldsymbol{\rho}_0(\boldsymbol{\sigma}))
      * \f$ (positions).
      * \param[in] x The states.
      * \param[in] t The time.
      * \return The constraints (\f$ 3(K-1) \f$).
      * \tparam T The scalar type.
      */
      template <typename T>
      VectorT<T, CONSTRAINTS> constraints(StateVector<T> const & x, T const & t) const
      {
        Matrix3T<T> const R{this->m_reference.template frame<T>(t)};
        Vector3T<T> const r_0{this->m_model.template cartesian<T>(x, 0).template head<3>()};
        VectorT<T, CONSTRAINTS> g;
        for (Integer j{1}; j < K; ++j) {
          Vector3T<T> const r_j{this->m_model.template cartesian<T>(x, j).template head<3>()};
          Vector3T<T> rho{(this->m_shapes[0][j] - this->m_shapes[0][0]).template cast<T>()};
          for (Integer s{0}; s < S; ++s) {rho += x(SHAPE + 2*s)*this->difference(s, j).template cast<T>();}
          g.template segment<3>(3*(j - 1)) = R.transpose()*(r_j - r_0) - rho;
        }
        return g;
      }

      /**
      * Evaluate the time derivative of the formation constraints (velocities).
      * \param[in] x The states.
      * \param[in] t The time.
      * \return The constraints derivatives (\f$ 3(K-1) \f$).
      * \tparam T The scalar type.
      */
      template <typename T>
      VectorT<T, CONSTRAINTS> constraints_rate(StateVector<T> const & x, T const & t) const
      {
        Matrix3T<T> const R{this->m_reference.template frame<T>(t)};
        Matrix3T<T> const R_dot{this->m_reference.template frame_rate<T>(t)};
        Vector6T<T> const c_0{this->m_model.template cartesian<T>(x, 0)};
        VectorT<T, CONSTRAINTS> g_dot;
        for (Integer j{1}; j < K; ++j) {
          Vector6T<T> const e{this->m_model.template cartesian<T>(x, j) - c_0};
          Vector3T<T> rho_dot{Vector3T<T>::Zero()};
          for (Integer s{0}; s < S; ++s) {rho_dot += x(SHAPE + 2*s + 1)*this->difference(s, j).template cast<T>();}
          g_dot.template segment<3>(3*(j - 1)) = R_dot.transpose()*e.template head<3>() + R.transpose()*e.template tail<3>() - rho_dot;
        }
        return g_dot;
      }

      /**
      * Evaluate the constraint accelerations (inertial frame), as in Morphing.
      * \param[in] x The states.
      * \param[in] t The time.
      * \return The stacked constraint accelerations (\f$ 3K \f$).
      * \tparam T The scalar type.
      */
      template <typename T>
      VectorT<T, 3*K> constraint_accelerations(StateVector<T> const & x, T const & t) const
      {
        Matrix3T<T> const R{this->m_reference.template frame<T>(t)};
        VectorT<T, 3*K> c;
        Vector3T<T> sum{Vector3T<T>::Zero()};
        for (Integer j{1}; j < K; ++j) {
          Vector3T<T> const lambda_j{x.template segment<3>(MULTIPLIERS + 3*(j - 1))};
          c.template segment<3>(3*j) = R*lambda_j/this->m_model.mass(j);
          sum += lambda_j;
        }
        c.template segment<3>(0) = -R*sum/this->m_model.mass(0);
        return c;
      }

      /**
      * Evaluate the thrust accelerations \f$ \mathbf{T}_i = \mathbf{R}\mathbf{u} + \mathbf{c}_i \f$
      * (inertial frame) of the satellites.
      * \param[in] x The states.
      * \param[in] u The controls.
      * \param[in] t The time.
      * \return The stacked thrust accelerations (\f$ 3K \f$).
      * \tparam T The scalar type.
      */
      template <typename T>
      VectorT<T, 3*K> thrust_accelerations(StateVector<T> const & x, ControlVector<T> const & u, T const & t) const
      {
        Vector3T<T> const common{this->m_reference.template frame<T>(t)*u.template head<3>()};
        VectorT<T, 3*K> thrust{this->constraint_accelerations<T>(x, t)};
        for (Integer i{0}; i < K; ++i) {thrust.template segment<3>(3*i) += common;}
        return thrust;
      }

      /*\
       |  DAE and optimal control problem (recorded by CppAD)
      \*/

      /**
      * Evaluate the residual of the DAE \f$ \mathbf{F}(\mathbf{x}, \mathbf{x}', \mathbf{u}, t) \f$.
      * \param[in] x The states.
      * \param[in] x_dot The states derivatives.
      * \param[in] u The controls.
      * \param[in] t The time.
      * \return The residual.
      * \tparam T The scalar type.
      */
      template <typename T>
      StateVector<T> dae(StateVector<T> const & x, StateVector<T> const & x_dot, ControlVector<T> const & u, T const & t) const
      {
        StateVector<T> F;
        F.template head<SATELLITE_STATES>() = this->m_model.template residual<T>(x, x_dot,
          VectorT<T, 3*K>::Zero(), this->thrust_accelerations<T>(x, u, t));
        for (Integer s{0}; s < S; ++s) {
          F(SHAPE + 2*s) = x_dot(SHAPE + 2*s) - x(SHAPE + 2*s + 1);
          F(SHAPE + 2*s + 1) = x_dot(SHAPE + 2*s + 1) - this->indicator<T>(s, t)*u(3 + s);
        }
        if constexpr (Index == 3) {F.template tail<CONSTRAINTS>() = this->constraints<T>(x, t);}
        else {F.template tail<CONSTRAINTS>() = this->constraints_rate<T>(x, t);}
        return F;
      }

      /**
      * Evaluate the invariants: the quaternion norms of the satellites (if any) and, for index 2, the
      * formation constraints.
      * \param[in] x The states.
      * \param[in] t The time.
      * \return The invariants.
      * \tparam T The scalar type.
      */
      template <typename T>
      InvariantVector<T> invariants(StateVector<T> const & x, T const & t) const
      {
        InvariantVector<T> h;
        constexpr Integer H{K*Model<C, K>::INVARIANTS};
        if constexpr (H > 0) {h.template head<H>() = this->m_model.template invariants<T>(x);}
        if constexpr (Index == 2) {h.template tail<CONSTRAINTS>() = this->constraints<T>(x, t);}
        return h;
      }

      /**
      * Evaluate the thrust effort \f$ \frac{1}{2}\sum_i m_i\|\mathbf{T}_i\|^2 \f$.
      * \param[in] x The states.
      * \param[in] u The controls.
      * \param[in] t The time.
      * \return The thrust effort.
      * \tparam T The scalar type.
      */
      template <typename T>
      T effort(StateVector<T> const & x, ControlVector<T> const & u, T const & t) const
      {
        VectorT<T, 3*K> const thrust{this->thrust_accelerations<T>(x, u, t)};
        T cost{0.0};
        for (Integer i{0}; i < K; ++i) {cost += this->m_model.mass(i)*thrust.template segment<3>(3*i).squaredNorm();}
        return 0.5*cost;
      }

      /**
      * Evaluate the running cost: the thrust effort, plus the shape accelerations outside their
      * windows (which vanish at the optimum).
      * \param[in] x The states.
      * \param[in] u The controls.
      * \param[in] t The time.
      * \return The running cost.
      * \tparam T The scalar type.
      */
      template <typename T>
      T running_cost(StateVector<T> const & x, ControlVector<T> const & u, T const & t) const
      {
        T cost{this->effort<T>(x, u, t)};
        Real mass{0.0};
        for (Integer i{0}; i < K; ++i) {mass += this->m_model.mass(i);}
        for (Integer s{0}; s < S; ++s) {
          T const w{this->m_size*u(3 + s)};
          cost += 0.5*mass*(1.0 - this->indicator<T>(s, t))*w*w;
        }
        return cost;
      }

      /**
      * Evaluate the boundary conditions: the initial states, and every stage completed at rest,
      * \f$ \sigma_s(t_f) = 1 \f$ and \f$ \dot{\sigma}_s(t_f) = 0 \f$.
      * \param[in] x_ini The initial states.
      * \param[in] x_end The final states.
      * \return The boundary conditions.
      * \tparam T The scalar type.
      */
      template <typename T>
      BoundaryVector<T> boundary(StateVector<T> const & x_ini, StateVector<T> const & x_end) const
      {
        BoundaryVector<T> b;
        b.template head<Sizes::N>() = x_ini - this->m_x_ini.template cast<T>();
        for (Integer s{0}; s < S; ++s) {
          b(Sizes::N + 2*s) = x_end(SHAPE + 2*s) - T(1.0);
          b(Sizes::N + 2*s + 1) = x_end(SHAPE + 2*s + 1);
        }
        return b;
      }

      /**
      * Evaluate the residual of the DAE with real numbers.
      * \param[in] x The states.
      * \param[in] x_dot The states derivatives.
      * \param[in] u The controls.
      * \param[in] t The time.
      * \return The residual.
      */
      VectorF residual(VectorF const & x, VectorF const & x_dot, VectorU const & u, Real const t) const
      {
        return this->dae<Real>(x, x_dot, u, t);
      }

    private:
      /**
      * \param[in] s The stage (from zero).
      * \param[in] j The satellite (from one).
      * \return The change \f$ \Delta\boldsymbol{\rho}_j^s - \Delta\boldsymbol{\rho}_0^s \f$ of the
      * relative offset of the satellite in the stage.
      */
      Vector3 difference(Integer const s, Integer const j) const
      {
        return this->m_shapes[s+1][j] - this->m_shapes[s+1][0] - this->m_shapes[s][j] + this->m_shapes[s][0];
      }
    };

  } // namespace Formation

} // namespace Astro

#endif // ASTRO_FORMATION_HH
