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

#ifndef ASTRO_CONSTELLATION_HH
#define ASTRO_CONSTELLATION_HH

#include "Astro/Formation.hh"

namespace Astro
{

  /**
  * \brief Optimal control of satellite constellations as differential-algebraic equations.
  *
  * The satellites of a constellation are thousands of kilometers apart, so their geometry is not
  * a set of Cartesian offsets (as in Astro::Formation) but a set of phase angles along a common
  * orbit. The classes of this namespace hold these phases with Lagrange multipliers, as the
  * formation classes hold the offsets, and include the main perturbations of low Earth orbits
  * (\f$ J_2 \f$ and atmospheric drag).
  */
  namespace Constellation
  {

    using Formation::Model;
    using Formation::ReferenceOrbit;

    /**
    * \brief Perturbations of a low Earth orbit, in the units of the problem: the zonal harmonic
    * \f$ J_2 \f$ and the drag of an exponential atmosphere rotating with the planet.
    *
    * The drag acceleration is \f$ \mathbf{a}_D = -\frac{1}{2}\beta\rho(r)\|\mathbf{v}_r\|\mathbf{v}_r
    * \f$, with the velocity relative to the atmosphere \f$ \mathbf{v}_r = \mathbf{v} - \omega_E
    * \hat{\mathbf{z}}\times\mathbf{r} \f$, the ballistic coefficient \f$ \beta = C_D A/m \f$ and
    * the density \f$ \rho(r) = \rho_0 e^{-(r - r_0)/H} \f$. In nondimensional units only the product
    * \f$ \beta\rho_0 \f$ (times the length unit) matters: it is \c drag.
    */
    struct Environment
    {
      Real j2{0.0};             /**< Zonal harmonic \f$ J_2 \f$ (zero to neglect it). */
      Real planet_radius{0.0};  /**< Equatorial radius of the planet \f$ R \f$. */
      Real drag{0.0};           /**< Drag factor \f$ \beta\rho_0 \f$ (zero to neglect the drag). */
      Real drag_radius{1.0};    /**< Radius \f$ r_0 \f$ of the reference density \f$ \rho_0 \f$. */
      Real scale_height{1.0};   /**< Scale height \f$ H \f$ of the atmosphere. */
      Real planet_rate{0.0};    /**< Rotation rate \f$ \omega_E \f$ of the planet (and atmosphere). */
      bool j2_mean_inplane{false}; /**< Drop the in-plane short-period terms of \f$ J_2 \f$ (see acceleration()). */

      /**
      * Evaluate the perturbing acceleration in the inertial frame (the planet equator is the
      * \f$ xy \f$ plane). In the RTN frame \f$ (\hat{\mathbf{r}}, \hat{\mathbf{t}}, \hat{\mathbf{h}}) \f$
      * the \f$ J_2 \f$ acceleration is \f$ -\varepsilon\,[1 - 3\hat{r}_z^2,\ 2\hat{r}_z\hat{t}_z,\
      * 2\hat{r}_z\hat{h}_z] \f$, with \f$ \varepsilon = \tfrac{3}{2}J_2\mu R^2/r^4 \f$. With
      * j2_mean_inplane, the in-plane terms that oscillate at twice the orbital frequency on a circular
      * orbit, \f$ -\varepsilon\,[\tfrac{3}{2}(\hat{t}_z^2 - \hat{r}_z^2),\ 2\hat{r}_z\hat{t}_z] \f$,
      * are dropped: to first order in \f$ J_2 \f$ they cause only short-period oscillations of the
      * radius and of the phase (an along-track oscillation of amplitude \f$ \tfrac{1}{8}J_2(R/a)^2
      * \sin^2 i \f$ rad), while the secular drift of the phase and the regression of the node are
      * unchanged. This is the planning model of a constellation whose phases are held: the
      * osculating phases of satellites at different arguments of latitude oscillate differently, and
      * holding them exactly would cost a thrust of the order of \f$ \varepsilon\sin^2 i \f$.
      * \param[in] cart The Cartesian state \f$ [\mathbf{r}; \mathbf{v}] \f$.
      * \param[in] mu The gravitational parameter \f$ \mu \f$.
      * \return The perturbing acceleration.
      * \tparam T The scalar type.
      */
      template <typename T>
      Vector3T<T> acceleration(Vector6T<T> const & cart, Real const mu) const
      {
        using std::sqrt; using std::exp;
        Vector3T<T> const r{cart.template head<3>()}, v{cart.template tail<3>()};
        T const r2{r.squaredNorm()}, r_norm{sqrt(r2)}, z2{r(2)*r(2)/r2};
        Vector3T<T> a{Vector3T<T>::Zero()};
        if (this->j2 != 0.0 && !this->j2_mean_inplane) {
          T const k{-1.5*this->j2*mu*this->planet_radius*this->planet_radius/(r2*r2*r_norm)};
          a(0) += k*r(0)*(1.0 - 5.0*z2);
          a(1) += k*r(1)*(1.0 - 5.0*z2);
          a(2) += k*r(2)*(3.0 - 5.0*z2);
        } else if (this->j2 != 0.0) {
          T const eps{1.5*this->j2*mu*this->planet_radius*this->planet_radius/(r2*r2)};
          Vector3T<T> const r_hat{r/r_norm};
          Vector3T<T> const h{r.cross(v)};
          Vector3T<T> const h_hat{h/h.norm()};
          Vector3T<T> const t_hat{h_hat.cross(r_hat)};
          T const rz{r_hat(2)}, tz{t_hat(2)}, hz{h_hat(2)};
          a -= eps*((1.0 - 1.5*(rz*rz + tz*tz))*r_hat + 2.0*rz*hz*h_hat);
        }
        if (this->drag != 0.0) {
          Vector3T<T> v_r{v};
          v_r(0) += this->planet_rate*r(1);
          v_r(1) -= this->planet_rate*r(0);
          T const rho{exp(-(r_norm - this->drag_radius)/this->scale_height)};
          a -= 0.5*this->drag*rho*v_r.norm()*v_r;
        }
        return a;
      }
    };

    /**
    * \brief Sizes of the plane deployment problem.
    * \tparam C The coordinates of the satellites.
    * \tparam K The number of satellites.
    */
    template <Coordinates C, Integer K>
    struct PlaneDeploymentSizes
    {
      static constexpr Integer SATELLITE_STATES{Model<C, K>::STATES}; /**< States of the satellites. */
      static constexpr Integer SHAPE_STATES{2};                       /**< Spreading parameter and its rate. */
      static constexpr Integer CONSTRAINTS{K - 1};                    /**< Phase constraints (and multipliers). */
      static constexpr Integer N{SATELLITE_STATES + SHAPE_STATES + CONSTRAINTS}; /**< States of the DAE. */
      static constexpr Integer U{2*K + 2};                            /**< Controls. */
      static constexpr Integer M{K*Model<C, K>::INVARIANTS + CONSTRAINTS}; /**< Invariants. */
      static constexpr Integer NB{N + 3 + 2*K + 2*(K - 1)};           /**< Initial states, final shape, orbits and plane. */
      static constexpr Integer NG{2*K};                               /**< Thrust bounds and minimum radii. */
    };

    /**
    * \brief Deployment of the satellites of one orbital plane: from the release, all together in a
    * low insertion orbit, to their slots, evenly spaced on the operational orbit.
    *
    * The satellites \f$ i = 0, \ldots, K-1 \f$ are described by orbital elements with a fast angle
    * \f$ \theta_i \f$ (the true longitude in the ideal frame of the plane), and their phases are held
    * by the holonomic constraints
    * \f[ g_j(\mathbf{x}) = \theta_j - \theta_0 - \phi_j(\sigma) = 0, \qquad \phi_j(\sigma) =
    * \phi_j^a + \sigma\,(\phi_j^b - \phi_j^a), \qquad j = 1, \ldots, K-1 \text{,} \f]
    * where the phases open from the release \f$ \phi_j^a \f$ to the slots \f$ \phi_j^b \f$ as the
    * spreading parameter \f$ \sigma \f$ goes from zero to one, with \f$ \sigma'' = w \f$ (a control).
    * The phases are changed by the along-track thrust, which changes the semi-major axes and so the
    * mean motions: the constraints are enforced by along-track forces with Lagrange multipliers,
    * \f$ c_j = \lambda_j/m_j \f$ and \f$ c_0 = -\sum_j\lambda_j/m_0 \f$, so that the thrust of each
    * satellite in its RTN frame is
    * \f[ \mathbf{T}_i = [a_{r,i},\ u_t + c_i,\ a_{n,i}]^\top \text{,} \f]
    * with the controls \f$ \mathbf{u} = [u_t; a_{r,0}; \ldots; a_{r,K-1}; a_{n,0}; \ldots; a_{n,K-1};
    * w] \f$: a common along-track acceleration, and free radial and normal accelerations. The
    * perturbations of the Environment act on every satellite. Since \f$ \dot{\theta} =
    * \sqrt{\mu p}\,(w/p)^2 \f$ does not depend on the thrust, \f$ \dot{g}_j = \dot{\theta}_j -
    * \dot{\theta}_0 - (\phi_j^b - \phi_j^a)\dot{\sigma} \f$ is a function of the states, and the
    * multipliers appear in its derivative: the index-2 DAE has \f$ \dot{\mathbf{g}} = \mathbf{0} \f$
    * as algebraic equations and \f$ \mathbf{g} = \mathbf{0} \f$ as invariants.
    *
    * The cost is the thrust effort, normalized to be of order one,
    * \f$ \frac{1}{2}\int\sum_i m_i\|\mathbf{T}_i\|^2\,dt \,/\, (M T_{\max}^2 t_f) \f$ with
    * \f$ M = \sum_i m_i \f$ (see cost_scale()). The path constraints bound the thrust, \f$ \|
    * \mathbf{T}_i\|^2/T_{\max}^2 \leq 1 \f$ (also normalized), and keep the satellites above a minimum
    * radius. Since the thrust contains the multipliers, which vary within a mesh interval, its bound
    * is imposed at the stage points of the collocation, and the radius, a smooth function of the
    * states, at the nodes (see thrust_at_stages()): imposing either at both would repeat rows at the
    * nodes, which coincide with the last stage points of the Radau IIA intervals.
    *
    * The initial states are fixed (the release). At the final time the phases are the slots and at
    * rest, \f$ \sigma = 1 \f$ and \f$ \dot{\sigma} = 0 \f$, every orbit is circular, \f$ f_i = g_i = 0
    * \f$, all the orbits lie in one plane, \f$ \hat{\mathbf{h}}_j \cdot \hat{\mathbf{e}}_{0,1} = \hat{
    * \mathbf{h}}_j \cdot \hat{\mathbf{e}}_{0,2} = 0 \f$ (the normal of each orbit is orthogonal to the
    * plane of the first one), and the first satellite is on the operational orbit, \f$ p_0 = a \f$.
    * The other satellites reach it through the algebraic equations: with circular orbits and
    * \f$ \dot{\sigma} = 0 \f$, \f$ \dot{g}_j = 0 \f$ gives \f$ p_j = p_0 \f$. Imposing \f$ p_j = a \f$
    * as well would repeat \f$ K-2 \f$ of these conditions at the last node, and the NLP would lose the
    * linear independence of its constraints (LICQ) at the solution. The common plane is required
    * because J2 regresses the nodes of the orbits at rates that depend on their radii, so the
    * satellites that stay low for longer drift to other planes.
    * \tparam C The coordinates of the satellites (quaternionic elements).
    * \tparam K The number of satellites.
    */
    template <Coordinates C, Integer K>
    class PlaneDeployment : public Sandals::OptimalControlProblemAD<PlaneDeployment<C, K>, PlaneDeploymentSizes<C, K>::N,
      PlaneDeploymentSizes<C, K>::U, PlaneDeploymentSizes<C, K>::M, PlaneDeploymentSizes<C, K>::NB, PlaneDeploymentSizes<C, K>::NG>
    {
      static_assert(C == Coordinates::QUATERNIONIC, "Astro::Constellation::PlaneDeployment: the phase rate is a function of "
        "the states only with the quaternionic elements (the equinoctial true longitude also depends on the normal thrust).");

    public:
      using Sizes = PlaneDeploymentSizes<C, K>;
      using Base  = Sandals::OptimalControlProblemAD<PlaneDeployment<C, K>, Sizes::N, Sizes::U, Sizes::M, Sizes::NB, Sizes::NG>;
      template <typename T> using StateVector     = typename Base::template StateVector<T>;
      template <typename T> using ControlVector   = typename Base::template ControlVector<T>;
      template <typename T> using InvariantVector = typename Base::template InvariantVector<T>;
      template <typename T> using BoundaryVector  = typename Base::template BoundaryVector<T>;
      template <typename T> using PathVector      = typename Base::template PathVector<T>;
      using VectorF = typename Base::VectorF;
      using VectorU = typename Base::VectorU;
      using VectorX = typename Base::VectorX;
      using Phases  = Eigen::Vector<Real, K>;

      static constexpr Integer SIZE{Model<C, K>::SIZE};                   /**< States of one satellite. */
      static constexpr Integer ANGLE{Dynamics::Traits<C>::ANGLE};         /**< Index of the fast angle. */
      static constexpr Integer QUATERNION{3};                             /**< Index of the quaternion of the orbit plane. */
      static constexpr Integer SATELLITE_STATES{Sizes::SATELLITE_STATES}; /**< States of the satellites (they come first). */
      static constexpr Integer SHAPE{SATELLITE_STATES};                   /**< Index of the spreading parameter. */
      static constexpr Integer MULTIPLIERS{SHAPE + Sizes::SHAPE_STATES};  /**< Index of the first multiplier. */
      static constexpr Integer CONSTRAINTS{Sizes::CONSTRAINTS};           /**< Number of phase constraints. */

    private:
      Model<C, K>    m_model;        /**< The satellites. */
      ReferenceOrbit m_insertion;    /**< Insertion orbit (circular): plane, radius and phase of the release. */
      Real           m_radius;       /**< Radius of the operational (circular) orbit. */
      Environment    m_environment;  /**< Perturbations. */
      Phases         m_release;      /**< Phases of the satellites at the release (relative to the insertion latitude). */
      Phases         m_slots;        /**< Phases of the slots (relative to satellite 0 at the release). */
      Real           m_thrust_max;   /**< Largest thrust acceleration. */
      Real           m_radius_min;   /**< Smallest orbit radius. */
      VectorF        m_x_ini;        /**< Initial states. */
      bool           m_thrust_at_stages{true}; /**< Thrust bound at the stage points (radius at the nodes). */

    public:
      /**
      * Class constructor. The satellites start on the circular insertion orbit, at the release
      * phases (a consistent initial state, with zero multipliers).
      * \param[in] t_model The satellites.
      * \param[in] t_insertion The circular insertion orbit; its latitude is the reference of the phases.
      * \param[in] t_radius The radius of the operational circular orbit (in the same plane).
      * \param[in] t_environment The perturbations.
      * \param[in] t_release The phases of the satellites at the release.
      * \param[in] t_slots The phases of the slots (only the differences from satellite 0 matter).
      * \param[in] t_thrust_max The largest thrust acceleration.
      * \param[in] t_radius_min The smallest orbit radius.
      * \param[in] t_t_end The final time (the initial time is zero).
      */
      PlaneDeployment(Model<C, K> const & t_model, ReferenceOrbit const & t_insertion, Real const t_radius,
        Environment const & t_environment, Phases const & t_release, Phases const & t_slots, Real const t_thrust_max,
        Real const t_radius_min, Real const t_t_end)
        : Base(std::string("ConstellationPlaneDeployment") + Dynamics::Traits<C>::name(), 0.0, t_t_end),
          m_model(t_model), m_insertion(t_insertion), m_radius(t_radius), m_environment(t_environment),
          m_release(t_release), m_slots(t_slots), m_thrust_max(t_thrust_max), m_radius_min(t_radius_min)
      {
        #define CMD "Astro::Constellation::PlaneDeployment::PlaneDeployment(...): "
        ASTRO_ASSERT(std::abs(t_model.mu() - t_insertion.mu) < EPSILON_HIGH*t_model.mu(), CMD "different gravitational parameters.");
        ASTRO_ASSERT(t_radius > 0.0 && t_thrust_max > 0.0 && t_radius_min > 0.0, CMD "the radii and the thrust bound must be positive.");
        #undef CMD
        std::vector<Vector6> cart;
        for (Integer i{0}; i < K; ++i) {cart.push_back(this->circular(t_insertion.radius, t_release(i), 0.0));}
        this->m_x_ini.setZero();
        this->m_x_ini.template head<SATELLITE_STATES>() = this->m_model.states(cart);
        for (Integer i{1}; i < K; ++i) { // the release phases exactly, unwrapped relative to satellite 0
          Real const expected{this->m_x_ini(ANGLE) + t_release(i) - t_release(0)};
          this->m_x_ini(i*SIZE + ANGLE) = expected + AngleDifference(this->m_x_ini(i*SIZE + ANGLE), expected);
        }

        // Scaling: elements of order one, the spreading rate of the horizon, the multipliers and the
        // thrust of the bound
        VectorF x_nominal;
        x_nominal.template head<SATELLITE_STATES>() = this->m_model.nominal(t_radius);
        x_nominal.template segment<2>(SHAPE) << 1.0, 1.0/t_t_end;
        x_nominal.template tail<CONSTRAINTS>().setConstant(t_thrust_max);
        VectorU u_nominal;
        u_nominal.setConstant(t_thrust_max);
        u_nominal(Sizes::U - 1) = 1.0/(t_t_end*t_t_end);
        this->nominal(x_nominal, u_nominal);
      }

      /**
      * Choose where the thrust bound is imposed: at the stage points of the collocation (the default;
      * the NLP must then call Sandals::Collocation::enable_stage_path()), or at the mesh nodes. The
      * minimum radius is always imposed at the nodes.
      * \param[in] t_at_stages Whether the thrust bound is imposed at the stage points.
      */
      void thrust_at_stages(bool const t_at_stages) {this->m_thrust_at_stages = t_at_stages;}

      /**
      * \return The scale of the cost, \f$ M T_{\max}^2 t_f \f$: the physical thrust effort
      * \f$ \frac{1}{2}\int\sum_i m_i\|\mathbf{T}_i\|^2\,dt \f$ is the cost times this scale.
      */
      Real cost_scale() const
      {
        Real mass{0.0};
        for (Integer i{0}; i < K; ++i) {mass += this->m_model.mass(i);}
        return mass*this->m_thrust_max*this->m_thrust_max*(this->t_end() - this->t_ini());
      }

      /** \return The satellites model. */
      Model<C, K> const & model() const {return this->m_model;}

      /** \return The insertion orbit. */
      ReferenceOrbit const & insertion() const {return this->m_insertion;}

      /** \return The radius of the operational orbit. */
      Real radius() const {return this->m_radius;}

      /** \return The perturbations. */
      Environment const & environment() const {return this->m_environment;}

      /** \return The (consistent) initial states. */
      VectorF const & x_ini() const {return this->m_x_ini;}

      /** \return The release phases. */
      Phases const & release() const {return this->m_release;}

      /** \return The slot phases. */
      Phases const & slots() const {return this->m_slots;}

      /** \return The largest thrust acceleration. */
      Real thrust_max() const {return this->m_thrust_max;}

      /**
      * \param[in] r The radius of a circular orbit in the plane of the insertion orbit.
      * \param[in] phase The phase (argument of latitude from the insertion latitude at \f$ t = 0 \f$).
      * \param[in] rate The rate of change of the radius.
      * \return The Cartesian state of a satellite on the orbit (in the inertial frame).
      */
      Vector6 circular(Real const r, Real const phase, Real const rate = 0.0) const
      {
        ReferenceOrbit orbit{this->m_insertion};
        orbit.latitude = this->m_insertion.latitude + phase;
        orbit.radius = r;
        Vector6 cart{orbit.cartesian(0.0)};
        cart.tail<3>() += rate*cart.head<3>()/r;
        return cart;
      }

      /*\
       |  Phases
      \*/

      /**
      * \param[in] x The states.
      * \return The phase constraints \f$ g_j = \theta_j - \theta_0 - \phi_j(\sigma) \f$.
      * \tparam T The scalar type.
      */
      template <typename T>
      VectorT<T, CONSTRAINTS> constraints(StateVector<T> const & x) const
      {
        VectorT<T, CONSTRAINTS> g;
        for (Integer j{1}; j < K; ++j) {
          Real const a{this->m_release(j) - this->m_release(0)}, d{this->m_slots(j) - this->m_slots(0) - a};
          g(j - 1) = x(j*SIZE + ANGLE) - x(ANGLE) - a - x(SHAPE)*d;
        }
        return g;
      }

      /**
      * \param[in] x The states.
      * \return The rates of the phase constraints \f$ \dot{g}_j = \dot{\theta}_j - \dot{\theta}_0 -
      * (\phi_j^b - \phi_j^a)\dot{\sigma} \f$ (functions of the states only).
      * \tparam T The scalar type.
      */
      template <typename T>
      VectorT<T, CONSTRAINTS> constraints_rate(StateVector<T> const & x) const
      {
        Vector3T<T> const zero{Vector3T<T>::Zero()};
        auto const rate = [this, &x, &zero] (Integer const i) {
          Dynamics::State<C, T> const x_i{x.template segment<SIZE>(i*SIZE)};
          return Dynamics::eom<C, T>(x_i, zero, this->m_model.mu())(ANGLE);
        };
        T const rate_0{rate(0)};
        VectorT<T, CONSTRAINTS> g_dot;
        for (Integer j{1}; j < K; ++j) {
          Real const d{this->m_slots(j) - this->m_slots(0) - this->m_release(j) + this->m_release(0)};
          g_dot(j - 1) = rate(j) - rate_0 - x(SHAPE + 1)*d;
        }
        return g_dot;
      }

      /**
      * \param[in] x The states.
      * \param[in] u The controls.
      * \return The thrust accelerations of the satellites in their RTN frames (\f$ 3K \f$).
      * \tparam T The scalar type.
      */
      template <typename T>
      VectorT<T, 3*K> thrust(StateVector<T> const & x, ControlVector<T> const & u) const
      {
        VectorT<T, 3*K> thrust;
        T sum{0.0};
        for (Integer j{1}; j < K; ++j) {
          T const lambda_j{x(MULTIPLIERS + j - 1)};
          thrust(3*j + 1) = u(0) + lambda_j/this->m_model.mass(j);
          sum += lambda_j;
        }
        thrust(1) = u(0) - sum/this->m_model.mass(0);
        for (Integer i{0}; i < K; ++i) {
          thrust(3*i) = u(1 + i);
          thrust(3*i + 2) = u(1 + K + i);
        }
        return thrust;
      }

      /**
      * \param[in] x The states.
      * \return The perturbing accelerations of the satellites in the inertial frame (\f$ 3K \f$).
      * \tparam T The scalar type.
      */
      template <typename T>
      VectorT<T, 3*K> perturbations(StateVector<T> const & x) const
      {
        VectorT<T, 3*K> a;
        for (Integer i{0}; i < K; ++i) {
          a.template segment<3>(3*i) = this->m_environment.template acceleration<T>(this->m_model.template cartesian<T>(x, i), this->m_model.mu());
        }
        return a;
      }

      /*\
       |  DAE and optimal control problem (recorded by CppAD)
      \*/

      /**
      * Evaluate the residual of the DAE.
      * \param[in] x The states.
      * \param[in] x_dot The states derivatives.
      * \param[in] u The controls.
      * \return The residual.
      * \tparam T The scalar type.
      */
      template <typename T>
      StateVector<T> dae(StateVector<T> const & x, StateVector<T> const & x_dot, ControlVector<T> const & u, T const &) const
      {
        StateVector<T> F;
        F.template head<SATELLITE_STATES>() = this->m_model.template residual<T>(x, x_dot, this->thrust<T>(x, u), this->perturbations<T>(x));
        F(SHAPE) = x_dot(SHAPE) - x(SHAPE + 1);
        F(SHAPE + 1) = x_dot(SHAPE + 1) - u(Sizes::U - 1);
        F.template tail<CONSTRAINTS>() = this->constraints_rate<T>(x);
        return F;
      }

      /**
      * Evaluate the invariants: the quaternion norms (if any) and the phase constraints.
      * \param[in] x The states.
      * \return The invariants.
      * \tparam T The scalar type.
      */
      template <typename T>
      InvariantVector<T> invariants(StateVector<T> const & x, T const &) const
      {
        InvariantVector<T> h;
        constexpr Integer H{K*Model<C, K>::INVARIANTS};
        if constexpr (H > 0) {h.template head<H>() = this->m_model.template invariants<T>(x);}
        h.template tail<CONSTRAINTS>() = this->constraints<T>(x);
        return h;
      }

      /**
      * Evaluate the running cost, the normalized thrust effort \f$ \frac{1}{2}\sum_i m_i\|\mathbf{T}_i
      * \|^2 / (M T_{\max}^2 t_f) \f$ (see cost_scale()).
      * \param[in] x The states.
      * \param[in] u The controls.
      * \return The running cost.
      * \tparam T The scalar type.
      */
      template <typename T>
      T running_cost(StateVector<T> const & x, ControlVector<T> const & u, T const &) const
      {
        VectorT<T, 3*K> const thrust{this->thrust<T>(x, u)};
        T cost{0.0};
        for (Integer i{0}; i < K; ++i) {cost += this->m_model.mass(i)*thrust.template segment<3>(3*i).squaredNorm();}
        return 0.5*cost/this->cost_scale();
      }

      /**
      * Evaluate the boundary conditions: the initial states; at the final time the slots at rest
      * (\f$ \sigma = 1 \f$, \f$ \dot{\sigma} = 0 \f$), circular orbits (\f$ f_i = g_i = 0 \f$), and the
      * first satellite on the operational orbit (\f$ p_0 = a \f$; the others follow from the DAE), and
      * one common plane (the normals of the other orbits orthogonal to the plane of the first one).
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
        b(Sizes::N)     = x_end(SHAPE) - T(1.0);           // final slots
        b(Sizes::N + 1) = x_end(SHAPE + 1);                // at rest in the slots
        b(Sizes::N + 2) = x_end(0) - T(this->m_radius);    // first satellite on the operational orbit
        for (Integer i{0}; i < K; ++i) {                   // circular orbits (p_j = p_0 follows from the DAE)
          b(Sizes::N + 3 + 2*i) = x_end(i*SIZE + 1);
          b(Sizes::N + 4 + 2*i) = x_end(i*SIZE + 2);
        }
        Matrix3T<T> const frame_0{Conversions::quaternion_to_rotation<T>(x_end.template segment<4>(QUATERNION))};
        for (Integer j{1}; j < K; ++j) {                   // one plane: normal_j orthogonal to the plane of satellite 0
          Vector3T<T> const normal_j{Conversions::quaternion_to_rotation<T>(x_end.template segment<4>(j*SIZE + QUATERNION)).col(2)};
          b(Sizes::N + 3 + 2*K + 2*(j - 1))     = normal_j.dot(frame_0.col(0));
          b(Sizes::N + 4 + 2*K + 2*(j - 1))     = normal_j.dot(frame_0.col(1));
        }
        return b;
      }

      /**
      * Evaluate the path constraints: the squared thrust of each satellite relative to the bound,
      * \f$ \|\mathbf{T}_i\|^2/T_{\max}^2 \f$, and the radius of each satellite.
      * \param[in] x The states.
      * \param[in] u The controls.
      * \return The path constraints.
      * \tparam T The scalar type.
      */
      template <typename T>
      PathVector<T> path(StateVector<T> const & x, ControlVector<T> const & u, T const &) const
      {
        VectorT<T, 3*K> const thrust{this->thrust<T>(x, u)};
        PathVector<T> g;
        for (Integer i{0}; i < K; ++i) {
          g(i) = thrust.template segment<3>(3*i).squaredNorm()/(this->m_thrust_max*this->m_thrust_max);
          g(K + i) = this->m_model.template cartesian<T>(x, i).template head<3>().norm();
        }
        return g;
      }

      /** \return The lower bounds of the path constraints at the nodes: the minimum radius. */
      VectorX path_constraints_lower() const override
      {
        VectorX g(Sizes::NG);
        g.head(K).setConstant(-INFTY);
        g.tail(K).setConstant(this->m_radius_min);
        return g;
      }

      /** \return The upper bounds of the path constraints at the nodes: the thrust, unless at the stage points. */
      VectorX path_constraints_upper() const override
      {
        VectorX g(Sizes::NG);
        g.head(K).setConstant(this->m_thrust_at_stages ? INFTY : 1.0);
        g.tail(K).setConstant(INFTY);
        return g;
      }

      /** \return The lower bounds of the path constraints at the stage points: none. */
      VectorX stage_path_constraints_lower() const override {return VectorX::Constant(Sizes::NG, -INFTY);}

      /** \return The upper bounds of the path constraints at the stage points: the thrust, if imposed there. */
      VectorX stage_path_constraints_upper() const override
      {
        VectorX g{VectorX::Constant(Sizes::NG, INFTY)};
        if (this->m_thrust_at_stages) {g.head(K).setConstant(1.0);}
        return g;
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

  } // namespace Constellation

} // namespace Astro

#endif // ASTRO_CONSTELLATION_HH
