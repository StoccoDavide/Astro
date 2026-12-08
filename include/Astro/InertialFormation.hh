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

#ifndef ASTRO_INERTIAL_FORMATION_HH
#define ASTRO_INERTIAL_FORMATION_HH

#include "Astro/Constellation.hh"
#include "Astro/Ephemeris.hh"

namespace Astro
{

  namespace Formation
  {

    /**
    * \brief How the inertial alignment of InertialAlignment is enforced.
    */
    enum class Treatment : Integer {
      DAE     = 0, /**< Index-2 DAE: Lagrange multipliers (internal force), the constraint rate as algebraic equation. */
      NODES   = 1, /**< ODE with the alignment as path equalities at the mesh nodes. */
      PENALTY = 2  /**< ODE with a quadratic penalty of the alignment in the cost. */
    };

    /**
    * \brief The thrust cost of InertialAlignment.
    */
    enum class Objective : Integer {
      ENERGY = 0, /**< Energy: \f$ \int (m_C\|\mathbf{a}_C\|^2 + m_O\|\mathbf{a}_O\|^2)\,dt \f$. */
      FUEL   = 1  /**< Fuel: \f$ \int (m_C\|\mathbf{a}_C\|_1 + m_O\|\mathbf{a}_O\|_1)\,dt \f$, one thruster pair per inertial axis. */
    };

    /**
    * \brief Data of a two-spacecraft inertial formation with switched alignment phases.
    */
    struct AlignmentData
    {
      Real baseline{1.0};          /**< Nominal baseline \f$ L_0 \f$. */
      Real resized{1.0};           /**< Baseline \f$ L_1 \f$ after the shrink of the resize. */
      Real mass_c{1.0};            /**< Mass of the coronagraph spacecraft \f$ m_C \f$ (reference). */
      Real mass_o{1.0};            /**< Mass of the occulter spacecraft \f$ m_O \f$. */
      Real force_c{INFTY};         /**< Largest thrust force of the coronagraph spacecraft. */
      Real force_o{INFTY};         /**< Largest thrust force of the occulter spacecraft. */
      Real distance_min{0.0};      /**< Smallest separation. */
      Real distance_max{INFTY};    /**< Largest separation. */
      Real regularization{1.0};    /**< Weight \f$ \varepsilon \f$ of the controls acting on nothing (they vanish at the optimum for any weight). */
      Real penalty{1.0e4};         /**< Weight \f$ \rho \f$ of the penalty (Treatment::PENALTY). */
      Real fuel_quadratic{1.0e-2}; /**< Weight of the energy cost added to the fuel cost (Objective::FUEL), which keeps the controls determined on the arcs where the thrust is off. */
      Real c_nominal{1.0};         /**< Typical change of the coronagraph's states (variable scaling). */
      Real trust{INFTY};           /**< Relative box on the elements p, f, g of the coronagraph around their initial values. */
      std::vector<std::pair<Real, Real>> science; /**< Science windows, where the alignment holds. */
      bool entry_rate{true}; /**< Impose a zero alignment rate at the first node of each science window. */
      bool mixed_at_stages{false}; /**< The thrust bounds (mixed constraints) at the stage points only (the separation, a pure state constraint, is always at the nodes): the transcription must impose the path constraints at the stage points. */
      std::array<std::pair<Real, Real>, 2> resize{{{-2.0, -1.0}, {-2.0, -1.0}}}; /**< Shrink and expand windows. */
    };

    /**
    * \brief Sizes of the inertial alignment problem.
    * \tparam C The coordinates of the spacecraft.
    * \tparam X The treatment of the alignment.
    * \tparam K The thrust cost.
    */
    template <Coordinates C, Treatment X, Objective K = Objective::ENERGY>
    struct InertialAlignmentSizes
    {
      static constexpr Integer S{Dynamics::Traits<C>::SIZE};             /**< States of one spacecraft. */
      static constexpr Integer H{Dynamics::Traits<C>::INVARIANTS};       /**< Invariants of one spacecraft. */
      static constexpr Integer SHAPE_STATES{4};                          /**< Two resize parameters and their rates. */
      static constexpr Integer ALGEBRAIC{X == Treatment::DAE ? 3 : 0};   /**< Multipliers (internal force). */
      static constexpr Integer N{2*S + SHAPE_STATES + ALGEBRAIC};        /**< States. */
      static constexpr Integer ENTRY{X == Treatment::PENALTY ? 8 : 11};  /**< Index of the dummy control of the entry rate. */
      static constexpr Integer FUEL{ENTRY + 3};                          /**< Index of the thrust bounds of the fuel cost (Objective::FUEL). */
      static constexpr Integer U{FUEL + (K == Objective::FUEL ? 6 : 0)}; /**< Controls (with the dummy controls of the entry and node equalities). */
      static constexpr Integer M{2*H + ALGEBRAIC};                       /**< Invariants. */
      static constexpr Integer NB{N + 4};                                /**< Initial states and final resize. */
      static constexpr Integer NG0{X == Treatment::PENALTY ? 5 : 8};     /**< Thrust bounds, entry rate, and alignment (entry or nodes). */
      static constexpr Integer NG{NG0 + (K == Objective::FUEL ? 12 : 0)}; /**< With the two sides of the thrust bounds of the fuel cost. */
      static constexpr Integer NQ{1};                                    /**< Pure state constraints: the separation. */
    };

    /**
    * \brief Two spacecraft (a coronagraph C and an occulter O) that hold an inertial alignment
    * along the Sun direction in science windows, and fly freely in between: a solar coronagraph
    * formation of the PROBA-3 class, on an eccentric orbit.
    *
    * In the science windows the occulter must be at the baseline \f$ L(\sigma) \f$ from the
    * coronagraph along the Sun direction \f$ \hat{\mathbf{s}}(t) \f$ (inertial frame):
    * \f[ \mathbf{g}(\mathbf{x}, t) = \big(\mathbf{r}_O - \mathbf{r}_C - L(\sigma)\,\hat{\mathbf{s}}(t)
    * \big)/L_0 = \mathbf{0}, \qquad L(\sigma) = L_0 + \sigma_1(L_1 - L_0) + \sigma_2(L_0 - L_1)
    * \text{,} \f]
    * where \f$ \sigma_1 \f$ (shrink) and \f$ \sigma_2 \f$ (expand) move only in their windows,
    * \f$ \sigma_s'' = \chi_s(t)\,w_s \f$, and are at rest at one at the final time (as in
    * MultistageMorphing). The indicator \f$ \chi(t) \f$ is one in the science windows. With the
    * Treatment::DAE, the internal force \f$ \boldsymbol{\lambda} \f$ (an algebraic state) acts as an
    * action-reaction pair with the relative force \f$ \boldsymbol{\eta} \f$ of free flight,
    * \f[ \mathbf{a}_C = \mathbf{u} - \frac{\boldsymbol{\lambda} + (1-\chi)\boldsymbol{\eta}}{m_C},
    * \qquad \mathbf{a}_O = \mathbf{u} + \frac{\boldsymbol{\lambda} + (1-\chi)\boldsymbol{\eta}}{m_O}
    * \text{,} \f]
    * and the algebraic equation is \f$ \chi\dot{\mathbf{g}} + (1-\chi)\boldsymbol{\lambda}/\lambda_s =
    * \mathbf{0} \f$: the index-2 formation DAE in science, \f$ \boldsymbol{\lambda} = \mathbf{0} \f$
    * (index 1) in free flight. The invariants, projected at the mesh nodes, are the quaternion norms
    * (the occulter's relative to the coronagraph's, see invariants()) and \f$ \chi\mathbf{g} + (1 -
    * \chi)\boldsymbol{\lambda}/\lambda_s \f$. The first node of a science window belongs to the free
    * flight before it: there the formation must reach the alignment by itself (the end of the
    * acquisition), through the path equalities \f$ \mathbf{g} = \mathbf{0} \f$ and \f$
    * \dot{\mathbf{g}} = \mathbf{0} \f$ at that node, a consistent start of the index-2 DAE. (Were
    * the alignment an invariant at that node, the projection would move the occulter onto it for
    * free, by as much as the acquisition misses it.) With Treatment::NODES and
    * Treatment::PENALTY the spacecraft are free (an ODE, with the inertial thrust accelerations as
    * controls), and the alignment is a path equality at the nodes of the windows (with a dummy control
    * elsewhere, so that the constraint rows never vanish) or the penalty \f$ \rho\chi\|\mathbf{g}\|^2
    * \f$ in the cost. The separation is a pure state constraint, imposed at the nodes.
    *
    * The cost is \f$ \int (m_C\|\mathbf{a}_C\|^2 + m_O\|\mathbf{a}_O\|^2)\,dt \f$, divided by the
    * cost of the occulter at its largest force over the horizon (see cost_scale()), or, with
    * Objective::FUEL, the fuel \f$ \int (m_C\|\mathbf{a}_C\|_1 + m_O\|\mathbf{a}_O\|_1)\,dt \f$
    * (see fuel_cost()) plus a small multiple of it, plus the
    * regularization \f$ \varepsilon \f$ of the controls that act on nothing (\f$ \boldsymbol{\eta} \f$
    * in science, \f$ w_s \f$ outside their windows, the dummy controls of the switched path
    * equalities): these controls affect nothing else, so they
    * vanish at the optimum for any weight, and the weight (one, in the units of the cost) only keeps
    * the Hessian well conditioned; with a tiny weight IPOPT takes huge steps along them. The path constraints bound the thrust forces of
    * both spacecraft, the state constraint the separation. The perturbations of a Constellation::Environment act on both.
    * A resize window outside the horizon is not used: its parameter is decoupled from the formation
    * (the baseline ignores it) and driven by its control over the whole horizon, with the
    * regularization, back to zero at the final time (so that the final conditions do not repeat the
    * initial ones).
    *
    * The controls are \f$ [\mathbf{u}; \boldsymbol{\eta}; w_1; w_2; \mathbf{v}_g; \mathbf{v}_{\dot{g}}] \f$:
    * the common thrust acceleration, the relative force, the resize controls, and the dummy controls of
    * the alignment equality (at the entry nodes, or at all the science nodes for Treatment::NODES) and
    * of the entry rate (none of them for Treatment::PENALTY but the entry rate), followed, with
    * Objective::FUEL, by the thrust bounds \f$ \mathbf{s}_C, \mathbf{s}_O \geq \mathbf{0} \f$.
    *
    * The fuel is not smooth in the thrust, and the thrust of the DAE contains the multipliers, which
    * are not controls: the absolute values cannot be split into controls. Each one is bounded instead
    * by a slack control, \f$ -s_{C,i} \leq a_{C,i}/\bar{a}_C \leq s_{C,i} \f$ (scaled by the largest
    * acceleration \f$ \bar{a}_C = F_C/m_C \f$, and likewise for the occulter), and the cost is
    * linear in the slacks, which equal the absolute values at the optimum: the controls are exactly
    * zero on the arcs where a thruster is off. The two sides are mixed constraints (they contain the
    * controls and the multipliers), imposed at the stage points only (see stage_path_constraints_lower()),
    * where the multipliers and the controls of the same interval meet; since the controls are
    * piecewise constant, the slack bounds the largest absolute value over the stages of each interval.
    *
    * The states are \f$ [\mathbf{x}_C; \mathbf{d}; \sigma_1; \dot{\sigma}_1; \sigma_2;
    * \dot{\sigma}_2; \boldsymbol{\lambda}] \f$, where the occulter is described by its scaled offset
    * \f$ \mathbf{d} = (\mathbf{x}_O - \mathbf{x}_C)/L_0 \f$ from the coronagraph (see absolute()).
    * \tparam C The coordinates of the spacecraft.
    * \tparam X The treatment of the alignment.
    * \tparam K The thrust cost.
    */
    template <Coordinates C, Treatment X = Treatment::DAE, Objective K = Objective::ENERGY>
    class InertialAlignment : public Sandals::OptimalControlProblemAD<InertialAlignment<C, X, K>, InertialAlignmentSizes<C, X, K>::N,
      InertialAlignmentSizes<C, X, K>::U, InertialAlignmentSizes<C, X, K>::M, InertialAlignmentSizes<C, X, K>::NB, InertialAlignmentSizes<C, X, K>::NG,
      InertialAlignmentSizes<C, X, K>::NQ>
    {
    public:
      using Sizes = InertialAlignmentSizes<C, X, K>;
      using Base  = Sandals::OptimalControlProblemAD<InertialAlignment<C, X, K>, Sizes::N, Sizes::U, Sizes::M, Sizes::NB, Sizes::NG, Sizes::NQ>;
      template <typename T> using StateVector     = typename Base::template StateVector<T>;
      template <typename T> using ControlVector   = typename Base::template ControlVector<T>;
      template <typename T> using InvariantVector = typename Base::template InvariantVector<T>;
      template <typename T> using BoundaryVector  = typename Base::template BoundaryVector<T>;
      template <typename T> using PathVector      = typename Base::template PathVector<T>;
      template <typename T> using StateConstraintVector = typename Base::template StateConstraintVector<T>;
      using VectorF = typename Base::VectorF;
      using VectorU = typename Base::VectorU;
      using VectorX = typename Base::VectorX;

      static constexpr Integer S{Sizes::S};                       /**< States of one spacecraft. */
      static constexpr Integer SHAPE{2*S};                        /**< Index of the first resize parameter. */
      static constexpr Integer FAST_ANGLE{S - 1};                 /**< Index of the fast angle (quaternionic elements). */
      static constexpr Integer MULTIPLIERS{2*S + 4};              /**< Index of the multipliers (DAE only). */
      static constexpr bool    DAE{X == Treatment::DAE};          /**< The alignment is held by multipliers. */
      static constexpr bool    FUEL{K == Objective::FUEL};        /**< The cost is the fuel. */
      static constexpr Integer ENTRY{Sizes::ENTRY};               /**< Index of the dummy control of the entry rate. */
      static constexpr Integer SLACKS{Sizes::FUEL};               /**< Index of the thrust bounds of the fuel cost. */
      static constexpr Integer FUEL_ROWS{Sizes::NG0};             /**< Index of the path constraints of the fuel cost. */

    private:
      Model<C, 2>                  m_model;       /**< The two spacecraft (C first). */
      AlignmentData                m_data;        /**< Mission data. */
      Ephemeris::SunAnalytic       m_sun;         /**< Sun direction. */
      Constellation::Environment   m_environment; /**< Perturbations. */
      Real                         m_lambda_scale; /**< Scale of the internal force. */
      Real                         m_epsilon;     /**< Scale \f$ \varepsilon = L_0 \f$ of the relative states. */
      VectorF                      m_x_ini;       /**< Initial states. */

    public:
      /**
      * Class constructor.
      * \param[in] t_data The mission data (masses, bounds, windows).
      * \param[in] t_sun The Sun direction.
      * \param[in] t_environment The perturbations.
      * \param[in] t_cart_c The initial Cartesian state of the coronagraph spacecraft.
      * \param[in] t_cart_o The initial Cartesian state of the occulter spacecraft.
      * \param[in] t_t_end The final time (the initial time is zero).
      */
      InertialAlignment(AlignmentData const & t_data, Ephemeris::SunAnalytic const & t_sun, Constellation::Environment const & t_environment,
        Vector6 const & t_cart_c, Vector6 const & t_cart_o, Real const t_t_end)
        : Base(std::string("InertialAlignment") + Dynamics::Traits<C>::name() + std::to_string(static_cast<Integer>(X)), 0.0, t_t_end),
          m_model(1.0, Vector2(t_data.mass_c, t_data.mass_o)), m_data(t_data), m_sun(t_sun), m_environment(t_environment),
          m_lambda_scale(t_data.force_o), m_epsilon(t_data.baseline)
      {
        this->m_x_ini.setZero();
        this->m_x_ini.template head<2*S>() = this->relative(this->m_model.states({t_cart_c, t_cart_o}));

        // Scaling: elements of order one, the resize rates and accelerations of a smooth step over
        // each window (peaks 1.5/h and 6/h^2), controls at the forces of the occulter bound. The
        // multipliers keep a nominal of one: the stage equations are scaled as the states, and their
        // algebraic rows are the alignment rate (of order one, in baselines), whose rounding floor of
        // about 5e-10 a nominal of F_O would amplify thirty times, above a tolerance of 1e-9
        VectorF x_nominal{VectorF::Ones()};
        x_nominal.template head<S>() = t_data.c_nominal*this->m_model.nominal(1.0).template head<S>();
        x_nominal.template segment<S>(S).setConstant(10.0); // offsets of up to 15 km, in baselines
        VectorU u_nominal{VectorU::Ones()};
        for (Integer s{0}; s < 2; ++s) {
          Real const h{std::max(t_data.resize[s].second - t_data.resize[s].first, 1.0e-3)};
          x_nominal(SHAPE + 2*s + 1) = 1.0/h;
          u_nominal(6 + s) = 6.0/(h*h);
        }
        u_nominal.template head<6>().setConstant(t_data.force_o/t_data.mass_o);
        if constexpr (DAE) {u_nominal.template segment<3>(3).setConstant(t_data.force_o);}
        this->nominal(x_nominal, u_nominal);

        // Bounds. The coronagraph's elements p, f, g within a box around their initial values (a trust
        // region: the relative equations depend on the coronagraph's orbit only to second order, so
        // the linearized problem barely resists moving it, and without the box IPOPT tries steps of
        // tens of thousands of kilometres); the offsets within two thousand baselines; the forces and
        // the accelerations within the coronagraph's thrust
        VectorF x_lo{VectorF::Constant(-INFTY)}, x_up{VectorF::Constant(INFTY)};
        if constexpr (C != Coordinates::CARTESIAN) {
          if (std::isfinite(t_data.trust)) {
            for (Integer k{0}; k < 3; ++k) {
              Real const v{this->m_x_ini(k)}, w{t_data.trust*std::max(std::abs(v), 1.0)};
              x_lo(k) = v - w; x_up(k) = v + w;
            }
          }
        }
        x_lo.template segment<S>(S).setConstant(-2000.0);
        x_up.template segment<S>(S).setConstant(2000.0);
        VectorU u_lo{VectorU::Constant(-INFTY)}, u_up{VectorU::Constant(INFTY)};
        if (std::isfinite(t_data.force_c)) {
          Real const f{2.0*t_data.force_c};
          if constexpr (DAE) {
            x_lo.template tail<3>().setConstant(-f); x_up.template tail<3>().setConstant(f);
            u_lo.template head<3>().setConstant(-f/t_data.mass_c); u_up.template head<3>().setConstant(f/t_data.mass_c);
            u_lo.template segment<3>(3).setConstant(-f); u_up.template segment<3>(3).setConstant(f);
          } else {
            u_lo.template head<3>().setConstant(-f/t_data.mass_c); u_up.template head<3>().setConstant(f/t_data.mass_c);
            u_lo.template segment<3>(3).setConstant(-f/t_data.mass_o); u_up.template segment<3>(3).setConstant(f/t_data.mass_o);
          }
        }
        if constexpr (FUEL) {u_lo.template tail<6>().setZero();} // the thrust bounds, in units of the largest accelerations
        this->x_bounds(x_lo, x_up);
        this->u_bounds(u_lo, u_up);
      }

      /** \return The spacecraft model (coronagraph first). */
      Model<C, 2> const & model() const {return this->m_model;}

      /** \return The mission data. */
      AlignmentData const & data() const {return this->m_data;}

      /** \return The Sun direction. */
      Ephemeris::SunAnalytic const & sun() const {return this->m_sun;}

      /** \return The perturbations. */
      Constellation::Environment const & environment() const {return this->m_environment;}

      /** \return The initial states. */
      VectorF const & x_ini() const {return this->m_x_ini;}

      /*\
       |  Relative states
      \*/

      /**
      * The occulter is described by the offset of its states from those of the coronagraph, scaled
      * by \f$ \varepsilon = L_0 \f$: \f$ \mathbf{d} = (\mathbf{x}_O - \mathbf{x}_C)/\varepsilon \f$
      * (of order one to a hundred). The formation lives at \f$ 4\cdot10^{-6} \f$ of the orbit: with
      * absolute states, every Newton step of the occulter would have to resolve a difference of
      * \f$ 10^{-6} \f$ between two vectors of order one.
      * \param[in] x The states.
      * \return The absolute states \f$ [\mathbf{x}_C; \mathbf{x}_C + \varepsilon\mathbf{d}] \f$.
      * \tparam T The scalar type.
      */
      template <typename T>
      VectorT<T, 2*S> absolute(StateVector<T> const & x) const
      {
        VectorT<T, 2*S> y;
        y.template head<S>() = x.template head<S>();
        if constexpr (C == Coordinates::QUATERNIONIC) {y(FAST_ANGLE) -= this->whole_turns<T>(x(FAST_ANGLE));}
        y.template tail<S>() = y.template head<S>() + T(this->m_epsilon)*x.template segment<S>(S);
        return y;
      }

      /**
      * The whole turns of the unwrapped fast angle \f$ \theta \f$ (from its initial value), which the
      * absolute states drop. The equations of motion depend on \f$ \theta \f$ only through its sine
      * and cosine, but the occulter's angle \f$ \theta + \varepsilon d_\theta \f$ is rounded relative
      * to \f$ |\theta| \f$, and the relative equations divide that rounding by \f$ \varepsilon \f$:
      * after two orbits the constraints would carry a rounding noise of about 1e-8. With the angle
      * within half a turn of zero, the noise does not grow with the orbits. (A sum of steps over
      * the turns of the horizon, recorded as conditional expressions, whose derivative is zero.)
      * \param[in] theta The fast angle.
      * \return The multiple of \f$ 2\pi \f$ to subtract.
      * \tparam T The scalar type.
      */
      template <typename T>
      T whole_turns(T const & theta) const
      {
        Real const turn_0{2.0*PI*std::round(this->m_x_ini(FAST_ANGLE)/(2.0*PI))}; // the initial turn
        Integer const turns{static_cast<Integer>(std::ceil((this->t_end() - this->t_ini())/(2.0*PI))) + 2};
        T shift{turn_0};
        for (Integer k{1}; k <= turns; ++k) {
          T const step{2.0*PI}, zero{0.0}, edge{turn_0 + (2*k - 1)*PI};
          if constexpr (std::is_same_v<T, Real>) {shift += theta > edge ? step : zero;}
          else {shift += CppAD::CondExpGt(theta, edge, step, zero);}
        }
        return shift;
      }

      /**
      * \param[in] y The absolute states of the two spacecraft.
      * \return The states of the problem \f$ [\mathbf{x}_C; \mathbf{d}] \f$ (the fast angles of
      * the two spacecraft are taken within half a turn of each other).
      */
      VectorT<Real, 2*S> relative(VectorT<Real, 2*S> const & y) const
      {
        VectorT<Real, 2*S> x;
        x.template head<S>() = y.template head<S>();
        VectorT<Real, S> d{y.template tail<S>() - y.template head<S>()};
        constexpr Integer ANGLE{Dynamics::Traits<C>::ANGLE};
        if constexpr (ANGLE >= 0) {d(ANGLE) = AngleDifference(y(S + ANGLE), y(ANGLE));}
        x.template tail<S>() = d/this->m_epsilon;
        return x;
      }

      /**
      * \param[in] x The states.
      * \param[in] i The spacecraft (0 for the coronagraph, 1 for the occulter).
      * \return The Cartesian state of the spacecraft.
      * \tparam T The scalar type.
      */
      template <typename T>
      Vector6T<T> cartesian(StateVector<T> const & x, Integer const i) const
      {
        return this->m_model.template cartesian<T>(this->absolute<T>(x), i);
      }

      /*\
       |  Phases
      \*/

      /**
      * Indicator of a union of windows.
      * \param[in] t The time.
      * \param[in] windows The windows.
      * \param[in] closed Whether the windows are closed (nodes) or open at the left (stage points).
      * \return One inside the windows, zero outside.
      * \tparam T The scalar type.
      */
      template <typename T>
      T indicator(T const & t, std::vector<std::pair<Real, Real>> const & windows, bool const closed) const
      {
        Real const tol{1.0e-9*this->t_end()};
        T chi{0.0};
        for (auto const & [a, b] : windows) {
          T const lo{closed ? a - tol : a + tol}, hi{b + tol}, one{1.0}, zero{0.0};
          if constexpr (std::is_same_v<T, Real>) {chi += (t > lo && t <= hi) ? one : zero;}
          else {chi += CppAD::CondExpGt(t, lo, CppAD::CondExpLe(t, hi, one, zero), zero);}
        }
        return chi;
      }

      /** \param[in] t The time. \return The science indicator \f$ \chi(t) \f$ (stage points). \tparam T The scalar type. */
      template <typename T> T science(T const & t) const {return this->indicator<T>(t, this->m_data.science, false);}

      /** \param[in] t The time. \return The science indicator of the nodes (closed windows). \tparam T The scalar type. */
      template <typename T> T science_node(T const & t) const {return this->indicator<T>(t, this->m_data.science, true);}

      /** \param[in] t The time. \return One at the first node of a science window, zero elsewhere. \tparam T The scalar type. */
      template <typename T>
      T entry(T const & t) const
      {
        std::vector<std::pair<Real, Real>> starts;
        for (auto const & w : this->m_data.science) {if (w.first > 0.0) {starts.push_back({w.first, w.first});}}
        return this->indicator<T>(t, starts, true);
      }

      /** \param[in] s The resize stage. \return True if its window is inside the horizon. */
      bool resize_active(Integer const s) const
      {
        auto const & [a, b] = this->m_data.resize[s];
        return b > a && a >= 0.0 && b <= this->t_end();
      }

      /**
      * \param[in] s The resize stage. \param[in] t The time.
      * \return The indicator \f$ \chi_s(t) \f$ of its window (one over the whole horizon if the window
      * is outside it, see the class description).
      * \tparam T The scalar type.
      */
      template <typename T>
      T resizing(Integer const s, T const & t) const
      {
        return this->resize_active(s) ? this->indicator<T>(t, {this->m_data.resize[s]}, false) : T(1.0);
      }

      /**
      * \param[in] s The resize stage. \param[in] t The time.
      * \return The weight of the regularization of its control: one outside its window, and everywhere
      * if the window is outside the horizon.
      * \tparam T The scalar type.
      */
      template <typename T>
      T resize_regularization(Integer const s, T const & t) const
      {
        return this->resize_active(s) ? T(1.0) - this->resizing<T>(s, t) : T(1.0);
      }

      /*\
       |  Geometry
      \*/

      /**
      * \param[in] x The states.
      * \param[in] i The shape state (0 and 1: the first resize parameter and its rate, 2 and 3: the second).
      * \return The shape state, or zero if its resize window is outside the horizon (its parameter is
      * then decoupled from the formation, see the class description).
      * \tparam T The scalar type.
      */
      template <typename T>
      T shape(StateVector<T> const & x, Integer const i) const
      {
        return this->resize_active(i/2) ? x(SHAPE + i) : T(0.0);
      }

      /** \param[in] x The states. \return The baseline \f$ L(\sigma) \f$. \tparam T The scalar type. */
      template <typename T>
      T baseline(StateVector<T> const & x) const
      {
        Real const d{this->m_data.resized - this->m_data.baseline};
        return this->m_data.baseline + (this->shape<T>(x, 0) - this->shape<T>(x, 2))*d;
      }

      /**
      * \param[in] x The states.
      * \param[in] t The time.
      * \return The alignment constraint \f$ \mathbf{g} \f$ (scaled by \f$ L_0 \f$).
      * \tparam T The scalar type.
      */
      template <typename T>
      Vector3T<T> alignment(StateVector<T> const & x, T const & t) const
      {
        Vector3T<T> const r_c{this->template cartesian<T>(x, 0).template head<3>()};
        Vector3T<T> const r_o{this->template cartesian<T>(x, 1).template head<3>()};
        return (r_o - r_c - this->baseline<T>(x)*this->m_sun.template direction<T>(t))*T(1.0/this->m_data.baseline);
      }

      /**
      * \param[in] x The states.
      * \param[in] t The time.
      * \return The time derivative of the alignment constraint \f$ \dot{\mathbf{g}} \f$ (scaled).
      * \tparam T The scalar type.
      */
      template <typename T>
      Vector3T<T> alignment_rate(StateVector<T> const & x, T const & t) const
      {
        Vector3T<T> const v_c{this->template cartesian<T>(x, 0).template tail<3>()};
        Vector3T<T> const v_o{this->template cartesian<T>(x, 1).template tail<3>()};
        T const L_dot{(this->shape<T>(x, 1) - this->shape<T>(x, 3))*(this->m_data.resized - this->m_data.baseline)};
        return (v_o - v_c - L_dot*this->m_sun.template direction<T>(t) - this->baseline<T>(x)*this->m_sun.template rate<T>(t))
          *T(1.0/this->m_data.baseline);
      }

      /**
      * \param[in] x The states.
      * \param[in] u The controls.
      * \param[in] t The time.
      * \return The inertial thrust accelerations \f$ [\mathbf{a}_C; \mathbf{a}_O] \f$.
      * \tparam T The scalar type.
      */
      template <typename T>
      Vector6T<T> accelerations(StateVector<T> const & x, ControlVector<T> const & u, T const & t) const
      {
        Vector6T<T> a;
        if constexpr (DAE) {
          Vector3T<T> const force{x.template tail<3>() + (1.0 - this->science<T>(t))*u.template segment<3>(3)};
          a.template head<3>() = u.template head<3>() - force*T(1.0/this->m_data.mass_c);
          a.template tail<3>() = u.template head<3>() + force*T(1.0/this->m_data.mass_o);
        } else {
          a = u.template head<6>();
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
      * \param[in] t The time.
      * \return The residual.
      * \tparam T The scalar type.
      */
      template <typename T>
      StateVector<T> dae(StateVector<T> const & x, StateVector<T> const & x_dot, ControlVector<T> const & u, T const & t) const
      {
        Vector6T<T> const a{this->accelerations<T>(x, u, t)};
        VectorT<T, 6> c;
        for (Integer i{0}; i < 2; ++i) {
          c.template segment<3>(3*i) = a.template segment<3>(3*i)
            + this->m_environment.template acceleration<T>(this->template cartesian<T>(x, i), 1.0);
        }
        // Equations of motion: the coronagraph, and the occulter offset from the difference of the two
        // vector fields, d' = (f(x_O) - f(x_C))/epsilon
        VectorT<T, 2*S> const y{this->absolute<T>(x)};
        auto const field = [&y, &c] (Integer const i) {
          Dynamics::State<C, T> const x_i{y.template segment<S>(i*S)};
          Vector6T<T> const cart{Dynamics::to_cartesian<C, T>(x_i, 1.0)};
          Matrix3T<T> const rtn{Conversions::rtn_frame<T>(cart.template head<3>(), cart.template tail<3>())};
          Vector3T<T> const a_i{rtn.transpose()*c.template segment<3>(3*i)};
          return Dynamics::eom<C, T>(x_i, a_i, 1.0);
        };
        VectorT<T, S> const f_c{field(0)}, f_o{field(1)};
        StateVector<T> F;
        F.template head<S>() = x_dot.template head<S>() - f_c;
        F.template segment<S>(S) = x_dot.template segment<S>(S) - (f_o - f_c)*T(1.0/this->m_epsilon);
        for (Integer s{0}; s < 2; ++s) {
          F(SHAPE + 2*s) = x_dot(SHAPE + 2*s) - x(SHAPE + 2*s + 1);
          F(SHAPE + 2*s + 1) = x_dot(SHAPE + 2*s + 1) - this->resizing<T>(s, t)*u(6 + s);
        }
        if constexpr (DAE) {
          T const chi{this->science<T>(t)};
          F.template tail<3>() = chi*this->alignment_rate<T>(x, t) + (1.0 - chi)*T(1.0/this->m_lambda_scale)*x.template tail<3>();
        }
        return F;
      }

      /**
      * Evaluate the invariants: the quaternion norms (if any) and, for the DAE, the switched
      * alignment \f$ \chi_n\mathbf{g} + (1-\chi_n)\boldsymbol{\lambda}/\lambda_s \f$.
      *
      * The norm of the occulter's quaternion \f$ \mathbf{q}_O = \mathbf{q}_C + \varepsilon
      * \mathbf{d}_q \f$ is taken relative to the coronagraph's, as the equations of motion of the
      * offset: \f$ (\|\mathbf{q}_O\|^2 - \|\mathbf{q}_C\|^2)/\varepsilon = 2\,\mathbf{q}_C \cdot
      * \mathbf{d}_q + \varepsilon\|\mathbf{d}_q\|^2 \f$ (the same manifold). The two absolute norms
      * have gradients that differ by \f$ O(\varepsilon) \f$: their projection multipliers grow as
      * \f$ 1/\varepsilon^2 \f$ (a norm drift of 1e-10 gives multipliers of ten, equal and opposite),
      * and the rounding of \f$ \|\mathbf{q}_O\|^2 - 1 \f$ is amplified in the same way.
      * \param[in] x The states.
      * \param[in] t The time.
      * \return The invariants.
      * \tparam T The scalar type.
      */
      template <typename T>
      InvariantVector<T> invariants(StateVector<T> const & x, T const & t) const
      {
        InvariantVector<T> h;
        if constexpr (C == Coordinates::QUATERNIONIC) {
          VectorT<T, 4> const q_c{x.template segment<4>(3)}, d_q{x.template segment<4>(S + 3)};
          h(0) = q_c.squaredNorm() - 1.0;
          h(1) = 2.0*q_c.dot(d_q) + T(this->m_epsilon)*d_q.squaredNorm();
        }
        if constexpr (DAE) { // the first node of a window is free flight (see the class description)
          T const chi{this->science<T>(t)};
          h.template tail<3>() = chi*this->alignment<T>(x, t) + (1.0 - chi)*T(1.0/this->m_lambda_scale)*x.template tail<3>();
        }
        return h;
      }

      /**
      * Evaluate the thrust cost \f$ m_C\|\mathbf{a}_C\|^2 + m_O\|\mathbf{a}_O\|^2 \f$.
      * \param[in] x The states.
      * \param[in] u The controls.
      * \param[in] t The time.
      * \return The thrust cost.
      * \tparam T The scalar type.
      */
      template <typename T>
      T effort(StateVector<T> const & x, ControlVector<T> const & u, T const & t) const
      {
        Vector6T<T> const a{this->accelerations<T>(x, u, t)};
        return this->m_data.mass_c*a.template head<3>().squaredNorm() + this->m_data.mass_o*a.template tail<3>().squaredNorm();
      }

      /**
      * \return The scale of the cost, \f$ F_O^2 t_f/m_O \f$: the cost of the occulter at its largest
      * force over the whole horizon (one if the force is unbounded). The running cost is divided by
      * it, so that the objective is of order one: with the physical cost (about 1e-6 in these units)
      * the barrier terms of IPOPT dominate it, and the dual tolerances are meaningless.
      */
      Real cost_scale() const
      {
        Real const f{this->m_data.force_o};
        return std::isfinite(f) ? f*f/this->m_data.mass_o*(this->t_end() - this->t_ini()) : 1.0;
      }

      /**
      * Evaluate the fuel cost (Objective::FUEL): the thrust bounds weighted by the largest forces,
      * \f$ F_C\sum_i s_{C,i} + F_O\sum_i s_{O,i} \f$, which at the optimum equals \f$
      * m_C\|\mathbf{a}_C\|_1 + m_O\|\mathbf{a}_O\|_1 \f$, divided by \f$ F_O t_f \f$ (the fuel of the
      * occulter at its largest force on one axis over the whole horizon).
      * \param[in] u The controls.
      * \return The scaled fuel cost.
      * \tparam T The scalar type.
      */
      template <typename T>
      T fuel_cost(ControlVector<T> const & u) const
      {
        Real const ratio{this->m_data.force_c/this->m_data.force_o};
        return (ratio*u.template segment<3>(SLACKS).sum() + u.template segment<3>(SLACKS + 3).sum())*T(1.0/(this->t_end() - this->t_ini()));
      }

      /**
      * Evaluate the running cost: the thrust cost (for Objective::FUEL, the fuel plus
      * AlignmentData::fuel_quadratic times the energy), the regularization of the controls acting on
      * nothing and, for Treatment::PENALTY, the penalty of the alignment, all (but the fuel) divided
      * by cost_scale().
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
        if constexpr (FUEL) {cost *= this->m_data.fuel_quadratic;}
        Real const eps{this->m_data.regularization}, m_o{this->m_data.mass_o};
        Real const L0{this->m_data.baseline};
        T const chi{this->science<T>(t)};
        for (Integer s{0}; s < 2; ++s) {cost += eps*m_o*this->resize_regularization<T>(s, t)*(L0*u(6 + s))*(L0*u(6 + s));}
        if constexpr (DAE) {cost += (eps/m_o)*chi*u.template segment<3>(3).squaredNorm();}
        {
          Real const f{this->m_data.force_o/m_o};
          cost += eps*m_o*f*f*u.template segment<3>(ENTRY).squaredNorm(); // dummy control of the entry rate
        }
        if constexpr (X != Treatment::PENALTY) { // dummy control of the alignment equality
          Real const f{this->m_data.force_o/m_o};
          cost += eps*m_o*f*f*u.template segment<3>(8).squaredNorm();
        }
        if constexpr (X == Treatment::PENALTY) {
          Real const f{this->m_data.force_o/m_o};
          cost += this->m_data.penalty*m_o*f*f*chi*this->alignment<T>(x, t).squaredNorm();
        }
        if constexpr (FUEL) {return cost/this->cost_scale() + this->fuel_cost<T>(u);}
        else {return cost/this->cost_scale();}
      }

      /**
      * Evaluate the boundary conditions: the initial states, and the resize completed at rest (or not
      * started, if its window is not in the horizon).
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
        for (Integer s{0}; s < 2; ++s) {
          b(Sizes::N + 2*s) = x_end(SHAPE + 2*s) - T(this->resize_active(s) ? 1.0 : 0.0); // no window in the horizon: no resize
          b(Sizes::N + 2*s + 1) = x_end(SHAPE + 2*s + 1);
        }
        return b;
      }

      /**
      * Evaluate the path constraints: the squared thrust forces (scaled by their bounds), the
      * switched alignment rate at the entry nodes and the
      * switched alignment (at the entry nodes for Treatment::DAE, at all the science nodes for
      * Treatment::NODES) and, for Objective::FUEL, the two sides of the thrust bounds, \f$ s_i \mp
      * a_i/\bar{a} \geq 0 \f$.
      * \param[in] x The states.
      * \param[in] u The controls.
      * \param[in] t The time.
      * \return The path constraints.
      * \tparam T The scalar type.
      */
      template <typename T>
      PathVector<T> path(StateVector<T> const & x, ControlVector<T> const & u, T const & t) const
      {
        Vector6T<T> const a{this->accelerations<T>(x, u, t)};
        PathVector<T> g;
        Real const fc{this->m_data.force_c/this->m_data.mass_c}, fo{this->m_data.force_o/this->m_data.mass_o};
        g(0) = a.template head<3>().squaredNorm()*T(1.0/(fc*fc));
        g(1) = a.template tail<3>().squaredNorm()*T(1.0/(fo*fo));
        // Entry into science: the alignment rate is zero at the first node of each window (with g = 0,
        // a consistent start of the index-2 DAE); elsewhere the row fixes a dummy control, so that it
        // never vanishes
        T const entry{this->entry<T>(t)};
        T const entry_rate{this->m_data.entry_rate ? entry : T(0.0)};
        g.template segment<3>(2) = entry_rate*this->alignment_rate<T>(x, t) + (1.0 - entry_rate)*u.template segment<3>(ENTRY);
        if constexpr (X == Treatment::NODES) { // the alignment at every node of the windows
          T const chi{this->science_node<T>(t)};
          g.template segment<3>(5) = chi*this->alignment<T>(x, t) + (1.0 - chi)*u.template segment<3>(8);
        } else if constexpr (DAE) { // the alignment at the first node of each window (the end of the acquisition)
          g.template segment<3>(5) = entry*this->alignment<T>(x, t) + (1.0 - entry)*u.template segment<3>(8);
        }
        if constexpr (FUEL) {
          for (Integer i{0}; i < 6; ++i) {
            T const a_i{a(i)*T(1.0/(i < 3 ? fc : fo))};
            g(FUEL_ROWS + 2*i)     = u(SLACKS + i) - a_i;
            g(FUEL_ROWS + 2*i + 1) = u(SLACKS + i) + a_i;
          }
        }
        return g;
      }

      /** \return The path constraints lower bounds. */
      VectorX path_constraints_lower() const override
      {
        VectorX g(VectorX::Zero(Sizes::NG));
        g(0) = g(1) = -INFTY;
        if constexpr (FUEL) {g.tail(12).setConstant(-INFTY);} // the thrust bounds of the fuel: at the stage points only
        return g;
      }

      /** \return The path constraints upper bounds. */
      VectorX path_constraints_upper() const override
      {
        VectorX g(VectorX::Zero(Sizes::NG));
        g(0) = g(1) = this->m_data.mixed_at_stages ? INFTY : 1.0; // with mixed_at_stages, at the stage points only
        if constexpr (FUEL) {g.tail(12).setConstant(INFTY);}
        return g;
      }

      /** \return The path constraints lower bounds at the stage points: the thrust bounds and, for
      * Objective::FUEL, the thrust bounds of the fuel; the entry rate and the node alignment are
      * conditions at the nodes. */
      VectorX stage_path_constraints_lower() const override
      {
        VectorX g(VectorX::Constant(Sizes::NG, -INFTY));
        if constexpr (FUEL) {g.tail(12).setZero();}
        return g;
      }

      /** \return The path constraints upper bounds at the stage points (see stage_path_constraints_lower()). */
      VectorX stage_path_constraints_upper() const override
      {
        VectorX g(VectorX::Constant(Sizes::NG, INFTY));
        g(0) = g(1) = 1.0;
        return g;
      }

      /**
      * Evaluate the pure state constraints: the squared separation, scaled by \f$ L_0^2 \f$. They are
      * imposed at the nodes, where their multipliers are the masses of a measure.
      * \param[in] x The states.
      * \param[in] t The time.
      * \return The state constraints.
      * \tparam T The scalar type.
      */
      template <typename T>
      StateConstraintVector<T> state(StateVector<T> const & x, T const & /*t*/) const
      {
        Vector3T<T> const d{this->template cartesian<T>(x, 1).template head<3>() - this->template cartesian<T>(x, 0).template head<3>()};
        StateConstraintVector<T> q;
        q(0) = d.squaredNorm()*T(1.0/(this->m_data.baseline*this->m_data.baseline));
        return q;
      }

      /** \return The state constraints lower bounds: the smallest separation. */
      VectorX state_constraints_lower() const override
      {return VectorX::Constant(1, Power2(this->m_data.distance_min/this->m_data.baseline));}

      /** \return The state constraints upper bounds: the largest separation. */
      VectorX state_constraints_upper() const override
      {
        Real const d{this->m_data.distance_max};
        return VectorX::Constant(1, std::isfinite(d) ? Power2(d/this->m_data.baseline) : INFTY);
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

  } // namespace Formation

} // namespace Astro

#endif // ASTRO_INERTIAL_FORMATION_HH
