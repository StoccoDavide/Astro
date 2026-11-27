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

#ifndef ASTRO_CONVERSIONS_HH
#define ASTRO_CONVERSIONS_HH

#include "Astro.hh"
#include "Astro/Utilities.hh"

namespace Astro
{

  /**
  * \brief Scalar-generic conversions between orbital coordinates (state vectors).
  *
  * All the states are plain vectors, ordered as follows:
  *   - Cartesian: \f$ [\mathbf{r}; \mathbf{v}] = [r_x, r_y, r_z, v_x, v_y, v_z]^\top \f$;
  *   - Keplerian: \f$ [a, e, i, \Omega, \omega, \nu]^\top \f$ (with the true anomaly \f$ \nu \f$);
  *   - (modified) equinoctial: \f$ [p, f, g, h, k, L]^\top \f$ (with the true longitude \f$ L \f$);
  *   - quaternionic: \f$ [p, f, g, q_0, q_1, q_2, q_3, \theta]^\top \f$, see below.
  *
  * The maps *to* Cartesian coordinates are templated on the scalar type \c T and free of
  * data-dependent branches, so that they can be recorded by an automatic differentiation tool
  * (e.g., CppAD) and differentiated exactly. The maps *from* Cartesian coordinates are only meant
  * to generate states (e.g., initial conditions), hence they use plain \c Real numbers and may
  * branch to handle the singular cases (circular, equatorial orbits).
  *
  * **Quaternionic elements.** The orbital plane is described by the unit quaternion
  * \f$ \mathbf{q} = [q_0, q_1, q_2, q_3]^\top \f$ (scalar first) of the rotation from the inertial
  * frame to an *ideal frame* \f$ \{\hat{\mathbf{x}}_I, \hat{\mathbf{y}}_I, \hat{\mathbf{h}}\} \f$,
  * whose third axis is the direction of the orbital angular momentum and which never rotates about
  * it (no twist). In the ideal frame the motion is planar and it is described by the planar
  * equinoctial elements \f$ p \f$, \f$ f = e_{x_I} \f$, \f$ g = e_{y_I} \f$, and the true longitude
  * \f$ \theta \f$ measured from \f$ \hat{\mathbf{x}}_I \f$. The elements are nonsingular for any
  * eccentricity \f$ e < 1 \f$ and inclination (including retrograde and equatorial orbits). For
  * \f$ \mathbf{q} = [\cos(i/2), \sin(i/2)\cos\Omega, \sin(i/2)\sin\Omega, 0]^\top \f$, the ideal
  * frame is the equinoctial frame, and \f$ h = q_1/q_0 \f$, \f$ k = q_2/q_0 \f$, \f$ \theta = L \f$
  * (the modified equinoctial elements are the Gibbs vector of the quaternion). The norm
  * \f$ \|\mathbf{q}\| = 1 \f$ is an invariant of the motion.
  *
  * \note For the equinoctial elements, refer to M. J. H. Walker, B. Ireland, and J. Owens, *"A set of
  * modified equinoctial orbit elements"*, Celestial Mechanics, Vol. 36, 1985, and to R. A. Broucke
  * and P. J. Cefola, *"On the equinoctial orbit elements"*, Celestial Mechanics, Vol. 5, 1972. For the
  * ideal frames, refer to A. Deprit, *"Ideal frames for perturbed Keplerian motions"*, Celestial
  * Mechanics, Vol. 13, 1976, and to J. Peláez, J. M. Hedo, and P. Rodríguez de Andrés, *"A special
  * perturbation method in orbital dynamics"*, Celestial Mechanics and Dynamical Astronomy, Vol. 97,
  * 2007.
  */
  namespace Conversions
  {

    template <typename T> using Vector4T = VectorT<T, 4>; /**< \f$ 4 \times 1 \f$ vector of scalar type T. */
    template <typename T> using Vector8T = VectorT<T, 8>; /**< \f$ 8 \times 1 \f$ vector of scalar type T. */
    using Vector8 = Vector8T<Real>; /**< \f$ 8 \times 1 \f$ vector of Real number type. */

    /*\
     |   _____
     |  |  ___| __ __ _ _ __ ___   ___  ___
     |  | |_ | '__/ _` | '_ ` _ \ / _ \/ __|
     |  |  _|| | | (_| | | | | | |  __/\__ \
     |  |_|  |_|  \__,_|_| |_| |_|\___||___/
     |
    \*/

    /**
    * Compute the rotation matrix of a quaternion \f$ \mathbf{q} = [q_0, q_1, q_2, q_3]^\top \f$
    * (scalar first). The matrix is divided by \f$ \|\mathbf{q}\|^2 \f$, so that it is a proper
    * rotation also when the quaternion is not exactly unitary.
    * \param[in] q The quaternion (not necessarily unitary, but nonzero).
    * \return The rotation matrix from the body frame to the reference frame.
    * \tparam T The scalar type.
    */
    template <typename T>
    Matrix3T<T> quaternion_to_rotation(Vector4T<T> const & q)
    {
      T const q00{q(0)*q(0)}, q11{q(1)*q(1)}, q22{q(2)*q(2)}, q33{q(3)*q(3)};
      T const q01{q(0)*q(1)}, q02{q(0)*q(2)}, q03{q(0)*q(3)};
      T const q12{q(1)*q(2)}, q13{q(1)*q(3)}, q23{q(2)*q(3)};
      Matrix3T<T> R;
      R << q00 + q11 - q22 - q33, 2.0*(q12 - q03),       2.0*(q13 + q02),
           2.0*(q12 + q03),       q00 - q11 + q22 - q33, 2.0*(q23 - q01),
           2.0*(q13 - q02),       2.0*(q23 + q01),       q00 - q11 - q22 + q33;
      return R / (q00 + q11 + q22 + q33);
    }

    /**
    * Compute the unit quaternion (scalar first) of a rotation matrix (Shepperd's method).
    * \param[in] R The rotation matrix.
    * \return The unit quaternion, with nonnegative scalar part.
    */
    inline Vector4 rotation_to_quaternion(Rotation const & R)
    {
      Eigen::Quaternion<Real> const quat(R);
      Vector4 q(quat.w(), quat.x(), quat.y(), quat.z());
      return q(0) < 0.0 ? Vector4(-q) : q;
    }

    /**
    * Compute the radial-transverse-normal (RTN) frame of a Cartesian state, whose axes are the
    * radial direction \f$ \hat{\mathbf{r}} = \mathbf{r}/r \f$, the orbit normal \f$ \hat{\mathbf{n}}
    * = \mathbf{h}/h \f$ with \f$ \mathbf{h} = \mathbf{r} \times \mathbf{v} \f$, and the transverse
    * direction \f$ \hat{\mathbf{t}} = \hat{\mathbf{n}} \times \hat{\mathbf{r}} \f$.
    * \param[in] r The position vector \f$ \mathbf{r} \f$.
    * \param[in] v The velocity vector \f$ \mathbf{v} \f$.
    * \return The rotation matrix \f$ [\hat{\mathbf{r}}, \hat{\mathbf{t}}, \hat{\mathbf{n}}] \f$ from
    * the RTN frame to the inertial frame.
    * \tparam T The scalar type.
    */
    template <typename T>
    Matrix3T<T> rtn_frame(Vector3T<T> const & r, Vector3T<T> const & v)
    {
      using std::sqrt;
      Vector3T<T> const h{r.cross(v)};
      Vector3T<T> const r_hat{r / sqrt(r.dot(r))};
      Vector3T<T> const n_hat{h / sqrt(h.dot(h))};
      Matrix3T<T> R;
      R << r_hat, n_hat.cross(r_hat), n_hat;
      return R;
    }

    /**
    * Compute the perifocal frame \f$ [\hat{\mathbf{P}}, \hat{\mathbf{Q}}, \hat{\mathbf{W}}] =
    * \mathbf{R}_3(\Omega)\mathbf{R}_1(i)\mathbf{R}_3(\omega) \f$, whose first axis points to the
    * periapsis and whose third axis is the orbit normal.
    * \param[in] i The inclination \f$ i \f$.
    * \param[in] Omega The right ascension of the ascending node \f$ \Omega \f$.
    * \param[in] omega The argument of periapsis \f$ \omega \f$.
    * \return The rotation matrix from the perifocal frame to the inertial frame.
    * \tparam T The scalar type.
    */
    template <typename T>
    Matrix3T<T> perifocal_frame(T const & i, T const & Omega, T const & omega)
    {
      using std::sin; using std::cos;
      T const c_O{cos(Omega)}, s_O{sin(Omega)}, c_o{cos(omega)}, s_o{sin(omega)}, c_i{cos(i)}, s_i{sin(i)};
      Matrix3T<T> R;
      R << c_O*c_o - s_O*s_o*c_i, -c_O*s_o - s_O*c_o*c_i,  s_O*s_i,
           s_O*c_o + c_O*s_o*c_i, -s_O*s_o + c_O*c_o*c_i, -c_O*s_i,
           s_o*s_i,                c_o*s_i,                c_i;
      return R;
    }

    /**
    * Compute the equinoctial frame \f$ [\hat{\mathbf{f}}, \hat{\mathbf{g}}, \hat{\mathbf{w}}] \f$ of
    * the (modified) equinoctial elements \f$ h \f$ and \f$ k \f$, with \f$ s^2 = 1 + h^2 + k^2 \f$,
    * \f[
    * \hat{\mathbf{f}} = \frac{1}{s^2}\begin{bmatrix} 1 + h^2 - k^2 \\ 2hk \\ -2Ik \end{bmatrix}, \quad
    * \hat{\mathbf{g}} = \frac{1}{s^2}\begin{bmatrix} 2Ihk \\ I(1 - h^2 + k^2) \\ 2h \end{bmatrix}, \quad
    * \hat{\mathbf{w}} = \frac{1}{s^2}\begin{bmatrix} 2k \\ -2h \\ I(1 - h^2 - k^2) \end{bmatrix}.
    * \f]
    * \param[in] h The \f$ x \f$-axis component of the node vector \f$ h \f$.
    * \param[in] k The \f$ y \f$-axis component of the node vector \f$ k \f$.
    * \param[in] I The posigrade (+1) or retrograde (-1) factor.
    * \return The rotation matrix from the equinoctial frame to the inertial frame.
    * \tparam T The scalar type.
    */
    template <typename T>
    Matrix3T<T> equinoctial_frame(T const & h, T const & k, Real const I = 1.0)
    {
      T const h2{h*h}, k2{k*k}, hk{h*k};
      Matrix3T<T> R;
      R << 1.0 + h2 - k2, 2.0*I*hk,           2.0*k,
           2.0*hk,        I*(1.0 - h2 + k2), -2.0*h,
          -2.0*I*k,       2.0*h,              I*(1.0 - h2 - k2);
      return R / (1.0 + h2 + k2);
    }

    /*\
     |      _                                _
     |     / \   _ __   ___  _ __ ___   __ _| |_   _
     |    / _ \ | '_ \ / _ \| '_ ` _ \ / _` | | | | |
     |   / ___ \| | | | (_) | | | | | | (_| | | |_| |
     |  /_/   \_\_| |_|\___/|_| |_| |_|\__,_|_|\__, |
     |                                         |___/
    \*/

    /**
    * Compute the eccentric anomaly \f$ E \f$ from the true anomaly \f$ \nu \f$ as
    * \f[ E = \nu - 2\arctan\left(\frac{\beta\sin\nu}{1 + \beta\cos\nu}\right), \quad
    * \beta = \frac{e}{1 + \sqrt{1 - e^2}} \text{,} \f]
    * which is smooth (no branch jumps) and regular at \f$ e = 0 \f$, where \f$ E = \nu \f$.
    * \note Refer to R. Broucke and P. Cefola, *"A note on the relations between true and eccentric
    * anomalies in the two-body problem"*, Celestial Mechanics, Vol. 7, 1973.
    * \param[in] nu The true anomaly \f$ \nu \f$.
    * \param[in] e The eccentricity \f$ 0 \leq e < 1 \f$.
    * \return The eccentric anomaly \f$ E \f$ (unwrapped, on the same revolution as \f$ \nu \f$).
    * \tparam T The scalar type.
    */
    template <typename T>
    T true_to_eccentric_anomaly(T const & nu, T const & e)
    {
      using std::sin; using std::cos; using std::sqrt; using std::atan;
      T const beta{e / (1.0 + sqrt(1.0 - e*e))};
      return nu - 2.0*atan(beta*sin(nu) / (1.0 + beta*cos(nu)));
    }

    /**
    * Compute the true anomaly \f$ \nu \f$ from the eccentric anomaly \f$ E \f$ as
    * \f[ \nu = E + 2\arctan\left(\frac{\beta\sin E}{1 - \beta\cos E}\right), \quad
    * \beta = \frac{e}{1 + \sqrt{1 - e^2}} \text{.} \f]
    * \param[in] E The eccentric anomaly \f$ E \f$.
    * \param[in] e The eccentricity \f$ 0 \leq e < 1 \f$.
    * \return The true anomaly \f$ \nu \f$ (unwrapped, on the same revolution as \f$ E \f$).
    * \tparam T The scalar type.
    */
    template <typename T>
    T eccentric_to_true_anomaly(T const & E, T const & e)
    {
      using std::sin; using std::cos; using std::sqrt; using std::atan;
      T const beta{e / (1.0 + sqrt(1.0 - e*e))};
      return E + 2.0*atan(beta*sin(E) / (1.0 - beta*cos(E)));
    }

    /**
    * Compute the mean anomaly \f$ M = E - e\sin E \f$ from the eccentric anomaly \f$ E \f$.
    * \param[in] E The eccentric anomaly \f$ E \f$.
    * \param[in] e The eccentricity \f$ 0 \leq e < 1 \f$.
    * \return The mean anomaly \f$ M \f$ (unwrapped).
    * \tparam T The scalar type.
    */
    template <typename T>
    T eccentric_to_mean_anomaly(T const & E, T const & e)
    {
      using std::sin;
      return E - e*sin(E);
    }

    /**
    * Compute the eccentric anomaly \f$ E \f$ from the mean anomaly \f$ M \f$, by solving Kepler's
    * equation \f$ E - e\sin E = M \f$ with a fixed number of Newton iterations (so that the operation
    * sequence does not depend on the data, as required by the automatic differentiation tools).
    * The starting point \f$ E_0 = M + e\sin M/(1 - \sin(M + e) + \sin M) \f$ makes the iterations
    * converge to machine precision for \f$ e \leq 0.95 \f$.
    * \param[in] M The mean anomaly \f$ M \f$.
    * \param[in] e The eccentricity \f$ 0 \leq e < 1 \f$.
    * \param[in] iterations The number of Newton iterations.
    * \return The eccentric anomaly \f$ E \f$ (unwrapped, on the same revolution as \f$ M \f$).
    * \tparam T The scalar type.
    */
    template <typename T>
    T mean_to_eccentric_anomaly(T const & M, T const & e, Integer const iterations = 12)
    {
      using std::sin; using std::cos;
      T const s_M{sin(M)};
      T E{M + e*s_M / (1.0 - sin(M + e) + s_M)};
      for (Integer k{0}; k < iterations; ++k) {
        E -= (E - e*sin(E) - M) / (1.0 - e*cos(E));
      }
      return E;
    }

    /*\
     |   _____       ____           _            _
     |  |_   _|__   / ___|__ _ _ __| |_ ___  ___(_) __ _ _ __
     |    | |/ _ \ | |   / _` | '__| __/ _ \/ __| |/ _` | '_ \
     |    | | (_) || |__| (_| | |  | ||  __/\__ \ | (_| | | | |
     |    |_|\___/  \____\__,_|_|   \__\___||___/_|\__,_|_| |_|
     |
    \*/

    /**
    * Convert the Keplerian elements \f$ [a, e, i, \Omega, \omega, \nu]^\top \f$ to the Cartesian
    * state, with \f$ p = a(1 - e^2) \f$, \f$ r = p/(1 + e\cos\nu) \f$, and
    * \f[ \mathbf{r} = r\,\mathbf{R}_{PQW}[\cos\nu, \sin\nu, 0]^\top, \quad
    * \mathbf{v} = \sqrt{\mu/p}\,\mathbf{R}_{PQW}[-\sin\nu, e + \cos\nu, 0]^\top \text{.} \f]
    * \param[in] kepl The Keplerian elements (with the true anomaly).
    * \param[in] mu The gravitational parameter \f$ \mu \f$.
    * \return The Cartesian state \f$ [\mathbf{r}; \mathbf{v}] \f$.
    * \tparam T The scalar type.
    */
    template <typename T>
    Vector6T<T> keplerian_to_cartesian(Vector6T<T> const & kepl, Real const mu)
    {
      using std::sin; using std::cos; using std::sqrt;
      T const & a{kepl(0)}; T const & e{kepl(1)}; T const & nu{kepl(5)};
      T const p{a*(1.0 - e*e)};
      T const c_nu{cos(nu)}, s_nu{sin(nu)};
      T const r{p / (1.0 + e*c_nu)};
      T const v{sqrt(mu/p)};
      Matrix3T<T> const R{perifocal_frame<T>(kepl(2), kepl(3), kepl(4))};
      Vector6T<T> cart;
      cart << r*c_nu*R.col(0) + r*s_nu*R.col(1), v*(-s_nu*R.col(0) + (e + c_nu)*R.col(1));
      return cart;
    }

    /**
    * Convert the (modified) equinoctial elements \f$ [p, f, g, h, k, L]^\top \f$ to the Cartesian
    * state, with \f$ w = 1 + f\cos L + g\sin L \f$, \f$ r = p/w \f$, and
    * \f[ \mathbf{r} = r(\cos L\,\hat{\mathbf{f}} + \sin L\,\hat{\mathbf{g}}), \quad
    * \mathbf{v} = \sqrt{\mu/p}\left(-(\sin L + g)\,\hat{\mathbf{f}} + (\cos L + f)\,\hat{\mathbf{g}}
    * \right) \text{,} \f]
    * where \f$ \hat{\mathbf{f}} \f$ and \f$ \hat{\mathbf{g}} \f$ are the in-plane axes of the
    * equinoctial frame (see equinoctial_frame()).
    * \param[in] equi The equinoctial elements.
    * \param[in] mu The gravitational parameter \f$ \mu \f$.
    * \param[in] I The posigrade (+1) or retrograde (-1) factor.
    * \return The Cartesian state \f$ [\mathbf{r}; \mathbf{v}] \f$.
    * \tparam T The scalar type.
    */
    template <typename T>
    Vector6T<T> equinoctial_to_cartesian(Vector6T<T> const & equi, Real const mu, Real const I = 1.0)
    {
      using std::sin; using std::cos; using std::sqrt;
      T const & p{equi(0)}; T const & f{equi(1)}; T const & g{equi(2)}; T const & L{equi(5)};
      T const c_L{cos(L)}, s_L{sin(L)};
      T const r{p / (1.0 + f*c_L + g*s_L)};
      T const v{sqrt(mu/p)};
      Matrix3T<T> const R{equinoctial_frame<T>(equi(3), equi(4), I)};
      Vector6T<T> cart;
      cart << r*(c_L*R.col(0) + s_L*R.col(1)), v*(-(s_L + g)*R.col(0) + (c_L + f)*R.col(1));
      return cart;
    }

    /**
    * Convert the quaternionic elements \f$ [p, f, g, q_0, q_1, q_2, q_3, \theta]^\top \f$ to the
    * Cartesian state, with \f$ w = 1 + f\cos\theta + g\sin\theta \f$, \f$ r = p/w \f$,
    * \f$ \mathbf{R} = \mathbf{R}(\mathbf{q}) \f$ the rotation of the ideal frame, and
    * \f[ \mathbf{r} = r\,\mathbf{R}[\cos\theta, \sin\theta, 0]^\top, \quad
    * \mathbf{v} = \sqrt{\mu/p}\,\mathbf{R}[-(\sin\theta + g), \cos\theta + f, 0]^\top \text{.} \f]
    * \param[in] quat The quaternionic elements.
    * \param[in] mu The gravitational parameter \f$ \mu \f$.
    * \return The Cartesian state \f$ [\mathbf{r}; \mathbf{v}] \f$.
    * \tparam T The scalar type.
    */
    template <typename T>
    Vector6T<T> quaternionic_to_cartesian(Vector8T<T> const & quat, Real const mu)
    {
      using std::sin; using std::cos; using std::sqrt;
      T const & p{quat(0)}; T const & f{quat(1)}; T const & g{quat(2)}; T const & theta{quat(7)};
      T const c_t{cos(theta)}, s_t{sin(theta)};
      T const r{p / (1.0 + f*c_t + g*s_t)};
      T const v{sqrt(mu/p)};
      Matrix3T<T> const R{quaternion_to_rotation<T>(quat.template segment<4>(3))};
      Vector6T<T> cart;
      cart << r*(c_t*R.col(0) + s_t*R.col(1)), v*(-(s_t + g)*R.col(0) + (c_t + f)*R.col(1));
      return cart;
    }

    /*\
     |   _____                       ____           _            _
     |  |  ___| __ ___  _ __ ___    / ___|__ _ _ __| |_ ___  ___(_) __ _ _ __
     |  | |_ | '__/ _ \| '_ ` _ \  | |   / _` | '__| __/ _ \/ __| |/ _` | '_ \
     |  |  _|| | | (_) | | | | | | | |__| (_| | |  | ||  __/\__ \ | (_| | | | |
     |  |_|  |_|  \___/|_| |_| |_|  \____\__,_|_|   \__\___||___/_|\__,_|_| |_|
     |
    \*/

    /**
    * Compute the (dimensionless) eccentricity vector \f$ \mathbf{e} = \mathbf{v} \times \mathbf{h}/\mu
    * - \mathbf{r}/r \f$ of a Cartesian state.
    * \param[in] cart The Cartesian state \f$ [\mathbf{r}; \mathbf{v}] \f$.
    * \param[in] mu The gravitational parameter \f$ \mu \f$.
    * \return The eccentricity vector \f$ \mathbf{e} \f$.
    */
    inline Vector3 eccentricity_vector(Vector6 const & cart, Real const mu)
    {
      Vector3 const r{cart.head<3>()}, v{cart.tail<3>()};
      return v.cross(r.cross(v))/mu - r.normalized();
    }

    /**
    * Convert a Cartesian state to the Keplerian elements \f$ [a, e, i, \Omega, \omega, \nu]^\top \f$.
    * The angles are in \f$ [0, 2\pi) \f$. The singular cases are resolved by convention:
    *   - equatorial orbits (\f$ i = 0 \f$ or \f$ \pi \f$): \f$ \Omega = 0 \f$, so that the node line
    *     is the \f$ x \f$-axis;
    *   - circular orbits (\f$ e = 0 \f$): \f$ \omega = 0 \f$, so that \f$ \nu \f$ is the argument of
    *     latitude (or the true longitude, if the orbit is also equatorial).
    *
    * With these conventions, keplerian_to_cartesian() is its exact inverse.
    * \param[in] cart The Cartesian state \f$ [\mathbf{r}; \mathbf{v}] \f$.
    * \param[in] mu The gravitational parameter \f$ \mu \f$.
    * \param[in] tolerance The tolerance on \f$ e \f$ and \f$ \sin i \f$ for the singular cases.
    * \return The Keplerian elements (with the true anomaly).
    */
    inline Vector6 cartesian_to_keplerian(Vector6 const & cart, Real const mu, Real const tolerance = EPSILON_HIGH)
    {
      Vector3 const r{cart.head<3>()}, v{cart.tail<3>()};
      Vector3 const h{r.cross(v)};
      Vector3 const h_hat{h.normalized()};
      Vector3 const e_vec{eccentricity_vector(cart, mu)};
      Real const e{e_vec.norm()};

      // Inclination and node line (the x-axis for equatorial orbits)
      Real const i{std::atan2(std::hypot(h_hat.x(), h_hat.y()), h_hat.z())};
      bool const equatorial{std::hypot(h_hat.x(), h_hat.y()) < tolerance};
      Real const Omega{equatorial ? 0.0 : std::atan2(h_hat.x(), -h_hat.y())};
      Vector3 const n_hat(std::cos(Omega), std::sin(Omega), 0.0);

      // Signed angle from a to b about the orbit normal
      auto const angle = [&h_hat] (Vector3 const & a, Vector3 const & b) {
        return std::atan2(a.cross(b).dot(h_hat), a.dot(b));
      };

      // Argument of periapsis (zero for circular orbits) and true anomaly
      bool const circular{e < tolerance};
      Real const omega{circular ? 0.0 : angle(n_hat, e_vec)};
      Real const nu{circular ? angle(n_hat, r) : angle(e_vec, r)};

      Vector6 kepl;
      kepl << 1.0/(2.0/r.norm() - v.squaredNorm()/mu), e, i, AngleInRange(Omega), AngleInRange(omega),
        AngleInRange(nu);
      return kepl;
    }

    /**
    * Convert a Cartesian state to the (modified) equinoctial elements \f$ [p, f, g, h, k, L]^\top \f$,
    * with \f$ p = h^2/\mu \f$, \f$ k = \hat{w}_x/(1 + I\hat{w}_z) \f$, \f$ h = -\hat{w}_y/(1 + I
    * \hat{w}_z) \f$, \f$ f = \mathbf{e}\cdot\hat{\mathbf{f}} \f$, \f$ g = \mathbf{e}\cdot
    * \hat{\mathbf{g}} \f$, and \f$ L = \arctan(\mathbf{r}\cdot\hat{\mathbf{g}}, \mathbf{r}\cdot
    * \hat{\mathbf{f}}) \f$, where \f$ \hat{\mathbf{w}} \f$ is the orbit normal.
    * \param[in] cart The Cartesian state \f$ [\mathbf{r}; \mathbf{v}] \f$.
    * \param[in] mu The gravitational parameter \f$ \mu \f$.
    * \param[in] I The posigrade (+1) or retrograde (-1) factor (singular for \f$ i = \pi \f$ if
    * posigrade, and for \f$ i = 0 \f$ if retrograde).
    * \return The equinoctial elements, with \f$ L \in [0, 2\pi) \f$.
    */
    inline Vector6 cartesian_to_equinoctial(Vector6 const & cart, Real const mu, Real const I = 1.0)
    {
      Vector3 const r{cart.head<3>()}, v{cart.tail<3>()};
      Vector3 const h_vec{r.cross(v)};
      Vector3 const w_hat{h_vec.normalized()};
      Real const den{1.0 + I*w_hat.z()};
      Real const k{w_hat.x()/den}, h{-w_hat.y()/den};
      Rotation const R{equinoctial_frame<Real>(h, k, I)};
      Vector3 const e_vec{eccentricity_vector(cart, mu)};

      Vector6 equi;
      equi << h_vec.squaredNorm()/mu, e_vec.dot(R.col(0)), e_vec.dot(R.col(1)), h, k,
        AngleInRange(std::atan2(r.dot(R.col(1)), r.dot(R.col(0))));
      return equi;
    }

    /**
    * Convert a Cartesian state to the quaternionic elements \f$ [p, f, g, q_0, q_1, q_2, q_3,
    * \theta]^\top \f$. The ideal frame is chosen as the one obtained by the shortest rotation of the
    * inertial \f$ z \f$-axis onto the orbit normal (*i.e.*, the equinoctial frame), and as the
    * rotation by \f$ \pi \f$ about the \f$ x \f$-axis for retrograde equatorial orbits.
    * \param[in] cart The Cartesian state \f$ [\mathbf{r}; \mathbf{v}] \f$.
    * \param[in] mu The gravitational parameter \f$ \mu \f$.
    * \return The quaternionic elements, with \f$ \theta \in [0, 2\pi) \f$.
    */
    inline Vector8 cartesian_to_quaternionic(Vector6 const & cart, Real const mu)
    {
      Vector3 const r{cart.head<3>()}, v{cart.tail<3>()};
      Vector3 const h_vec{r.cross(v)};
      Vector3 const w_hat{h_vec.normalized()};

      // Shortest rotation from the z-axis to the orbit normal: q = [1 + z.w, z x w] (normalized)
      Vector4 q(1.0 + w_hat.z(), -w_hat.y(), w_hat.x(), 0.0);
      if (q.norm() < SQRT_EPSILON) {q << 0.0, 1.0, 0.0, 0.0;} // retrograde equatorial orbit
      q.normalize();

      // Planar elements in the ideal frame
      Rotation const R{quaternion_to_rotation<Real>(q)};
      Vector3 const e_ideal{R.transpose()*eccentricity_vector(cart, mu)};
      Vector3 const r_ideal{R.transpose()*r};

      Vector8 quat;
      quat << h_vec.squaredNorm()/mu, e_ideal.x(), e_ideal.y(), q, AngleInRange(std::atan2(r_ideal.y(), r_ideal.x()));
      return quat;
    }

  } // namespace Conversions

} // namespace Astro

#endif // ASTRO_CONVERSIONS_HH
