\page coordinates Orbital coordinates and equations of motion

[TOC]

`Astro` describes the state of a body orbiting a point mass \f$ \mu \f$ in four coordinate sets.
The conversions are in the Astro::Conversions namespace and the equations of motion in the
Astro::Dynamics namespace. Both are templated on the scalar type, so the same code runs with
`double` and with automatic differentiation scalars (e.g., `CppAD::AD<double>`), which give exact
derivatives.

| Coordinates  | State                                                | Size | Singular for            | Invariants              |
|--------------|------------------------------------------------------|:----:|-------------------------|-------------------------|
| Cartesian    | \f$ [\mathbf{r}; \mathbf{v}] \f$                     | 6    | (none)                  | (none)                  |
| Keplerian    | \f$ [a, e, i, \Omega, \omega, M] \f$                 | 6    | \f$ e = 0 \f$, \f$ i = 0, \pi \f$ | (none)        |
| Equinoctial  | \f$ [p, f, g, h, k, L] \f$                           | 6    | \f$ i = \pi \f$ (posigrade) | (none)              |
| Quaternionic | \f$ [p, f, g, q_0, q_1, q_2, q_3, \theta] \f$        | 8    | (none, for \f$ e < 1 \f$) | \f$ \|\mathbf{q}\|^2 = 1 \f$ |

The perturbing acceleration (e.g., the thrust divided by the mass) is always given in the
radial-transverse-normal (RTN) frame \f$ [\hat{\mathbf{r}}, \hat{\mathbf{t}}, \hat{\mathbf{n}}] \f$
of the current state, with \f$ \hat{\mathbf{n}} \f$ along \f$ \mathbf{r} \times \mathbf{v} \f$.

\section coordinates_equinoctial Modified equinoctial elements

With \f$ w = 1 + f\cos L + g\sin L \f$ and \f$ s^2 = 1 + h^2 + k^2 \f$, the equinoctial frame has axes

\f[
\hat{\mathbf{f}} = \frac{1}{s^2}\begin{bmatrix} 1 + h^2 - k^2 \\ 2hk \\ -2Ik \end{bmatrix}, \quad
\hat{\mathbf{g}} = \frac{1}{s^2}\begin{bmatrix} 2Ihk \\ I(1 - h^2 + k^2) \\ 2h \end{bmatrix}, \quad
\hat{\mathbf{w}} = \frac{1}{s^2}\begin{bmatrix} 2k \\ -2h \\ I(1 - h^2 - k^2) \end{bmatrix},
\f]

where \f$ I = \pm 1 \f$ is the posigrade/retrograde factor. The Cartesian state is

\f[
\mathbf{r} = \frac{p}{w}(\cos L\,\hat{\mathbf{f}} + \sin L\,\hat{\mathbf{g}}), \qquad
\mathbf{v} = \sqrt{\frac{\mu}{p}}\left(-(\sin L + g)\,\hat{\mathbf{f}} + (\cos L + f)\,\hat{\mathbf{g}}\right).
\f]

The Gauss variational equations (Walker, Ireland, and Owens, 1985) are implemented by
Astro::Dynamics::equinoctial_eom().

\section coordinates_quaternionic Quaternionic elements

The orbital plane is described by the unit quaternion \f$ \mathbf{q} \f$ of the rotation from the
inertial frame to an *ideal frame* \f$ \{\hat{\mathbf{x}}_I, \hat{\mathbf{y}}_I, \hat{\mathbf{h}}\} \f$
(Deprit, 1976). The third axis of this frame is the orbit normal, and the frame never rotates about
it (no twist). In the ideal frame the motion is planar and is described by the planar equinoctial
elements \f$ p, f, g \f$ and by the true longitude \f$ \theta \f$, measured from \f$ \hat{\mathbf{x}}_I \f$:

\f[
\mathbf{r} = \frac{p}{w}\mathbf{R}(\mathbf{q})\begin{bmatrix}\cos\theta \\ \sin\theta \\ 0\end{bmatrix}, \qquad
\mathbf{v} = \sqrt{\frac{\mu}{p}}\,\mathbf{R}(\mathbf{q})\begin{bmatrix}-(\sin\theta + g) \\ \cos\theta + f \\ 0\end{bmatrix}, \qquad
w = 1 + f\cos\theta + g\sin\theta.
\f]

The rotation \f$ \mathbf{R}(\mathbf{q}) \f$ is divided by \f$ \|\mathbf{q}\|^2 \f$, so the Cartesian
state does not depend on the norm of the quaternion; the norm \f$ \|\mathbf{q}\| = 1 \f$ is a gauge,
enforced as an invariant. Under a perturbing acceleration \f$ [a_r, a_t, a_n] \f$, the ideal frame
rotates about the radial direction only:

\f[
\dot{\mathbf{q}} = \frac{1}{2}\,\mathbf{q} \otimes \begin{bmatrix} 0 \\ \boldsymbol{\omega}_I \end{bmatrix}, \quad
\boldsymbol{\omega}_I = \frac{r a_n}{h}\begin{bmatrix}\cos\theta \\ \sin\theta \\ 0\end{bmatrix}, \quad
\dot{\theta} = \sqrt{\mu p}\left(\frac{w}{p}\right)^2,
\f]

while \f$ p, f, g \f$ obey the planar equinoctial equations (the out-of-plane acceleration does not
enter them). The elements are regular for every inclination, including the retrograde equatorial
orbits where the equinoctial elements are singular.

For posigrade orbits, choosing \f$ \mathbf{q} = [\cos\frac{i}{2}, \sin\frac{i}{2}\cos\Omega,
\sin\frac{i}{2}\sin\Omega, 0] \f$ makes the ideal frame the equinoctial frame. Then
\f$ h = q_1/q_0 \f$ and \f$ k = q_2/q_0 \f$, so the modified equinoctial elements are the Gibbs vector
of the quaternion, and \f$ \theta = L \f$.
Astro::Conversions::cartesian_to_quaternionic() uses this choice.

\section coordinates_validation Validation

The unit tests check:
- round trips between all the coordinates on a grid of orbits that includes the circular,
  equatorial, polar, and retrograde cases;
- the Gauss equations of every coordinate set against the Cartesian dynamics, pointwise through the
  chain rule \f$ \dot{\mathbf{r}}, \dot{\mathbf{v}} = \mathbf{J}(\mathbf{x})\,\dot{\mathbf{x}} \f$,
  for each component of the acceleration separately;
- the agreement of the trajectories integrated in the different coordinates under a thrust law;
- the closed-form Keplerian propagation against the numerical integration.
