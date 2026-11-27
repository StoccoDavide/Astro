\page formation Formation flying as a DAE

[TOC]

The header `Astro/Formation.hh` models a formation of \f$ K \f$ satellites as a system of
differential-algebraic equations (DAE). Each satellite is described in non-Cartesian coordinates
(equinoctial or quaternionic elements, or Cartesian coordinates for reference), while the geometry
of the formation is imposed in Cartesian coordinates. The optimal control problems of the DAE are
solved with [Sandals](https://github.com/StoccoDavide/Sandals), by direct collocation or multiple
shooting with IPOPT.

The DAE is never written in closed form. Its residual \f$ \mathbf{F}(\mathbf{x}, \mathbf{x}',
\mathbf{u}, t) \f$ is evaluated numerically, by composing the conversions to Cartesian coordinates
and the Gauss variational equations (see \ref coordinates). The composition is recorded once by
[CppAD](https://github.com/coin-or/CppAD), through Sandals::OptimalControlProblemAD, which then
provides the exact first and second derivatives that the transcriptions need.

\section formation_geometry Geometry

The shape of the formation is given by the offsets \f$ \boldsymbol{\rho}_i \f$ of the satellites in
the rotating (LVLH) frame of a circular reference orbit, Astro::Formation::ReferenceOrbit:

\f[
\mathbf{R}(t) = \mathbf{R}_3(\Omega)\,\mathbf{R}_1(i)\,\mathbf{R}_3(u_0 + nt)
= [\hat{\mathbf{r}}, \hat{\mathbf{t}}, \hat{\mathbf{n}}], \qquad
\dot{\mathbf{R}} = n\,[\hat{\mathbf{t}}, -\hat{\mathbf{r}}, \mathbf{0}].
\f]

The helpers Astro::Formation::in_line(), Astro::Formation::square(), and Astro::Formation::rhombus()
build the offsets of the usual geometries. The planar ones lie in the along-track/cross-track,
radial/along-track, or radial/cross-track plane.

\section formation_dae Formation keeping: the DAE with Lagrange multipliers

The states are \f$ \mathbf{x} = [\mathbf{x}_1; \ldots; \mathbf{x}_K; \boldsymbol{\lambda}] \f$: the
coordinates of the satellites and \f$ 3(K-1) \f$ Lagrange multipliers. The formation is a set of
holonomic constraints written in **Cartesian coordinates**:

\f[
\mathbf{g}_j(\mathbf{x}, t) = \mathbf{R}(t)^\top\big(\mathbf{r}_j(\mathbf{x}_j) - \mathbf{r}_0(\mathbf{x}_0)\big)
- (\boldsymbol{\rho}_j - \boldsymbol{\rho}_0) = \mathbf{0}, \qquad j = 1, \ldots, K-1,
\f]

where \f$ \mathbf{r}_i(\mathbf{x}_i) \f$ is the position computed from the coordinates of satellite
\f$ i \f$. The constraints are linear in the positions, so their Jacobian
\f$ \mathbf{G} = \partial\mathbf{g}/\partial\mathbf{r} \f$ always has full rank, also for the planar
and collinear shapes. Constraints on the pairwise distances alone lose rank for those shapes. The
constraints are enforced by the forces \f$ \mathbf{G}^\top\boldsymbol{\lambda} \f$, as in a
constrained multibody system (a "virtual structure"). The resulting accelerations are

\f[
\mathbf{c}_j = \frac{1}{m_j}\mathbf{R}\boldsymbol{\lambda}_j, \qquad
\mathbf{c}_0 = -\frac{1}{m_0}\mathbf{R}\sum_{j}\boldsymbol{\lambda}_j,
\f]

which are internal: their resultant vanishes, \f$ \sum_i m_i\mathbf{c}_i = \mathbf{0} \f$.

\subsection formation_controls What is the control if the positions are fixed?

Each satellite has three thrust components, \f$ 3K \f$ in all. Fixing the relative positions
imposes \f$ 3(K-1) \f$ constraints, and the internal accelerations \f$ \mathbf{c}_i \f$ span exactly
those \f$ 3(K-1) \f$ directions: they are not free, the DAE determines them. Only three thrust
components are left, the ones that move the formation as a whole. They are the controls: the common
acceleration \f$ \mathbf{u} \f$, in the rotating frame. The thrust acceleration of each satellite is

\f[
\mathbf{T}_i = \mathbf{R}\mathbf{u} + \mathbf{c}_i,
\f]

and any distribution of thrust among the satellites corresponds to exactly one pair
\f$ (\mathbf{u}, \boldsymbol{\lambda}) \f$. Each satellite applies \f$ \mathbf{T}_i \f$, expressed in
its own RTN frame:

\f[
\mathbf{F}(\mathbf{x}, \mathbf{x}', \mathbf{u}, t) = \begin{bmatrix}
\mathbf{x}_i' - \mathbf{f}_i\big(\mathbf{x}_i,\; \mathbf{R}_{RTN}(\mathbf{x}_i)^\top\mathbf{T}_i\big), \quad i = 0, \ldots, K-1 \\
\mathbf{g}(\mathbf{x}, t)
\end{bmatrix} = \mathbf{0}.
\f]

This is a DAE of **index 3**: the multipliers appear only through the accelerations. Differentiating
the constraints once gives the **index-2** formulation (template parameter `Index = 2`):

\f[
\dot{\mathbf{g}}_j = \dot{\mathbf{R}}^\top(\mathbf{r}_j - \mathbf{r}_0) + \mathbf{R}^\top(\mathbf{v}_j - \mathbf{v}_0) = \mathbf{0},
\f]

where \f$ \mathbf{g} \f$ becomes an invariant. The transcriptions of Sandals project the solution
onto it at the mesh nodes. With the quaternionic elements, the norms \f$ \|\mathbf{q}_i\|^2 - 1 \f$
are further invariants.

The cost of Astro::Formation::Keeping is the physical thrust effort, weighted by the masses. It
splits into a common part and an internal part, because the constraint forces are internal:

\f[
J = \frac{1}{2}\int_0^{t_f}\sum_i m_i\|\mathbf{T}_i\|^2\,\mathrm{d}t
  = \frac{1}{2}\int_0^{t_f}\Big(M\|\mathbf{u}\|^2 + \sum_i m_i\|\mathbf{c}_i\|^2\Big)\mathrm{d}t,
\qquad M = \sum_i m_i.
\f]

The optimizer therefore chooses only how the formation moves as a whole: its center of mass is not
constrained, and the path of the center of mass sets the differential gravity across the formation,
hence the internal thrust needed to hold the shape. With the shape and the absolute motion both
fixed there would be nothing left to optimize: the thrust would follow from inverse dynamics. A natural
geometry (e.g., a string of satellites along the same circular orbit) needs almost no effort. A
geometry that is not a natural motion (e.g., a square in the radial/cross-track plane) needs, to
first order, the Hill–Clohessy–Wiltshire station-keeping accelerations \f$ (-3n^2x, 0, n^2z) \f$, and
the tests check that the multipliers reproduce them.

\section formation_orientation Free orientation

With `Keeping<C, K, Index, Orientation::FREE>` the formation keeps its shape but may rotate rigidly
with respect to the rotating frame. The constraints are written in the formation frame
\f$ \mathbf{A} = \mathbf{R}(t)\mathbf{Q}(\mathbf{q}) \f$, the attitude quaternion \f$ \mathbf{q} \f$
and the angular velocity \f$ \boldsymbol{\omega} \f$ (formation frame) become states,

\f[
\mathbf{q}' = \tfrac{1}{2}\,\mathbf{q} \otimes [0; \boldsymbol{\omega}], \qquad
\boldsymbol{\omega}' = \boldsymbol{\alpha},
\f]

the angular acceleration \f$ \boldsymbol{\alpha} \f$ is a further control, and
\f$ \|\mathbf{q}\|^2 - 1 \f$ a further invariant. The cost is unchanged, the thrust effort, so the
optimizer turns the formation only where turning pays off. For the square in the radial/cross-track
plane it spins the square in its own plane at about the orbital rate, close to a natural relative
motion, and the cost over one orbit drops by a factor of about 6.8.

\section formation_reconfiguration Formation reconfiguration

Astro::Formation::Reconfiguration is the minimum-energy transfer
\f$ \frac{1}{2}\int\sum_i\|\mathbf{u}_i\|^2\,\mathrm{d}t \f$ from given initial states to a target
geometry, at rest in the rotating frame at the final time. It is subject to Cartesian collision
avoidance constraints on the squared pairwise distances,
\f$ \|\mathbf{r}_i - \mathbf{r}_j\|^2 \geq d_{\min}^2 \f$. All these conditions are written in
Cartesian coordinates and evaluated through the coordinate maps.

\section formation_morphing Formation reconfiguration as a DAE

Astro::Formation::Morphing writes the reconfiguration as a DAE as well: a virtual structure whose
shape moves along straight paths in the rotating frame, from the initial offsets
\f$ \boldsymbol{\rho}_i^a \f$ to the target offsets \f$ \boldsymbol{\rho}_i^b \f$,

\f[
\boldsymbol{\rho}_i(\sigma) = \boldsymbol{\rho}_i^a + \sigma\,(\boldsymbol{\rho}_i^b - \boldsymbol{\rho}_i^a),
\qquad \sigma'' = w.
\f]

The shape parameter \f$ \sigma \f$ and its rate are states, and the shape acceleration \f$ w \f$ is
a control, next to the common acceleration \f$ \mathbf{u} \f$. The formation constraints of
Astro::Formation::Keeping become \f$ \mathbf{g}_j = \mathbf{R}^\top(\mathbf{r}_j - \mathbf{r}_0) -
(\boldsymbol{\rho}_j(\sigma) - \boldsymbol{\rho}_0(\sigma)) \f$, with the time derivative

\f[
\dot{\mathbf{g}}_j = \dot{\mathbf{R}}^\top(\mathbf{r}_j - \mathbf{r}_0) + \mathbf{R}^\top(\mathbf{v}_j - \mathbf{v}_0)
- (\Delta\boldsymbol{\rho}_j - \Delta\boldsymbol{\rho}_0)\,\dot{\sigma},
\qquad \Delta\boldsymbol{\rho}_i = \boldsymbol{\rho}_i^b - \boldsymbol{\rho}_i^a,
\f]

which closes an index-2 DAE (index 3 with \f$ \mathbf{g} \f$). The cost is the thrust effort of
Keeping. The formation starts at rest in the initial shape, and the final conditions
\f$ \sigma(t_f) = 1 \f$, \f$ \dot{\sigma}(t_f) = 0 \f$ are, with \f$ \dot{\mathbf{g}} = \mathbf{0} \f$,
the final conditions of Astro::Formation::Reconfiguration: the target geometry at rest in the
rotating frame.

The relative motion is restricted to the straight paths, so the cost is never lower than that of
the free satellites. In exchange the separations are known in advance, with no path constraints,
there are 4 controls instead of \f$ 3K \f$, and IPOPT converges in a few iterations. In the example
`examples/FormationOCP` the line-to-triangle reconfiguration converges in 5 iterations, against 36
for the free satellites, at a cost only 0.7% higher. The four-satellite line-to-square morphing
converges in 3 iterations, but costs 4.6 times more than the free optimum. The free optimum leaves
the straight paths there.

\section formation_multistage Multistage reconfiguration

Astro::Formation::MultistageMorphing chains several changes of shape in one DAE. The formation goes
through the shapes \f$ \boldsymbol{\rho}^0, \ldots, \boldsymbol{\rho}^S \f$, the \f$ s \f$-th change
within the time window \f$ [a_s, b_s] \f$, and the shape is held between the windows. Each stage has
its own shape parameter,

\f[
\boldsymbol{\rho}_i(\boldsymbol{\sigma}) = \boldsymbol{\rho}_i^0 + \sum_{s=1}^S \sigma_s\,
(\boldsymbol{\rho}_i^s - \boldsymbol{\rho}_i^{s-1}),
\qquad \sigma_s'' = \chi_s(t)\,w_s,
\f]

where \f$ \chi_s \f$ is the indicator of the window. The stages are linked without interior-point
conditions: \f$ \sigma_s \f$ starts at rest at zero, cannot move before its window, and must be at
rest at one at the final time, so it is at rest at one when its window closes (it moves linearly
afterwards). The constraint rate gets the term \f$ -\sum_s (\Delta\boldsymbol{\rho}_j^s -
\Delta\boldsymbol{\rho}_0^s)\,\dot{\sigma}_s \f$, and the running cost the term
\f$ \frac{1}{2}m\sum_s (1 - \chi_s)(\ell w_s)^2 \f$, which fixes the shape accelerations outside
their windows (where they act on nothing) to zero, and vanishes at the optimum. The windows must end
on mesh nodes, so that the indicators are constant on each interval.

The problem `campaign` of the example is a six-orbit science campaign of four satellites: deployment
from the along-track line to a regular tetrahedron (1.5 orbits), science (1.5 orbits), shrinking to a
quarter of the size in 0.05 orbit (the stiff stage, with a peak thrust 24 to 97 times the holding
thrust and a mesh 7 times finer), science (1.45 orbits), and stowing back in the line (1.5 orbits):
377 intervals, 47 states and 6 controls, 78086 NLP variables. IPOPT converges in 14 iterations to
the tolerance 1e-10 (at 1e-12 the dual infeasibility stalls at about 5e-11), and the shrink, under
1% of the time, takes 85% of the cost.

\section formation_usage Usage

\code{.cpp}
#include <Astro/Formation.hh>
#include <Sandals/Collocation.hh>
#include <Sandals/Ipopt.hh>
#include <Sandals/RungeKutta/RadauIIA5.hh>

using namespace Astro;
using namespace Astro::Formation;

// Nondimensional units: unit radius and mean motion of the reference orbit
ReferenceOrbit const reference{1.0, 1.0, 0.6, 0.3, 0.2}; // mu, radius, i, RAAN, initial latitude
using Problem = Keeping<Coordinates::QUATERNIONIC, 4>;    // 4 satellites, index 2
auto problem = std::make_shared<Problem>(Model<Coordinates::QUATERNIONIC, 4>(1.0), reference,
  square(1.0e-3, Plane::RADIAL_CROSS), 2.0*PI);

// The value of the DAE, and its exact derivatives, at given states, derivatives, and controls
Problem::VectorF x{problem->x_ini()}, x_dot{Problem::VectorF::Zero()};
Problem::VectorU u{Problem::VectorU::Zero()}; // common acceleration (3)
auto F  = problem->residual(x, x_dot, u, 0.0);        // or problem->system()->F(...)
auto Jx = problem->system()->JF_x(x, x_dot, u, 0.0);  // exact (CppAD)

// Optimal control by Radau IIA collocation and IPOPT, from the rigid motion of the formation
constexpr Integer N{Problem::Sizes::N}, U{Problem::Sizes::U}, M{Problem::Sizes::M};
Sandals::Collocation<Real, 3, N, U, M> nlp(problem, Sandals::RadauIIA5Tableau<Real>(), 40);
nlp.guess([&] (Real t) {return problem->rigid_motion(t);}, [] (Real) {return Problem::VectorU::Zero().eval();});
Real J;
Sandals::ipopt_solve(nlp, Sandals::IpoptOptions(), J);
\endcode

\note Targets that include `Astro/Formation.hh` must link `Sandals::CppAD` (and `Sandals::Ipopt` to
solve the problems with IPOPT). The collocation of formations with four satellites stores
fixed-size matrices larger than the default Eigen stack limit: compile with, e.g.,
`EIGEN_STACK_ALLOCATION_LIMIT=1048576`.

\section formation_example Example and plots

`examples/FormationOCP/example_formation_ocp.cc` (built with `-DBUILD_EXAMPLES=ON`) solves the
square with fixed and free orientation and the line-to-triangle reconfiguration with
`tol = 1e-12`, and writes one CSV row per mesh node and Radau stage point: relative positions,
thrusts, controls, states, invariants, and constraints. The stage points show the discretization
error of the invariants, which the transcription only projects at the nodes.

\note IPOPT is sensitive to the accuracy of its KKT solves on these problems: set the MUMPS pivot
tolerance `mumps_pivtol = 1e-4` (with the default `1e-6` the free-orientation and the string
problems stall at an "acceptable" point).

\section formation_related Related work

Formation keeping as a constrained mechanical system has been studied in Cartesian coordinates, for
instance by Xing et al. (*Science in China E*, 2009) and, through the Udwadia–Kalaba equations, by
Cho and Udwadia (*Acta Astronautica*, 2010; *JGCD*, 2013), where the constraint forces act as
instantaneous feedback controls. Here the same holonomic Cartesian constraints are coupled with
element-based (equinoctial, quaternionic) Gauss variational equations, and the optimal control of
the resulting index-3 or index-2 DAE is solved by direct transcription with exact AD derivatives.
