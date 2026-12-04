# CactuarF numerical method and implementation

CactuarF evolves the one-dimensional Euler equations for an ideal gas on a
uniform mesh. It uses a first-order finite-volume Godunov method with an
approximate Riemann solver at each cell face. The executable runs the Sod
shock-tube problem, in which a pressure and density jump in an initially
stationary gas produces a left-going rarefaction, a contact discontinuity, and
a right-going shock.

## Governing equations

Mass, momentum, and total energy obey

$$
\frac{\partial \mathbf U}{\partial t} + \frac{\partial \mathbf F(\mathbf U)}{\partial x}=0,
\qquad
\mathbf U=\begin{bmatrix}\rho\\\rho u\\E\end{bmatrix},
\qquad
\mathbf F=\begin{bmatrix}\rho u\\\rho u^2+p\\u(E+p)\end{bmatrix}.
$$

Here $\rho$ is density, $u$ is velocity, $p$ is pressure, and $E$ is total
energy per unit volume. For an ideal gas with ratio of specific heats
$\gamma$, the specific internal energy $e$ and sound speed $a$ satisfy

$$
e=\frac{p}{(\gamma-1)\rho},\qquad
E=\rho e+\tfrac12\rho u^2,\qquad
a=\sqrt{\frac{\gamma p}{\rho}}.
$$

The time integrator advances the conserved quantities $\mathbf U$. The
interface solver works with the primitive variables $(\rho,u,p)$. Given a
conserved state with momentum density $m$, the ideal-gas conversion is
$u=m/\rho$ and $p=(\gamma-1)(E-m^2/(2\rho))$.

## Finite-volume update

The domain $[0,L]$ has $N$ physical cells of width $\Delta x=L/N$ and
centres $x_i=(i-\tfrac12)\Delta x$. Integrating the conservation law over
each cell and taking one explicit time step gives

$$
\mathbf U_i^{n+1}=\mathbf U_i^n
+\frac{\Delta t}{\Delta x}
\left(\widehat{\mathbf F}_{i-1/2}^n-
      \widehat{\mathbf F}_{i+1/2}^n\right).
$$

Each interface flux is shared by its two neighbouring cells and enters their
updates with opposite signs. Summing over the mesh therefore leaves only the
boundary fluxes, up to rounding. The scheme uses piecewise constant states
within cells and a single forward update per step, giving first-order
accuracy in space and time in smooth regions.

At a face $x_f$, the two neighbouring primitive states define a local Riemann
problem. Its wave pattern depends on the similarity coordinate
$\xi=(x-x_f)/\tau$, where $\tau$ is the time elapsed since the start of the
local problem. The numerical flux is the Euler flux evaluated at the state
sampled at $\xi=0$, the position of the stationary face.

## Interface Riemann solver

The two nonlinear waves enclose two star states, separated by a contact
moving at $u_*$. Pressure $p_*$ and velocity $u_*$ are shared across the
contact, while density can jump. The active two-rarefaction Riemann solver
(TRRS) estimates the star state by applying the isentropic wave relation on
both sides. With $k$ denoting either side and
$z=(\gamma-1)/(2\gamma)$, the rarefaction pressure function is

$$
f_k(p)=\frac{2a_k}{\gamma-1}\left[(p/p_k)^z-1\right].
$$

Matching the left and right star velocities,
$u_L-f_L(p_*)=u_R+f_R(p_*)$, gives a closed-form estimate. The implementation
computes the velocity first, using $q=(p_L/p_R)^z$,

$$
u_*=
\frac{q u_L/a_L+u_R/a_R+2(q-1)/(\gamma-1)}
     {q/a_L+1/a_R}.
$$

It then inverts each side's rarefaction relation and averages the two
pressure evaluations in floating-point arithmetic.

$$
p_{\ast}=\tfrac12\left[
p_{L}\left(1+\frac{\gamma-1}{2a_{L}}(u_{L}-u_{\ast})\right)^{1/z}+
p_{R}\left(1+\frac{\gamma-1}{2a_{R}}(u_{\ast}-u_{R})\right)^{1/z}
\right],
\qquad
\rho_{\ast k}=\rho_{k}(p_{\ast}/p_{k})^{1/\gamma}.
$$

The sampling routine first selects the left side when $\xi<u_*$ and the
right side otherwise. It classifies the selected wave as a shock when
$p_*>p_k$ and uses a pressure-dependent shock speed. For a rarefaction it
compares $\xi$ with the head and tail speeds, $u_k\mp a_k$ and
$u_*\mp a_k(p_*/p_k)^z$, using minus on the left and plus on the right.
Depending on the location of the face, the sampler returns the initial
state, the star state, or the isentropic state inside a rarefaction fan.
When sampling an approximate star state, it uses the density supplied by the
solver, so TRRS retains its isentropic density estimate even on a side
classified as a shock.

## Program flow and source layout

[The driver](src/cactuar.f95) reads the optional Fortran `&input` namelist
from the first command-line argument, then allocates single-precision
arrays for cell quantities and face fluxes. The input controls `ncells`,
`L`, `x0` (membrane position), `gamma`, `dtmax` (per-step cap), and
`CFL`. The legacy `solver` field remains accepted. The default values are
3,000 cells, $L=1$, $x_0=0.5$, $\gamma=1.4$, `dtmax = 0.1`, and
`CFL = 0.6`. The initial primitive states are $(1,0,1)$ on the left and
$(0.125,0,0.1)$ on the right. A cell gets the left state when its right
edge is at or to the left of `x0`. An unaligned membrane is therefore
represented at a cell face.

Physical cells use indices `1:ncells`. Ghost cells `0` and `ncells+1`
receive copies of their adjacent physical cells during initialisation and
hold those values for the run. The face arrays use `1:ncells+1`. Face
`i` sits between cells `i-1` and `i`, so cell `i` takes the difference
between flux entries `i` and `i+1`.

Each step computes a time step, evaluates every face flux from the old
primitive arrays, updates the conserved arrays and primitive variables,
and checks for negative pressure. The primitive update computes velocity
from the new momentum and density before recovering pressure from the
updated total energy. Independent cell and face operations
use `DO CONCURRENT` with explicit locality, and the wave-speed estimate
uses a Fortran 2023 `REDUCE(MAX:S)` clause.

| Source | Role |
| --- | --- |
| [`flux.f95`](src/flux.f95) | Selects the equal-gamma or two-gamma Riemann solve and evaluates the three Euler flux components from the sampled state. |
| [`riemann.f95`](src/riemann.f95), [`riemann_api.f95`](src/riemann_api.f95) | Define the solver wrapper and its pure procedure interface. The wrapper computes the star state, samples the interface, and reconstructs total energy. |
| [`riemann_solvers.f95`](src/riemann_solvers.f95) | Implements TRRS, two primitive-variable approximations (PVRS), and a two-shock approximation (TSRS). The executable uses TRRS at equal-gamma faces. |
| [`riemann_sampler.f95`](src/riemann_sampler.f95) | Computes wave speeds and fan states, selects the interface state, and computes star densities when the solver requests exact sampling. |
| [`riemann_exact.f95`](src/riemann_exact.f95) | Contains an iterative solver intended to find the root of $f_L(p)+f_R(p)+u_R-u_L=0$ using Newton iteration with shock or rarefaction relations on each side. |
| [`text_output.f95`](src/text_output.f95) | Writes `output.f001.csv` with one row per physical cell and columns for index, position, density, pressure, velocity, and specific internal energy. |

## Two-material cells

The optional `gamma_right` input assigns a separate ideal gas to the right
of the initial diaphragm. Each cell tracks the right material's volume
fraction $\alpha$. A diaphragm that cuts a cell initializes its fraction
from the geometry and its density and energy from volume-weighted averages
of the initial states. The mixture uses a single velocity and pressure. Its
effective ratio of specific heats follows by adding the internal energy
densities of the phases at common pressure.

$$
\frac{1}{\gamma_{\mathrm{mix}}-1}
=\frac{1-\alpha}{\gamma_L-1}+\frac{\alpha}{\gamma_R-1}.
$$

The total density, momentum, and energy still use the conservative update.
The volume fraction satisfies $\partial_t\alpha + u\,\partial_x\alpha=0$.
The driver advances it with first-order upwind advection using the sampled
face velocity and bounds it to $[0,1]$. This spreads the material interface
over cells and can increase the local error near it. The model tracks
composition by volume and evolves the total fluid mass.

The face solver uses TRRS if the two effective gammas match. At a face
between unequal gammas, it finds the common star pressure by bisecting the
sum of the two pressure wave curves, with each side using its own effective
gamma. The sampler uses the gamma of the side it selects to recover the
state and total energy. For unequal material gammas the CFL estimate uses
the local effective gamma and the absolute velocity. The original
single-material and equal-gamma runs retain the original time-step rule.

## Details that affect the current results

- A CFL estimate based on the Euler characteristic speeds $u-a$, $u$,
  and $u+a$ uses $\max_i(|u_i|+a_i)$. For a single gamma the driver reduces
  $S=\max(0,\max_{i=1}^{N+1}(u_i+a_i))$ and takes
  $\Delta t=\min(\texttt{dtmax},\mathrm{CFL}\,\Delta x/S)$. The signed
  velocity can underestimate the fastest characteristic for negative flow.
- The loop checks `t > 0.25` after updating the cells and before adding
  the current step to `t`. The step size is independent of the remaining
  time, so the output can include an additional update beyond the first
  step that crosses the nominal end time. The loop also has a one-million
  step limit.
