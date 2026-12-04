# CactuarF
1D First-order Godunov code - Fortran version

# 1. Introduction
## The Euler Equations
The aim of CactuarF is to provide a simple numerical solver for the Euler equations in 1 dimension. In conservative form, the Euler equations are:

$$\mathbf{U}_t + \mathbf{F}(\mathbf{U})_x = 0$$

Where:

$$\mathbf{U} = \begin{bmatrix}\rho \\\ \rho u \\\ E\end{bmatrix}$$

$$\mathbf{F} = \begin{bmatrix}\rho u \\\ \rho u^2 + p\\\ u(E+p)\end{bmatrix}$$

## The Godunov Method
The Godunov method allows us to discretise the conservative equations above to produce a mechanism to step through time to reach a solution. For a given cell at index i, the update to go from timestep n to timestep n+1 is:

$$\mathbf{U}_i^{n+1} =  \frac{\Delta t}{\Delta x}  \left ( \mathbf{F}_{i-\frac{1}{2}} - \mathbf{F}_{i+\frac{1}{2}} \right )$$

Where the intercell numerical flux (F) is given by:

$$\mathbf{F}_{i+\frac{1}{2}} = \mathbf{F}(\mathbf{U}_{i+\frac{1}{2}}(0))$$

To determine these fluxes, we construct Riemann problems on each cell boundary, and solve them at the point:

$$S = \frac{x}{t} = 0$$

Note that Riemann solvers generally work in terms of the vector of primitive variables:

$$\mathbf{W} =  \begin{bmatrix}\rho\\\u\\\p\end{bmatrix}$$

We need to convert this vector into the vector of conserved quantities, F. For density and momemtum, this is trivial. For energy, we use:

$$E = \rho(\frac{1}{2}u^2 + e)$$

Where, for an **ideal gas**, e is given by:

$$e = \frac{p}{\rho(\gamma - 1)}$$

Where gamma is the ratio of specific heats. Note that this scheme is stable only where the timestep obeys the relation:

$$\Delta T = \frac{C_{cfl}\Delta x}{S^n_{max}}$$

Where:

$$0 < C_{cfl} \le 1$$

And S is the maximum wavespeed in the problem. For a 1D code like this, the maximum wavespeed is easy determined by averaging the interface wave speeds from the Riemann solutions. However, extended to multiple dimensions, such an averaging is unstable, so it is more common to use an estimate for S. In this code, the following estimate is used:

$$S^n_{\mathrm{max}} = \mathrm{max} \{|u^n_i| + a^n_i \}$$

Note that estimating S in this way can underestimate the wave speed, and thus create an unstabel timestep. This means that the range of values for C needs to be constrained below one. Testing has suggested that C in the following range is generally stable:

$$0 < C_{cfl} \le 0.7$$

## Boundary Conditions
Boundary conditions in a 1D Godunov code are easy to deal with. Consider the following mesh:

![Full 1D Mesh](/images/mesh1.png)

Here the cells L and R represent the ends of the regular mesh, so for example in the standard Sod problem setup the left hand edge of cell L would be at x=0.0cm, and the right hand edge of cell R would be at x=1.0cm. We then simply extend the mesh by one cell in each direction, to Lb and Rb. The state in these cells is kept constant, and is initialised at t=0 depending on the nature (reflective or transmissive) of the boundary condition. Currently, CactuarF only supports transmissive boundary conditions, defined as:

$$\mathbf{U}(Lb) = \mathbf{U}(L)$$

and,

$$\mathbf{U}(Rb) = \mathbf{U}(R)$$

These boundary cells are used to determine the left-hand and right-hand fluxes on cells L and R respectively.

# 2. The CactuarF code
## Concurrent loops

The solver uses standard `DO CONCURRENT` locality clauses and a Fortran 2023
`REDUCE` clause for the maximum wave speed. A compiler can execute these loops
sequentially or in parallel. Use a compiler that supports these clauses, such as
GNU Fortran 16, or build with the local LFortran Makefile using
`make -C lf_makefile`.

## Input Deck Format

```
&input
    ncells = 3000,
    L = 1.0,
    x0 = 0.5,
    gamma = 1.4,
    dtmax = 0.1,
    CFL = 0.6
/
```

Fluxes at equal-gamma faces use the TRRS solver. Existing input decks may
still include `solver`.

## Two-material Sod problem

Set `gamma_right` in the input deck to enable a second ideal-gas material.
`gamma` applies to the material initially left of `x0`, and `gamma_right`
applies to the material initially right of it. Both must exceed one. Omitting
`gamma_right` or setting it to zero selects the original single-material run.
The two-material CSV includes `right_volume_fraction` so that cells with
values strictly between zero and one can be identified as mixed cells.

Run `./build/src/cactuarf example/sod-two-materials.in` from the repository
root to test two materials with identical gammas on 3,000 cells. Then use
`python3 sod/compare.py output.f001.csv` to compare against the reference.
See the [numerical model](cacuar.md#two-material-cells) for the mixture
equation of state and interface treatment.

## Sod regression check

Validate every future code modification against the
[3,000-cell Sod reference](reference/sod-3000/README.md). Each of density,
pressure, and total energy density must have the same or lower mean absolute
error as the reference run.
