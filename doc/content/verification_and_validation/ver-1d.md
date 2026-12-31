# ver-1d

# Permeation Problem with Trapping

## Test Description

This verification problem is taken from [!cite](longhurst1992verification), and it has been updated and extended in [!cite](Simon2025). It models permeation through a membrane with a constant source in which traps are operative. We solve the following equations

\begin{equation}
    \label{eqn:diffusion_mobile}
    \frac{dC_M}{dt} = \nabla \cdot D \nabla C_M - f_{T/M} \frac{dC_T}{dt},
\end{equation}
\begin{equation}
    \label{eqn:trapped_rate}
    \frac{dC_T}{dt} = \alpha_t  \frac {C_T^{empty} C_M } {(N f_{T/M})} - \alpha_r C_T,
\end{equation}
and
\begin{equation}
    C_T^{empty} = C_{T0} N - f_{T/M} C_T ,
\end{equation}
where $C_M$ and $C_T$ are the concentrations of the mobile and trapped species respectively, $D$ is the diffusivity of the mobile species, $\alpha_t$ and $\alpha_r$ are the trapping and release rate coefficients, $f_{T/M}$ is a user-defined numerical factor converting the magnitude of $C_T$ to be closer to $C_M$ for better numerical convergence, $C_{T0}$ is the fraction of host sites that can contribute to trapping, $C_T^{empty}$ is the concentration of empty trapping sites, and $N$ is the host density.

The breakthrough time may have one of two limiting values depending on whether the trapping is in the effective diffusivity or strong-trapping regime. A trapping parameter is defined by:

\begin{equation}
  \label{eqn:zeta}
    \zeta = \frac{\lambda^2 \nu}{\rho D_0} \exp \left( \frac{E_d - \epsilon}{kT} \right) + \frac{c}{\rho}
\end{equation}

where

$\lambda$ = lattice parameter

$\nu$ = Debye frequency ($\approx$ $10^{13} \; s^{-1}$)

$\rho$ = trapping site fraction

$D_0$ = diffusivity pre-exponential

$E_d$ = diffusion activation energy

$\epsilon$ = trap energy

$k$ = Boltzmann's constant

$T$ = temperature

$c$ = dissolved gas atom fraction

The discriminant for which regime is dominant is the ratio of $\zeta$ to c/$\rho$. If $\zeta$ $\gg$ c/$\rho$, then the effective diffusivity regime applies, and the permeation transient is identical to the standard diffusion transient, with the diffusivity replaced by an effective diffusivity

\begin{equation}
\label{eqn:Deff}
    D_{eff} = \frac{D}{1 + \frac{1}{\zeta}}
\end{equation}

to account for the fact that trapping leads to slower transport, with $D$ the diffusivity of the mobile species through the material.

## Analytical solution

In [!cite](longhurst1992verification), the breakthrough time, defined as the intersection of the steepest tangent to the diffusion transient with the time axis, is given by

\begin{equation}
\label{eqn:tau_be}
    \tau_{b_e} = \frac{l^2}{2 \; \pi^2 \; D_{eff}}
\end{equation}

where $l$ is the thickness of the slab. The permeation transient is then given by

\begin{equation}
\label{eqn:Jp}
    J_p = \frac{C_0 D}{l} \left\{ 1 + 2 \sum_{m=1}^{\infty} \left[ (-1)^m \exp \left( -m^2 \frac{t}{2 \; \tau_{b_e}} \right) \right] \right\}
\end{equation}

[!cite](longhurst2005verification) where $\tau_{b_e}$ is defined in [eqn:tau_be]

In the deep-trapping limit, $\zeta$ $\approx$ c/$\rho$, and no permeation occurs until essentially all the traps have been filled. Then the system quickly reaches steady-state. The breakthrough time is given by

\begin{equation}
\label{eqn:tau_bd}
    \tau_{b_d} = \frac{l^2 \rho}{2 \; C_0 \; D}
\end{equation}

where $C_0$ is the steady dissolved gas concentration at the upstream (x = 0) side.

Using TMAP8 we examine these two different regimes, one where diffusion is the rate-limiting step, and one where trapping is the rate-limiting step. The upstream-side starting concentration of 0.0001 atom fraction, a diffusivity of 1 $m^2$/s, a trapping site fraction of 0.1, $\lambda^2 = 10^{-15} \; m^2$, and a temperature of 1000 K is considered.

!alert warning title=Clamped trapping is now the default
The trapping nodal kernels now clamp the trapping term by default, see [TrappingNodalKernel.md#clamped-trapping].
The results in this page use the clamped term.
The TMAP8 paper [!cite](Simon2025) used the unclamped term (`clamped = false`).
In the trapping-limited case with the fine mesh and time step, the unclamped term gave a negative minimum trapped concentration of $-0.15$ (output value).
The clamped term removes this unphysical value (the minimum is $-1 \times 10^{-8}$).
The breakthrough times at 10 %, 50 % and 99 % of the plateau permeation change by less than 1 s of about 480 s, and the plateau permeation changes by $2 \times 10^{-6}$ (relative).

!alert warning title=Mass lumping is now used in this case
The input files now lump the mass matrix of the mobile species equation.
They use [MassLumpedTimeDerivative.md] for the time derivative of the mobile species and [ScaledCoupledTimeDerivative.md] with lumping for the time derivative of the trapped species, see [ScaledCoupledTimeDerivative.md#mass-lumping].
The earlier input files used the consistent mass matrix, including those used in [!cite](Simon2025).
Lumping keeps the mobile concentration non-negative in this case.
The results, however, are only slightly affected.

## Results and comparison against analytical solution

### Diffusion-limited

For the effective diffusivity limit, we selected $\epsilon/k = 100$ K to give $\zeta = 91.47 c/\rho$. The comparison results are presented in [ver-1d_comparison_diffusion] with a root mean square percentage error of RMSPE = 0.97% for $t \geq 0.4$ s.

!media comparison_ver-1d.py
       image_name=ver-1d_comparison_diffusion.png
       style=width:50%;margin-bottom:2%;margin-left:auto;margin-right:auto
       id=ver-1d_comparison_diffusion
       caption=Permeation history of a slab subject to effective-diffusivity limit trapping.

### Trapping-limited

For the deep trapping limit we took $\epsilon/k = 10000$ K to give $\zeta = 1.00454 c/\rho$.  The comparison results are presented in [ver-1d_comparison_trapping].

!media comparison_ver-1d.py
       image_name=ver-1d_comparison_trapping.png
       style=width:50%;margin-bottom:2%;margin-left:auto;margin-right:auto
       id=ver-1d_comparison_trapping
       caption=Permeation transient in a slab subject to strong trapping.

#### Notes

The trapping test input file can generate oscillations in the solution due to the feedback loop between the diffusion PDE and trap evolution ODE. In order for the oscillations to not take over the simulation, it seems
that the ratio of the inverse of the Fourier number must be kept
sufficiently high, e.g. $h^2 / (D * dt)  \gg 1$. Included in this directory are three
`png` files that show the permeation for different `h` and `dt` values. They are
summarized below:

- `nx-80.png`: `nx = 80` and `dt = .0625`
- `nx-40.png`: `nx = 40` and `dt = .25`
- `nx-20.png`: `nx = 20` and `dt = 1`

The oscillations in the permeation graph go away with increasing fineness in the
mesh and in `dt`.

To keep the oscillations damped, the verification is run with nx=1000 and an adaptive time stepper with an initial time step of $10^{-6}$. Additionally, the boundary condition (BC) on the diffusion variable $C_M$ is increased gradually from the initial condition value of the variable (zero) to one over using the function

\begin{equation}
    C_M(x=0) = \tanh(3t).
\end{equation}

This takes the BC to 99.5% of its actual value in 3 s, which is a small fraction of the breakthrough time of 500 s.
It therefore reduces numerical oscillations without affecting the expected solution.

## Input files

!style halign=left
The input files for the cases where diffusion and trapping are the rate limiting processes can be found at [!file](/ver-1d-diffusion.i) and [!file](/ver-1d-trapping.i), respectively. These input files are different from the input files used as tests in TMAP8. To limit the computational costs of the test cases, the tests run a version of the files with a coarser mesh and fewer time steps. More information about the changes can be found in the test specification file for this case, namely [!file](/ver-1d/tests).

!bibtex bibliography
