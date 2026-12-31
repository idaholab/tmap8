# TrappingNodalKernel

!syntax description /NodalKernels/TrappingNodalKernel

## Overview

This object implements the residual

\begin{equation}
\frac{\alpha_t}{N} C_t^e C_s
\end{equation}

where $\alpha_t$ is the trapping rate coefficient, which has dimensions of
1/s, $N$ is the atomic number density of the host material, $C_t^e$ is the
concentration of empty trapping sites, and $C_s$ is the concentration of the
mobile species.
$\alpha_t$ is defined as
\begin{equation}
\alpha_t = \alpha_{t0} \exp(-\epsilon / T),
\end{equation}
with $\alpha_{t0}$ being the pre-exponential factor in units of 1/s, $\epsilon$ being the trapping energy in units of Kelvin, and $T$ being the temperature in units of Kelvin.

As outlined in [getting_started/tmap8_user_notes.md#scaling exact=True], it is important
to scale different species numerical concentrations to the same order of magnitude
in order to have robust (non)linear solves. Unfortunately, incorporation of scaling
tends to obfuscate residual-computing objects a bit, including
`TrappingNodalKernel`. Hopefully we can make things clear here, however. Let's
imagine that the trapped concentration is 1000 times greater than the mobile
concentration. We can bring the trapped concentration to the same numerical
level of the mobile concentration by changing the trapped concentration units
from #/volume to k#/volume where 'k' denotes kilo. Now let's figure out how this
transformation fits into `TrappingNodalKernel`. `TrappingNodalKernel` is
producing trapped species, so consequently its residual must have units (in our
example) of k#/(volume*s). Trapped concentrations have units of k#/volume
and the mobile concentration and host density ($N$) have units of
#/volume. `TrappingNodalKernel` computes the empty trapping sites concentration,
$C_t^e$ in the following way:


!listing src/nodal_kernels/TrappingNodalKernelBase.C
         start=Real empty_trapping_sites
         end=_occupancy_weights[i];
         include-end=True

The trapping concentration, in units of k#/volume, is converted to units of
#/volume by multiplying by `trap_per_free` which, in this example of k#/volume
trapping concentration and #/volume mobile concentration, has a value of
1000 #/(k#). For the dimensional `TrappingNodalKernel`, the residual denominator
is `N * trap_per_free`, so the residual is computed with the code


!listing src/nodal_kernels/TrappingNodalKernelBase.C
         start=return -_trapping_rate_coefficient * std
         end=empty_trapping_sites * mobile_concentration
         include-end=True

Let's carry through the units: 1/s * #/volume * #/volume / (#/volume * 1000 #/(k#)) ->
k#/(s*volume) which is exactly the units that we needed.

## Clamped trapping

The trapping term is the product of two unknowns, the concentration of empty trapping sites and the mobile concentration.
In an implicit time step, this product can give two solutions to the equation, including an unphysical one.
The physical value has a positive mobile concentration and a positive trapped concentration below the trap capacity.
The unphysical solution has a negative mobile concentration and a trapped concentration above the trap capacity.

By default, [!param](/NodalKernels/TrappingNodalKernel/clamped) is `true`.
The trapping term then uses $\max(C_s, 0)$ instead of $C_s$.
It also clamps the concentration of empty trapping sites $C_t^e$ to the range $[0, C_{t0} N]$.
Here, $C_{t0}$ is the fraction of host sites that can trap.
Set it with [!param](/NodalKernels/TrappingNodalKernel/Ct0).
The product $C_{t0} N$ is the trap capacity.
The second solution is then not a solution of the time step.
The residual and the Jacobian use the same clamps.
Where a clamp is active, the term does not depend on the clamped quantity, so its derivative is zero.

The residual does not change where $C_s \ge 0$ and $0 \le C_t^e \le C_{t0} N$.
Set [!param](/NodalKernels/TrappingNodalKernel/clamped) to `false` to remove the clamps.

!alert note
This option changes the equation.
It is different from the MOOSE Bounds system, which sets a lower or upper bound on a variable through the [`[Bounds]` block](syntax/Bounds/index.md).
The Bounds system limits the solution during the Newton iterations.
The clamp changes the trapping term in the residual and the Jacobian.

## Mass lumping

The trapped species is a nodal variable.
Its time derivative, [TimeDerivativeNodalKernel.md], uses the value at each node and is lumped by definition.
The coupling of the trapped species into the mobile species equation uses [ScaledCoupledTimeDerivative.md].
Set its `lumping` parameter to `true` to use the same lumped mass matrix for both species (see [ScaledCoupledTimeDerivative.md#mass-lumping]).

!syntax parameters /NodalKernels/TrappingNodalKernel

!syntax inputs /NodalKernels/TrappingNodalKernel

!syntax children /NodalKernels/TrappingNodalKernel
