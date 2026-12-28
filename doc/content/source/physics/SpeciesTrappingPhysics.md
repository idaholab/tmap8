# Species Trapping Physics using a Continuous Galerkin Finite Element discretization / SpeciesTrappingPhysics

This [Physics](syntax/Physics/index.md) creates ordinary differential equations at every
node to represent the local trapping / releasing of species.

The ordinary differential equation solved at every node is:

!equation
\dfrac{\partial c_i}{\partial t} + \frac{\alpha_t}{N} C_t^e C_s - \alpha_r C_t = 0

where $c_i$ are the species of interest, $\alpha_t$ is the trapping rate coefficient, which has dimensions of
$1/time$, $N$ is the atomic number density of the host material, $C_t^e$ is the
concentration of empty trapping sites, and $C_s$ is the concentration of the
mobile species, $C_t$ is the concentration of trapped species, $\alpha_r$ is the releasing rate
coefficient, which may be a function of temperature.
See the respective kernels for the definition of the rate coefficients.

## Objects created

The equation(s) are created using the following nodal kernels:

- A [TimeDerivativeNodalKernel.md] for the time derivative of the concentration of each species being trapped, if simulating a transient. This term is not added if the [Executioner](syntax/Executioner/index.md) is not transient
- A [TrappingNodalKernel.md] for the trapping term, with the clamps set by [!param](/Physics/SpeciesTrapping/SpeciesTrappingPhysics/clamped) (see [TrappingNodalKernel.md#clamped-trapping])
- A [ReleasingNodalKernel.md] for the releasing term

Additionally, the rate of release minus trapping of the species being trapped, scaled as needed, is added to the mobile concentration being
tracked using a [ScaledCoupledTimeDerivative.md] regular kernel.

No boundary conditions are created, the nodal kernels are created on the boundary nodes similarly to how they
are created in the nodes inside the volume.

## Clamped trapping

The parameter [!param](/Physics/SpeciesTrapping/SpeciesTrappingPhysics/clamped) is passed to the [TrappingNodalKernel.md] (or to the [TrappingNodalKernelDimensionless.md] if `dimensionless_species = true`) created by this `Physics`.
It is `true` by default.
Set [!param](/Physics/SpeciesTrapping/SpeciesTrappingPhysics/clamped) to `false` to remove the clamps on the trapping term.

## Lumped coupled time derivative

The parameter [!param](/Physics/SpeciesTrapping/SpeciesTrappingPhysics/lump_coupled_time_derivative) is passed to the `lumping` parameter of the [ScaledCoupledTimeDerivative.md] that couples each trapped species to the mobile species equation (see [ScaledCoupledTimeDerivative.md#mass-lumping]).
Its default value is `false`, which uses the consistent mass matrix.
This `Physics` does not create the time derivative of the mobile species.
The user or another `Physics` adds it.
For a fully lumped formulation, use a lumped time derivative for the mobile species too, for example [MassLumpedTimeDerivative.md].

The [Diffusion physics](syntax/Physics/Diffusion/index.md) creates a consistent [TimeDerivative.md] by default.
If the coupled term is lumped and this default is kept, the formulation is mixed: the coupled term is lumped, and the mobile term is consistent.
The mixed formulation conserves the total inventory.
It can still give negative mobile concentrations for a sharp front, although smaller ones than the consistent formulation.
To lump both terms, set `lump_time_derivative = true` in the Diffusion physics (`DiffusionCG` option in MOOSE).
This option needs a first-order Lagrange variable.

## Interaction with ActionComponents

The `SpeciesTrappingPhysics` can be defined on a regular mesh or it can be defined by specifying the `physics` parameter of an [ActionComponent](syntax/ActionComponents/index.md) to include the name of the particular `SpeciesTrappingPhysics`. The name of the `Physics` can be found nested under `[Physics/SpeciesTrapping/<name>]`.

When specified on an `ActionComponent`, the block restriction of the component is added to the domain of definition of the `SpeciesTrappingPhysics`.
Certain parameters of the `SpeciesTrappingPhysics` can be specified on components that are specifically implemented to interact with the
`SpeciesTrappingPhysics`. For example, the [!param](/ActionComponents/Structure1D/species) and
[!param](/ActionComponents/Structure1D/species_initial_concentrations) parameters can be specified on a [Structure1D.md].
The `SpeciesTrappingPhysics` will then take care of defining the variable and its initial condition, on the subdomains of the `Structure1D`.

!syntax parameters /Physics/SpeciesTrapping/SpeciesTrappingPhysics

!syntax inputs /Physics/SpeciesTrapping/SpeciesTrappingPhysics

!syntax children /Physics/SpeciesTrapping/SpeciesTrappingPhysics
