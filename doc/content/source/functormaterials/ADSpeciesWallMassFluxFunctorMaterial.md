# ADSpeciesWallMassFluxFunctorMaterial

## Overview

This functor material computes the mass flux, $J$, of a species from the wall to the fluid of a segment of the [Path-integrated incompressible flow model](modules/thermal_hydraulics/theory_manual/path_integrated_incompressible_model/index.md).
It plays the same role for species transport as [ADDittusBoelterHTCFunctorMaterial.md] plays for energy transport.
The functor property takes the name of this object, or the name set with [!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/mass_flux_name).
[ADIncompressibleFluidSpeciesTransportSPScalarKernel.md] reads this functor through its [!param](/ScalarKernels/ADIncompressibleFluidSpeciesTransportSPScalarKernel/mass_flux) parameter.

The user selects the flux law with [!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/flux_law).
The material reads these coupled [ScalarVariables](syntax/Variables/index.md):

- the mass flow rate, [!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/mass_flow_rate),
- the segment temperature and the temperatures of the inlet and outlet neighbors, [!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/T_fluid), [!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/T_fluid_inlet) and [!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/T_fluid_outlet),
- the primary species concentration in the fluid, $C$, [!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/species_concentration),
- the concentrations of the dissociated atoms in the wall, $C_{w,j}$, [!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/wall_dissociated_atoms).

Each flux law uses only some of the other parameters.
The material errors at construction if an input that the selected law needs is missing.

## Bulk temperature and mass transfer coefficient

The `henry` and `sievert` laws use a mass transfer coefficient, $K_T$.
The material computes $K_T$ with the Linton-Sherwood correlation:

!equation
K_T = 0.023 \, Re^{0.8} \, Sc^{1/3} \, \frac{D}{D_h} \,

where $D$ is [!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/species_diffusivity), $D_h = 4 A / P_w$ is the hydraulic diameter, and $Re = \dot{m} s D_h / (A \mu)$ is the Reynolds number.
The material sets a floor of $10^{-3}$ on $Re$, as [ADDittusBoelterHTCFunctorMaterial.md] does.
The floor keeps the derivative of $Re^{0.8}$ finite at zero flow.
The Schmidt number is $Sc = \mu / (\rho D)$.
The smoothed sign of the mass flow rate is $s = \dot{m} / \sqrt{\dot{m}^2 + 10^{-8}}$.
The constant $10^{-8}\ \mathrm{kg^2/s^2}$ regularizes $s$ at zero flow.

The fluid properties $\mu$ and $\rho$ come from [!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/fluid_properties) at the bulk temperature, $T_m$.
[!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/use_fluid_node_temp) selects $T_m$:

- `true` (default): $T_m = T$, the fluid node temperature.
- `false`: $T_m = \left( T + T_{in} \right) / 2$, with $T_{in} = \frac{1}{2}(1-s) T_d + \frac{1}{2}(1+s) T_u$ the upwinded neighbor temperature.

This setting must match [!param](/ScalarKernels/ADIncompressibleFluidSpeciesTransportSPScalarKernel/use_fluid_node_temp) of the species transport kernel.

## Flux laws

### Henry's law (`henry`)

The wall and the fluid both transport dissociated atoms.
The flux assumes quasi-steady Henry's law:

!equation
J = K_T \left( \frac{S_f}{S_w} C_{w} - C \right) \,

where $S_w$ is the wall solubility, [!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/wall_solubility), and $S_f$ is the fluid solubility, [!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/fluid_solubility).

### Sievert's law (`sievert`)

The wall transports dissociated atoms and the fluid transports molecules.
The flux assumes quasi-steady Sievert's law.
For a homonuclear molecule:

!equation
J = K_T \left( S_f \left( \frac{C_{w}}{S_w} \right)^2 - C \right) \,

The flux $J$ is a molecule flux, because the fluid transports molecules.
The wall consumes two atoms for each molecule released.
A model of the wall must multiply this flux by two to get the atom flux out of the wall.

For a heteronuclear molecule, with the equilibrium constant $K_{eq}$, [!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/equilibrium_constant):

!equation
J = K_T \left( S_f \sqrt{K_{eq}} \prod_j \frac{C_{w,j}}{S_{w,j}} - C \right) \,

The equilibrium constant follows the MELCOR-TMAP convention:

!equation
K_{eq} = \frac{p_{ij}^2}{p_{ii} p_{jj}} \,

where $p_{ij}$ is the partial pressure of the heteronuclear molecule, and $p_{ii}$ and $p_{jj}$ are the partial pressures of the homonuclear molecules.
Its usual value is about 4.
Some TMAP8 verification cases, such as [ver-1ia](ver-1ia.md) and [ver-1kd](ver-1kd.md), use the constant $\eta$ in $p_{ij} = \eta \sqrt{p_{ii} p_{jj}}$ instead.
The two constants are related by $K_{eq} = \eta^2$.
Convert $\eta$ to $K_{eq}$ before use.

The equilibrium partial pressure of the molecule is $\sqrt{K_{eq}} \prod_j C_{w,j} / S_{w,j}$.
It follows from the chemical equilibrium of the molecule with the homonuclear molecules and from Sievert's law for each atom.
The fluid solubility, $S_f$, converts this pressure to the equilibrium fluid concentration.

### Rate balance (`rate`)

The flux comes from a rate balance of dissociation and recombination at the interface.
This law does not use the mass transfer coefficient.
The flux is a molecule flux.
It follows the molecule flux of the surface reaction model of MELCOR-TMAP and TMAP8, $J_m = k_d p - \sum_{i,j} k_r C_i C_j$, with the partial pressure $p = C / S_f$.

For a homonuclear molecule, the sum has one term:

!equation
J = k_r C_{w,1}^2 - \frac{k_d}{S_f} C \,

For a heteronuclear molecule, the sum counts each pair of different atoms twice, once as $i$ with $j$ and once as $j$ with $i$:

!equation
J = 2 k_r \prod_j C_{w,j} - \frac{k_d}{S_f} C \,

where $k_r$ is [!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/recombination_coeff) and $k_d$ is [!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/dissociation_coeff).
Both coefficients must be non-zero.

### Equilibrium (`equilibrium`)

This law is the limit of instantaneous transport at the interface.
The wall and the fluid are in equilibrium, so the transport resistance, $1/K_T$, is zero.
The material enforces this limit with a penalty method:

!equation
J = v_p \left( C_{eq} - C \right) \,

where $v_p$ is [!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/penalty_velocity).
The fluid concentration in equilibrium with the wall is $C_{eq} = S_f \, p_{eq}$.
The equilibrium partial pressure, $p_{eq}$, depends on [!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/species_form) and on [!param](/FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial/is_homonuclear):

- `atomic` (Henry-type): $p_{eq} = C_{w} / S_w$.
- `molecular`, homonuclear (Sievert-type): $p_{eq} = \left( C_{w} / S_w \right)^2$.
- `molecular`, heteronuclear: $p_{eq} = \sqrt{K_{eq}} \prod_j C_{w,j} / S_{w,j}$.

This law does not use the diffusivity.
The penalty velocity must be much larger than $|J| / C_{eq}$.
The relative error in the fluid concentration scales as $1 / v_p$.
The user must set a value, because the material has no default.

The `atomic` equilibrium, $C_{eq} = S_f C_w / S_w$, is the limit of the `henry` law when $K_T$ goes to infinity.

!syntax parameters /FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial

!syntax inputs /FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial

!syntax children /FunctorMaterials/ADSpeciesWallMassFluxFunctorMaterial
