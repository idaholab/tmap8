# ADIncompressibleFluidSpeciesTransportSPScalarKernel

## Overview

This class implements the steady-state residual of the species transport equation for the [Path-integrated incompressible flow model](modules/thermal_hydraulics/theory_manual/path_integrated_incompressible_model/index.md). It requires a coupled variable mass flow rate, a coupled variable fluid temperature, a coupled variable upstream fluid temperature, a coupled variable downstream fluid temperature, a coupled variable upstream concentration, a coupled variable downstream concentration, and coupled variable wall species concentrations that compose the primary species, all given as coupled [ScalarVariables](syntax/Variables/index.md). It operates on the segment primary species concentration, $C$:

!equation
0 = \frac{\dot{m}}{2 L A \rho_{ref}} \left(1 - s\right) C_d - \frac{\dot{m}}{2 L A \rho_{ref}} \left(1 + s\right) C_u + \frac{\dot{m} s}{L A \rho_{ref}} C - \sum_{i=1}^{N_p} C_{p,i} \lambda_{p,i} + C \lambda - \frac{J P_w}{A} \,

where $s = \dot{m} / \sqrt{\dot{m}^2 + 10^{-8}}$ is a smoothed sign of the mass flow rate (equal to $|\dot{m}| / \dot{m}$ away from zero flow, with the constant $10^{-8}\ \mathrm{kg^2/s^2}$ regularizing it at $\dot{m} = 0$). The density $\rho_{ref}$ is the density of the reference liquid at $T_m$ if [!param](/ScalarKernels/ADIncompressibleFluidSpeciesTransportSPScalarKernel/reference_fp) is given (for draining problems), and the fluid density $\rho$ otherwise. The bulk temperature, $T_m$, at which $\rho$, the viscosity, the mass transfer coefficient, and (for heteronuclear solvent species) the concentration-to-pressure conversion are evaluated, is selected with [!param](/ScalarKernels/ADIncompressibleFluidSpeciesTransportSPScalarKernel/use_fluid_node_temp):

- `false`: $T_m = \left( T + T_{in} \right) / 2$, with $T_{in} = \frac{1}{2}(1-s) T_d + \frac{1}{2}(1+s) T_u$ the upwinded neighbor temperature (segment average).
- `true` (default): $T_m = T$, the fluid node temperature. This should match the setting of the coupled energy kernel, [ADIncompressibleEnergySPScalarKernel.md], so that the fluid properties seen by the temperature and species equations are consistent.

Note, use of this kernel with transient problems also necessitates the use of a [ODETimeDerivative.md] or [ADScalarTimeDerivative.md], which adds the time derivative of the segment concentration, $\frac{dC}{dt}$, to the residual.

The wall flux, $J$, is computed differently depending on the [!param](/ScalarKernels/ADIncompressibleFluidSpeciesTransportSPScalarKernel/fluid_type) parameter. If the [!param](/ScalarKernels/ADIncompressibleFluidSpeciesTransportSPScalarKernel/fluid_type) is "solvent" then the flux is computed assuming quasi-steady Sievert's law, assuming the wall transports dissociated atoms and the fluid transports molecules. If the [!param](/ScalarKernels/ADIncompressibleFluidSpeciesTransportSPScalarKernel/fluid_type) is "metal" then the flux is computed assuming quasi-steady Henry's law, assuming both the wall and the fluid transport dissociated atoms. If the [!param](/ScalarKernels/ADIncompressibleFluidSpeciesTransportSPScalarKernel/fluid_type) is "gas" then the flux is computed from a rate balance of atom dissociation and recombination at the interface.

This kernel takes a fluid properties object based on the [SinglePhaseFluidProperties.md] base class. It is derived from [ADIncompressibleEnergySPScalarKernel.md] and shares its flow, geometry, and temperature inputs; the inherited `heat_transfer_coefficient` parameter is not used by this kernel and need not be provided.
It also takes functor inputs for flow area, perimeter, and length.
All parameters are defined as functors,
which should allow versatility in accepting a variety of input arguments. Furthermore, being functors, it is possible for them to be controlled via [Controls](syntax/Controls/index.md) as supplied [Postprocessors](syntax/Postprocessors/index.md), for example.

Some consideration should be given to the [!param](/ScalarKernels/ADIncompressibleFluidSpeciesTransportSPScalarKernel/is_implicit) parameter. This term allows the user to select whether the solve
should be done with the current or the previous state values of functor properties. This may allow the system to evolve more slowly which may avoid some issues with respect to divergence of particularly unstable systems.

As a reminder, the system of variables should be defined with the [!param](/Variables/family) attribute set to `SCALAR` for each variable.

!syntax parameters /ScalarKernels/ADIncompressibleFluidSpeciesTransportSPScalarKernel

!syntax inputs /ScalarKernels/ADIncompressibleFluidSpeciesTransportSPScalarKernel

!syntax children /ScalarKernels/ADIncompressibleFluidSpeciesTransportSPScalarKernel
