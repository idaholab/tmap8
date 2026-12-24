# Test the equilibrium flux law (instantaneous transport limit enforced with a penalty velocity)
# for a single wall species. The default is a homonuclear molecule (Sievert-type equilibrium).
# cli_args select the atomic (Henry-type) form.

wall_concentration_value = 0.04 # mol/m^3
# Penalty velocity [m/s]. The relative equilibrium error scales as 1/penalty_velocity. It is about
# 8e-4 at 100 m/s for the molecular case.
penalty_velocity = 100
species_form = molecular
wall_solubility_value = 2.25e-02 # mol/Pa^0.5/m^3, same as wall_sievert_solubility in base.i
# Equilibrium partial-pressure ratio set by the wall atoms: (C_w / S_w)^2 for the molecular case
equilibrium_pressure_ratio = '${fparse ${wall_concentration_value}^2 / ${wall_solubility_value}^2}'

!include base.i

[Variables]
  [wall_concentration]
    family = SCALAR
    initial_condition = ${wall_concentration_value}
  []
[]

[FunctorMaterials]
  [wall_mass_flux]
    type = ADSpeciesWallMassFluxFunctorMaterial
    flux_law = equilibrium
    species_form = ${species_form}
    mass_flow_rate = mass_flow_rate_var
    fluid_properties = water
    T_fluid = temperature_var
    T_fluid_inlet = inlet_temperature_var
    T_fluid_outlet = outlet_temperature_var
    species_concentration = concentration_var
    reference_pressure = ${reference_pressure}
    flow_area = ${pipe_area}
    wetted_perimeter = '${fparse 2*3.14159* ${pipe_radius}}'
    use_fluid_node_temp = ${use_node_temp}
    wall_dissociated_atoms = 'wall_concentration'
    fluid_solubility = '${fluid_solubility}'
    wall_solubility = '${wall_solubility_value}'
    penalty_velocity = ${penalty_velocity}
  []
[]

[ScalarKernels]
  [concentration_RHS]
    type = ADIncompressibleFluidSpeciesTransportSPScalarKernel
    mass_flow_rate = 'mass_flow_rate_var'
    inlet_temperature = 'inlet_temperature_var'
    outlet_temperature = 'outlet_temperature_var'
    wall_temperature = 'wall_temperature_var'
    area = ${pipe_area}
    fp = water
    length = ${pipe_length}
    perimeter = '${fparse 2*3.14159* ${pipe_radius}}'
    reference_pressure = ${reference_pressure}
    variable = concentration_var
    is_implicit = True
    use_fluid_node_temp = ${use_node_temp}
    temperature = 'temperature_var'
    upstream_concentration = 'inlet_concentration_var'
    downstream_concentration = 'outlet_concentration_var'
    precursors = 'precursor_concentration_var'
    precursor_half_lives = '${precursor_half_life}'
    half_life = '${primary_half_life}'
    mass_flux = wall_mass_flux
  []
  [wall_concentration_RHS]
    type = ParsedODEKernel
    expression = 'wall_concentration - ${wall_concentration_value}'
    variable = wall_concentration
  []
[]

[Postprocessors]
  [dummyPP]
    type = ConstantPostprocessor
    # Consumes the shared base.i values that the equilibrium flux law does not use
    value = '${fparse ${wall_sievert_solubility} + 0 * ${wall_henry_solubility}}'
  []
  [analytical_steady_state_concentration]
    # The penalty velocity drives the fluid concentration to the equilibrium value
    type = ParsedPostprocessor
    expression = '${fluid_solubility} * ${equilibrium_pressure_ratio}'
    execute_on = 'TIMESTEP_END'
  []
  [relative_error]
    type = ParsedPostprocessor
    expression = 'abs((analytical_steady_state_concentration - concentration_PP)/analytical_steady_state_concentration)'
    pp_names = 'analytical_steady_state_concentration concentration_PP'
    execute_on = 'TIMESTEP_END'
  []
  [one_percent_flag]
    type = ParsedPostprocessor
    expression = 'relative_error < 0.01'
    pp_names = 'relative_error'
    execute_on = 'TIMESTEP_END'
  []
[]
