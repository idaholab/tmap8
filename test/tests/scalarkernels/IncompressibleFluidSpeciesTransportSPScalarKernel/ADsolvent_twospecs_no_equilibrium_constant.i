# Error test: heteronuclear Sievert flux law without the equilibrium constant. Not meant to run to completion.
# Test solvent type fluid (water, salt, etc), with heteronuclear primary species

!include base.i

equilibrium_constant = 0.5

[FunctorMaterials]
  [wall_mass_flux]
    type = ADSpeciesWallMassFluxFunctorMaterial
    flux_law = sievert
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
    wall_dissociated_atoms = 'wall_concentration1 wall_concentration2'
    species_diffusivity = ${diffusivity}
    wall_solubility = '${fparse ${wall_sievert_solubility}} ${wall_sievert_solubility}'
    is_homonuclear = false
  []
[]

[Variables]
  [wall_concentration1]
    family = SCALAR
    initial_condition = '${fparse ${concentration_outlet}}'
  []
  [wall_concentration2]
    family = SCALAR
    initial_condition = '${fparse ${concentration_outlet}}'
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
  [wall_concentration1_RHS]
    type = ParsedODEKernel
    expression = 'wall_concentration1 - ${concentration_outlet}'
    variable = wall_concentration1
  []
  [wall_concentration2_RHS]
    type = ParsedODEKernel
    expression = 'wall_concentration2 - ${concentration_outlet}'
    variable = wall_concentration2
  []
[]

[Postprocessors]
  [dummyPP]
    type = ConstantPostprocessor
    # Consumes the shared base.i values that this heteronuclear Sievert case does not use
    value = '${fparse ${wall_henry_solubility} + 0 * ${fluid_solubility}}'
  []
  [concentration_flux]
    type = ParsedPostprocessor
    expression = 'mass_transfer_coefficient / 1.380649E-23 / 6.022E+23 / bulk_temperature_PP * ((${concentration_outlet})^2 / (${wall_sievert_solubility})^2 * sqrt(${equilibrium_constant}) - concentration_PP)'
    pp_names = 'mass_transfer_coefficient concentration_PP bulk_temperature_PP'
    execute_on = 'TIMESTEP_END'
  []
  [analytical_steady_state_concentration]
    type = ParsedPostprocessor
    expression = '-(log(2)/${primary_half_life} + abs(mass_flow_rate_PP)/${pipe_length}/${pipe_area}/density_PP)^(-1)
                  *((1/${pipe_length}/${pipe_area}/density_PP)*(mass_flow_rate_PP/2*(1-abs(mass_flow_rate_PP)/mass_flow_rate_PP)*${concentration_outlet}
                  -mass_flow_rate_PP/2*(1+abs(mass_flow_rate_PP)/mass_flow_rate_PP)*${concentration_inlet}) - ${precursor_concentration_inlet}*log(2)/${precursor_half_life}
                  - concentration_flux*2*3.14159*${pipe_radius}/${pipe_area})'
    pp_names = 'concentration_flux mass_flow_rate_PP density_PP'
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
