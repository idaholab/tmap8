# Shared base of the val-2l cases (deuterium thermal desorption from tungsten, Shimada et al. 2011):
# val-2l.i (single trap) and val-2l_multi_trap.i (Fit A extension with two traps).

[Mesh]
  [temp_mesh]
    type = CartesianMeshGenerator
    dim = 1
    dx = '${seg1}  ${seg2}  ${seg3}  ${seg4}  ${seg5}  ${seg6}'
    ix = '${fparse 10  * ${nx_scale}}
          ${fparse 3  * ${nx_scale}}
          ${fparse 2  * ${nx_scale}}
          ${fparse 5  * ${nx_scale}}
          ${fparse 5  * ${nx_scale}}
          ${fparse 10 * ${nx_scale}}'
  []
  [tungsten_disc]
    type = RenameBoundaryGenerator
    input = temp_mesh
    old_boundary = 'left right'
    new_boundary = 'upstream downstream'
  []
[]

[Variables]
  [mobile]
  []
[]

[Kernels]
  [mobile_time_derivative]
    type = MassLumpedTimeDerivative
    variable = mobile
  []
  [mobile_diffusion]
    type = ADMatDiffusion
    variable = mobile
    diffusivity = diffusivity_mat
  []
[]

[AuxVariables]
  [temperature]
  []
[]

[AuxKernels]
  [temperature_aux]
    type = FunctionAux
    variable = temperature
    function = temperature_function
    execute_on = 'INITIAL LINEAR TIMESTEP_END'
  []
[]

[BCs]
  active = 'left right'
  [left]
    type = ADDirichletBC
    boundary = upstream
    value = 0
    variable = mobile
  []
  [right]
    type = ADDirichletBC
    boundary = downstream
    value = 0
    variable = mobile
  []
  [left_recombination_flux]
    type = ADMatNeumannBC
    variable = mobile
    boundary = upstream
    value = 1
    boundary_material = flux_recombination_surface
  []
  [right_recombination_flux]
    type = ADMatNeumannBC
    variable = mobile
    boundary = downstream
    value = 1
    boundary_material = flux_recombination_surface
  []
[]

[Materials]
  [diffusivity_mat]
    type = ADDerivativeParsedMaterial
    property_name = 'diffusivity_mat'
    functor_names = 'temperature_function'
    functor_symbols = 'temperature'
    expression = '${diffusivity_preexponential_factor} * exp(- ${diffusivity_activation_energy} / ${kb_eV} / temperature)'
  []
  [recombination_rate_surface]
    type = ADDerivativeParsedMaterial
    property_name = 'Kr'
    functor_names = 'temperature_function'
    functor_symbols = 'temperature'
    expression = '${recombination_preexponential_factor} * exp(- ${recombination_energy} / ${kb_eV} / temperature)'
  []
  [flux_recombination_surface]
    type = ADDerivativeParsedMaterial
    coupled_variables = 'mobile'
    property_name = 'flux_recombination_surface'
    material_property_names = 'Kr'
    expression = '- 2 * Kr * mobile ^ 2'
  []
[]

[Functions]
  [temperature_function]
    type = PiecewiseLinear
    # Idealized ramp from TMAP7 code
    x = '0 5400 7200'
    y = '293 1173 1173'
  []
[]

[Postprocessors]
  [dt]
    type = TimestepSize
    execute_on = 'TIMESTEP_END'
  []
  [flux_threshold]
    type = ConstantPostprocessor
    value = ${flux_threshold}
    execute_on = 'initial'
    outputs = csv
  []
  [trap_depth]
    type = ConstantPostprocessor
    value = ${trap_depth}
    execute_on = 'initial'
    outputs = csv
  []
  [temperature]
    type = FunctionValuePostprocessor
    function = temperature_function
    outputs = csv
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [diffusivity_pp]
    type = ADElementAverageMaterialProperty
    mat_prop = diffusivity_mat
    outputs = csv
  []
  [total_mobile_retention]
    type = ElementIntegralVariablePostprocessor
    variable = mobile
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [upstream_flux]
    type = ADSideDiffusiveFluxIntegral
    boundary = 'upstream'
    variable = mobile
    diffusivity = diffusivity_mat
    execute_on = 'TIMESTEP_END'
  []
  [downstream_flux]
    type = ADSideDiffusiveFluxIntegral
    boundary = 'downstream'
    variable = mobile
    diffusivity = diffusivity_mat
    execute_on = 'TIMESTEP_END'
  []
  [deuterium_release_flux_total]
    type = SumPostprocessor
    values = 'upstream_flux downstream_flux'
    execute_on = 'TIMESTEP_END'
    outputs = csv
  []
  [dt_limit]
    type = ParsedPostprocessor
    expression = 'min(if(t < 350, dt_fine_temp, dt_max), if(abs(flux) > flux_threshold, dt_fine_spectra, dt_max))'
    pp_names = 'deuterium_release_flux_total'
    pp_symbols = 'flux'
    constant_names = 'dt_max dt_fine_temp dt_fine_spectra flux_threshold'
    constant_expressions = '${dt_max} ${dt_fine_temp} ${dt_fine_spectra} ${flux_threshold}'
    use_t = true
    execute_on = 'TIMESTEP_END'
    outputs = csv
  []
  [deuterium_released_physical]
    type = TimeIntegratedPostprocessor
    value = deuterium_release_flux_total
    time_integration_scheme = TRAPEZOIDAL-RULE
    execute_on = 'TIMESTEP_END'
    outputs = csv
  []
  [deuterium_mass_conservation_residual]
    type = SumPostprocessor
    values = 'deuterium_inventory_change deuterium_released_physical'
    execute_on = 'TIMESTEP_END'
    outputs = csv
  []
[]

[VectorPostprocessors]
  [mobile_profile]
    type = NodalValueSampler
    variable = mobile
    sort_by = x
    execute_on = 'INITIAL TIMESTEP_END'
    outputs = profile_csv
  []
[]

[Preconditioning]
  [SMP]
    type = SMP
    full = true
  []
[]

[Executioner]
  type = Transient
  scheme = bdf2
  solve_type = NEWTON
  line_search = 'none'
  nl_abs_tol = 1e-12
  nl_rel_tol = 1e-5
  petsc_options_iname = '-pc_type'
  petsc_options_value = 'lu'
  end_time = ${simulation_time}
  automatic_scaling = true
  compute_scaling_once = 'false'
  dtmin = ${dt_min}
  dtmax = ${dt_max}
  [TimeStepper]
    type = IterationAdaptiveDT
    dt = ${dt_max}
    growth_factor = 1.1
    cutback_factor_at_failure = 0.5
    timestep_limiting_postprocessor = dt_limit
    reject_large_step = true
    reject_large_step_threshold = 0.9
  []
[]
