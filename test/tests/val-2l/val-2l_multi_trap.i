# Fit A extension (multi-trap variant) of val-2l: deuterium thermal desorption from tungsten with the
# trap types of the TMAP7 Fit A input file (Shimada et al. 2011). Trap 1 (1.35 eV) starts filled; trap 2
# (1.07 eV) starts empty. Shared physics is in val-2l_base.i.
# Units: length in mum, concentration in at/mum^3, time in s, temperature in K, energy in eV.

!include val-2l_multi_trap.params
!include val-2l_base.i

[Variables]
  [trapped_1]
  []
  [trapped_2]
  []
[]

[ICs]
  # Only trap 1 is initially filled
  [trapped_ic]
    type = FunctionIC
    function = trapped_initial_condition
    variable = trapped_1
  []
[]

[Kernels]
  [coupled_time_1]
    type = ScaledCoupledTimeDerivative
    lumping = true
    variable = mobile
    v = trapped_1
    factor = ${trap_per_free}
  []
  [coupled_time_2]
    type = ScaledCoupledTimeDerivative
    lumping = true
    variable = mobile
    v = trapped_2
    factor = ${trap_per_free_2}
  []
[]

[NodalKernels]
  [time_1]
    type = TimeDerivativeNodalKernel
    variable = trapped_1
  []
  [trapping_1]
    type = TrappingNodalKernel
    variable = trapped_1
    mobile_concentration = mobile
    alpha_t = '${alpha_t_0}'
    trapping_energy = '${trapping_energy}'
    N = '${tungsten_density}'
    Ct0 = 'trap_distribution_function'
    temperature = 'temperature'
    trap_per_free = ${trap_per_free}
  []
  [releasing_1]
    type = ReleasingNodalKernel
    variable = trapped_1
    alpha_r = '${alpha_r_0}'
    detrapping_energy = '${detrapping_energy}'
    temperature = 'temperature'
  []

  [time_2]
    type = TimeDerivativeNodalKernel
    variable = trapped_2
  []
  [trapping_2]
    type = TrappingNodalKernel
    variable = trapped_2
    mobile_concentration = mobile
    alpha_t = '${alpha_t_2}'
    trapping_energy = '${trapping_energy_2}'
    N = '${tungsten_density}'
    Ct0 = 'trap_distribution_function_2'
    temperature = 'temperature'
    trap_per_free = ${trap_per_free_2}
  []
  [releasing_2]
    type = ReleasingNodalKernel
    variable = trapped_2
    alpha_r = '${alpha_r_2}'
    detrapping_energy = '${detrapping_energy_2}'
    temperature = 'temperature'
  []
[]

[Functions]
  [trapped_initial_condition]
    type = ParsedFunction
    expression = 'if(x < ${trap_depth}, ${trap_site_density} / ${trap_per_free}, 0.0)'
  []

  # Trap fraction of each trap type (TMAP7 'tconc'): 4 at.% (trap 1) and 8 at.% (trap 2) to 0.7 mum, 1e-5 beyond
  [trap_distribution_function]
    type = ParsedFunction
    expression = 'if(x < ${trap_depth}, ${trap_fraction}, ${trap_fraction_background})'
  []
  [trap_distribution_function_2]
    type = ParsedFunction
    expression = 'if(x < ${trap_depth_2}, ${trap_fraction_2}, ${trap_fraction_background})'
  []
[]

[Postprocessors]
  [trap_per_free]
    type = ConstantPostprocessor
    value = ${trap_per_free}
    execute_on = 'initial'
    outputs = csv
  []

  [trap_per_free_2]
    type = ConstantPostprocessor
    value = ${trap_per_free_2}
    execute_on = 'initial'
    outputs = csv
  []

  [total_trapped_retention]
    type = ElementIntegralVariablePostprocessor
    variable = trapped_1
    execute_on = 'INITIAL TIMESTEP_END'
  []

  [total_trapped_retention_2]
    type = ElementIntegralVariablePostprocessor
    variable = trapped_2
    execute_on = 'INITIAL TIMESTEP_END'
  []

  [total_deuterium_retention]
    type = ParsedPostprocessor
    expression = 'total_mobile_retention + total_trapped_retention * ${trap_per_free} + total_trapped_retention_2 * ${trap_per_free_2}'
    pp_names = 'total_mobile_retention total_trapped_retention total_trapped_retention_2'
    execute_on = 'INITIAL TIMESTEP_END'
    outputs = csv
  []

  [deuterium_inventory_change]
    type = ChangeOverTimePostprocessor
    postprocessor = total_deuterium_retention
    change_with_respect_to_initial = true
    execute_on = 'INITIAL TIMESTEP_END'
    outputs = none
  []
[]

[VectorPostprocessors]
  [trapped_1_profile]
    type = NodalValueSampler
    variable = trapped_1
    sort_by = x
    execute_on = 'INITIAL TIMESTEP_END'
    outputs = trapped_profile_csv
  []
  [trapped_2_profile]
    type = NodalValueSampler
    variable = trapped_2
    sort_by = x
    execute_on = 'INITIAL TIMESTEP_END'
    outputs = trapped_profile_csv
  []
[]

[Outputs]
  file_base = 'val-2l_multi_trap_out'
  csv = true
  perf_graph = true
  sync_times = '100 350' # Ensure simulation runs at start and end of temperature fluctuation period
  [profile_csv]
    type = CSV
    file_base = 'deuterium_mobile_concentration_profile/val-2l_multi_trap_out'
    execute_postprocessors_on = none
  []
  [trapped_profile_csv]
    type = CSV
    file_base = 'deuterium_trapped_concentration_profile/val-2l_multi_trap_out'
    execute_postprocessors_on = none
  []
[]

[Executioner]
  nl_max_its = 100
[]
