# Single-trap model of deuterium thermal desorption from unirradiated tungsten (0 dpa, TMAP7 Fit A),
# benchmarked against Shimada et al. 2011. Shared physics is in val-2l_base.i.
# Units: length in mum, concentration in at/mum^3, time in s, temperature in K, energy in eV.

!include val-2l.params
!include val-2l_base.i

[Variables]
  [trapped_1]
  []
[]

[ICs]
  [trapped_ic]
    type = FunctionIC
    function = trapped_initial_condition
    variable = trapped_1
  []
[]

[Kernels]
  [coupled_time]
    type = ScaledCoupledTimeDerivative
    lumping = true
    variable = mobile
    v = trapped_1
    factor = ${trap_per_free}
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
[]

[Functions]
  [trapped_initial_condition]
    type = ParsedFunction
    expression = 'if(x < ${trap_depth}, ${trap_site_density} / ${trap_per_free}, 0.0)'
  []

  [trap_distribution_function]
    type = ParsedFunction
    expression = 'if(x < ${trap_depth}, ${trap_fraction}, 0.0)'
  []
[]

[Postprocessors]
  [trap_per_free]
    type = ConstantPostprocessor
    value = ${trap_per_free}
    execute_on = 'initial'
    outputs = csv
  []
  [total_trapped_retention]
    type = ElementIntegralVariablePostprocessor
    variable = trapped_1
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [total_deuterium_retention]
    type = ParsedPostprocessor
    expression = 'total_mobile_retention + total_trapped_retention * ${trap_per_free}'
    pp_names = 'total_mobile_retention total_trapped_retention'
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
[]

[Outputs]
  file_base = 'val-2l_out'
  csv = true
  perf_graph = true
  sync_times = '100 350' # Ensure simulation runs at start and end of temperature fluctuation period
  [profile_csv]
    type = CSV
    file_base = 'deuterium_mobile_concentration_profile/val-2l_out'
    execute_postprocessors_on = none
  []
  [trapped_profile_csv]
    type = CSV
    file_base = 'deuterium_trapped_concentration_profile/val-2l_out'
    execute_postprocessors_on = none
  []
[]
