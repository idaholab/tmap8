# Units: arbitrary (the kernel is unit-agnostic).
# Without the 'vs' parameter, ADMatReactionFlexible adds only coeff * K to the right-hand side.
# It does not multiply by the kernel variable.
# With coeff = 2 and K = 3, dc/dt = 6 for any c, so c(t) = c(0) + 6 t, which is 7 at t = 1.
[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 2
[]

[Variables]
  [c]
    initial_condition = 1
  []
[]

[Kernels]
  [time_derivative]
    type = ADTimeDerivative
    variable = c
  []
  [reaction_no_vs]
    type = ADMatReactionFlexible
    variable = c
    coeff = 2
    reaction_rate_name = K
  []
[]

[Materials]
  [K]
    type = ADGenericConstantMaterial
    prop_names = 'K'
    prop_values = '3'
  []
[]

[Postprocessors]
  [c_average]
    type = ElementAverageValue
    variable = c
    execute_on = 'initial timestep_end'
  []
[]

[Executioner]
  type = Transient
  solve_type = NEWTON
  petsc_options_iname = '-pc_type'
  petsc_options_value = 'lu'
  nl_rel_tol = 1e-12
  nl_abs_tol = 1e-12
  dt = 0.25
  end_time = 1
[]

[Outputs]
  csv = true
[]
