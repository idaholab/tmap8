# Test of the option `bounded` of the SpeciesTrapping physics.
# This is the case of test/tests/nodal_kernels/bounded_trapping/bounded_trapping.i, written with physics syntax.
# The default parameters give a large trapping rate and a large flux: without the bounds, the trapped
# concentration is not physical.
# The full Jacobian is needed, as the trapped species couples to the mobile species through nodal kernels.
# Without it, the linear solve breaks down and MOOSE cuts the time step, so the results depend on the platform.
# Unit system: normalized.
#   - concentrations are atom fractions (N = 1)
#   - length in m
#   - time in s
D = '${units 1e-9 m^2/s}'
alpha_t = 1e9  # 1/s
alpha_r = 1e-2  # 1/s
flux = '${units 7.89e-8 m/s}'
Ct0 = 1e-4
L = '${units 2e-3 m}'

[Mesh]
  [mesh]
    type = GeneratedMeshGenerator
    dim = 1
    xmax = ${L}
    nx = 10
  []
[]

[AuxVariables]
  [temperature]
    initial_condition = 1
  []
[]

[Functions]
  [flux_function]
    type = ConstantFunction
    value = ${flux}
  []
[]

[Physics]
  [Diffusion]
    [mobile_diffusion]
      variable_name = 'mobile'
      diffusivity_matprop = diffusivity
      initial_condition = 0
      # The default preconditioning of the physics has no full Jacobian, so it misses the coupling with the trapped species
      preconditioning = 'defer'
      neumann_boundaries = 'left'
      boundary_fluxes = 'flux_function'
    []
  []
  [SpeciesTrapping]
    [trapped_species]
      species = 'trapped'
      mobile = 'mobile'
      species_initial_concentrations = 0
      separate_variables_per_component = false
      temperature = temperature
      alpha_t = ${alpha_t}
      N = 1
      Ct0 = ${Ct0}
      trap_per_free = 1
      trapping_energy = 0
      alpha_r = ${alpha_r}
      detrapping_energy = 0
    []
  []
[]

[Materials]
  [diffusivity]
    type = ADGenericConstantMaterial
    prop_names = 'diffusivity'
    prop_values = '${D}'
  []
[]

[Postprocessors]
  [min_mobile]
    type = NodalExtremeValue
    variable = mobile
    value_type = min
  []
  [max_mobile]
    type = NodalExtremeValue
    variable = mobile
  []
  [min_trapped]
    type = NodalExtremeValue
    variable = trapped
    value_type = min
  []
  [max_trapped]
    type = NodalExtremeValue
    variable = trapped
  []
[]

[Preconditioning]
  [smp]
    type = SMP
    full = true
  []
[]

[Executioner]
  type = Transient
  scheme = implicit-euler
  solve_type = NEWTON
  petsc_options_iname = '-pc_type'
  petsc_options_value = 'lu'
  line_search = none
  dt = ${units 5e-2 s}
  end_time = ${units 1 s}
  nl_rel_tol = 1e-8
  nl_abs_tol = 1e-14
[]

[Outputs]
  csv = true
[]
