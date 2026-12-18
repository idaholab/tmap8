# Test of the option `lump_coupled_time_derivative` of the SpeciesTrapping physics.
# The physics passes the option to the `lumping` parameter of the ScaledCoupledTimeDerivative kernels that couple the trapped species into the mobile species equation.
# The Diffusion physics adds the time derivative of the mobile species, and it cannot lump this term.
# For a fully lumped formulation, the test turns the transient term of the Diffusion physics off and adds a MassLumpedTimeDerivative kernel.
# The full Jacobian is needed, as the trapped species couples to the mobile species through nodal kernels.
# Parameters:
#   D        diffusivity (m^2/s)
#   alpha_t  trapping rate coefficient (1/s)
#   alpha_r  release rate coefficient (1/s)
#   flux     flux entering at the left boundary (m/s)
#   Ct0      fraction of the host sites that can trap (-)
D = '${units 1e-9 m^2/s}'
alpha_t = 1e5  # 1/s
alpha_r = 1  # 1/s
flux = '${units 7.89e-9 m/s}'
Ct0 = 1e-4
L = '${units 2e-3 m}'

[Mesh]
  [mesh]
    type = GeneratedMeshGenerator
    dim = 1
    xmax = ${L}
    nx = 40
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
