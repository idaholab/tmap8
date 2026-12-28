# This test verifies the inverted formulation of InterfaceSorption (use_inverted_sorption = true)
# for a Sieverts' law (n = 1/2) interface between a solid and a liquid when the concentration of
# the dissolved species in the liquid is very small.
#
# A solid (0 < x < 0.01 m) is in contact with a liquid (0.01 m < x < 0.1 m). The liquid is a source of
# molecular species Q2, which is absorbed in the solid as atoms Q. The solid is a strong sink
# (large solubility), so the concentration of Q2 at the interface is orders of magnitude below 1.
# With the default formulation, the square root of the interface concentration in the liquid
# makes the interface condition flat (because of the small floor applied to concentrations) when
# the concentration is negative or tiny, and singular otherwise. The solve then takes
# vanishing time steps (it nearly stalls) once the liquid concentration at the interface becomes positive.
# This case is based on a discussion forum report (UKAEA, solid-liquid interface).
#
# Two checks are reported at the end of the simulation:
# - mass_balance_ratio: the atoms inventory over the atoms injected by the liquid source (= 1)
# - sorption_ratio: the interface concentration in the solid over the value from Sieverts' law
#   evaluated with the interface concentration in the liquid (= 1)
#
# Units: SI (m, s, K, mol, Pa), handled with the MOOSE ${units} system. Concentrations are in
# mol/m^3.

temperature = '${units 773 K}'
solubility = '${units 10 mol/m^3/Pa^(1/2)}' # mol(Q) m^-3 Pa^-0.5
n_sorption = 0.5
source = '${units 1e-11 mol/m^3/s}' # mol(Q2) m^-3 s^-1 in the liquid
solid_length = '${units 0.01 m}'
liquid_length = '${units 0.09 m}'
domain_length = '${units ${fparse solid_length + liquid_length} m}'
liquid_refined_length = '${units 0.01 m}' # liquid region next to the interface, with a refined mesh
diffusivity_solid = '${units 1e-10 m^2/s}'
diffusivity_liquid = '${units 1e-9 m^2/s}'
R = '${units 8.31446261815324 J/mol/K}' # based on number used in include/utils/PhysicalConstants.h

[Mesh]
  # The mesh is refined toward the interface, where the concentration gradients are the largest
  [solid_mesh]
    type = GeneratedMeshGenerator
    dim = 1
    nx = 50
    xmin = 0
    xmax = ${solid_length}
    bias_x = 0.8
  []
  [liquid_mesh_1]
    type = GeneratedMeshGenerator
    dim = 1
    nx = 50
    xmin = ${solid_length}
    xmax = ${fparse solid_length + liquid_refined_length}
    bias_x = 1.25
  []
  [liquid_mesh_2]
    type = GeneratedMeshGenerator
    dim = 1
    nx = 20
    xmin = ${fparse solid_length + liquid_refined_length}
    xmax = ${domain_length}
  []
  [stitched]
    type = StitchMeshGenerator
    inputs = 'solid_mesh liquid_mesh_1 liquid_mesh_2'
    stitch_boundaries_pairs = 'right left; right left'
    prevent_boundary_ids_overlap = false
  []
  [solid_block]
    type = SubdomainBoundingBoxGenerator
    input = stitched
    bottom_left = '0 0 0'
    top_right = '${solid_length} 1 1'
    block_id = 1
    block_name = solid
  []
  [liquid_block]
    type = SubdomainBoundingBoxGenerator
    input = solid_block
    bottom_left = '${solid_length} 0 0'
    top_right = '${domain_length} 1 1'
    block_id = 2
    block_name = liquid
  []
  [interface]
    type = SideSetsBetweenSubdomainsGenerator
    input = liquid_block
    new_boundary = solid_liquid_interface
    primary_block = solid
    paired_block = liquid
  []
[]

[Variables]
  [C_Qsol] # atomic concentration in the solid
    block = solid
    initial_condition = 0
  []
  [C_Q2liq] # molecular concentration in the liquid
    block = liquid
    initial_condition = 0
  []
[]

[AuxVariables]
  [temperature]
    initial_condition = ${temperature}
  []
[]

[Kernels]
  [C_Qsol_dt]
    type = ADTimeDerivative
    variable = C_Qsol
    block = solid
  []
  [C_Qsol_diffusion]
    type = ADMatDiffusion
    variable = C_Qsol
    block = solid
    diffusivity = diffusivity
  []
  [C_Q2liq_dt]
    type = ADTimeDerivative
    variable = C_Q2liq
    block = liquid
  []
  [C_Q2liq_diffusion]
    type = ADMatDiffusion
    variable = C_Q2liq
    block = liquid
    diffusivity = diffusivity
  []
  [C_Q2liq_source]
    type = ADBodyForce
    variable = C_Q2liq
    block = liquid
    value = ${source}
  []
[]

[InterfaceKernels]
  [solid_liquid_InterfaceSorption]
    type = ADInterfaceSorption
    variable = C_Qsol
    neighbor_var = C_Q2liq
    boundary = solid_liquid_interface
    K0 = ${solubility}
    Ea = 0
    n_sorption = ${n_sorption}
    temperature = temperature
    diffusivity = diffusivity
    use_flux_penalty = true
    flux_penalty = 1
    sorption_penalty = 1
    use_inverted_sorption = true
  []
[]

[Materials]
  [solid_diffusivity]
    type = ADConstantMaterial
    block = solid
    property_name = diffusivity
    value = ${diffusivity_solid}
  []
  [liquid_diffusivity]
    type = ADConstantMaterial
    block = liquid
    property_name = diffusivity
    value = ${diffusivity_liquid}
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
  solve_type = NEWTON
  petsc_options_iname = '-pc_type -pc_factor_mat_solver_package'
  petsc_options_value = 'lu superlu_dist'
  nl_abs_tol = 1e-12
  nl_rel_tol = 1e-8
  automatic_scaling = true
  compute_scaling_once = false
  line_search = none
  end_time = 3000 # s, the default formulation struggles from about 1200 s
  dtmax = 100
  [TimeStepper]
    type = IterationAdaptiveDT
    dt = 1
    optimal_iterations = 10
    iteration_window = 3
    linear_iteration_ratio = 10
    growth_factor = 1.25
    cutback_factor = 0.8
  []
[]

[Postprocessors]
  [inventory_solid]
    type = ElementIntegralVariablePostprocessor
    variable = C_Qsol
    block = solid
    execute_on = 'INITIAL TIMESTEP_END'
    outputs = none
  []
  [inventory_liquid]
    type = ElementIntegralVariablePostprocessor
    variable = C_Q2liq
    block = liquid
    execute_on = 'INITIAL TIMESTEP_END'
    outputs = none
  []
  [C_solid_interface]
    type = NodalExtremeValue
    variable = C_Qsol
    boundary = solid_liquid_interface
    value_type = max
    execute_on = 'INITIAL TIMESTEP_END'
    outputs = none
  []
  [C_liquid_interface]
    type = NodalExtremeValue
    variable = C_Q2liq
    boundary = solid_liquid_interface
    value_type = max
    execute_on = 'INITIAL TIMESTEP_END'
    outputs = none
  []
  [mass_balance_ratio]
    type = ParsedPostprocessor
    pp_names = 'inventory_solid inventory_liquid'
    expression = '(inventory_solid + 2 * inventory_liquid) / (2 * ${source} * ${liquid_length} * t)'
    use_t = true
    execute_on = FINAL
  []
  [sorption_ratio]
    type = ParsedPostprocessor
    pp_names = 'C_solid_interface C_liquid_interface'
    expression = 'C_solid_interface / (${solubility} * sqrt(${R} * ${temperature} * C_liquid_interface))'
    execute_on = FINAL
  []
[]

[Outputs]
  file_base = interface_sorption_solid_liquid_out
  [csv]
    type = CSV
    execute_on = FINAL
  []
[]
