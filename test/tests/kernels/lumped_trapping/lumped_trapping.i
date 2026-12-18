# Test of the option `lumping` of the ScaledCoupledTimeDerivative kernel.
# The mobile species diffuses and is trapped by a trapped species, which is a nodal variable.
# A flux enters at the left boundary, and the right boundary is closed.
# By default, the mobile time derivative and the coupled time derivative of the trapped species use the consistent mass matrix.
# Lumping both terms (mass lumping) gives a mass matrix that is diagonal.
# Both mass matrices conserve the total inventory, as checked by the postprocessor `inventory_error`.
# The sharp front of this case gives a negative mobile concentration with the consistent mass matrix.
# The lumped mass matrix keeps the mobile concentration non-negative, as checked by the postprocessor `min_mobile`.
# Parameters:
#   D        diffusivity (m^2/s)
#   alpha_t  trapping rate coefficient (1/s)
#   alpha_r  release rate coefficient (1/s)
#   flux     flux entering at the left boundary (m/s)
#   Ct0      fraction of the host sites that can trap (-)
# The temperature is constant and both activation energies are 0, so exp(0) = 1.
D = '${units 1e-9 m^2/s}'
alpha_t = 1e5  # 1/s
alpha_r = 1  # 1/s
flux = '${units 7.89e-9 m/s}'
Ct0 = 1e-4
L = '${units 2e-3 m}'
nx = 40
dt = '${units 5e-2 s}'
end_time = '${units 1 s}'

[Mesh]
  [mesh]
    type = GeneratedMeshGenerator
    dim = 1
    xmax = ${L}
    nx = ${nx}
  []
[]

[Variables]
  [mobile]
    initial_condition = 0
  []
  [trapped]
    initial_condition = 0
  []
[]

[AuxVariables]
  [temperature]
    initial_condition = 1
  []
[]

[Kernels]
  [time]
    type = TimeDerivative
    variable = mobile
  []
  [diffusion]
    type = MatDiffusion
    variable = mobile
    diffusivity = ${D}
  []
  [coupled_time]
    type = ScaledCoupledTimeDerivative
    variable = mobile
    v = trapped
  []
[]

[NodalKernels]
  [time]
    type = TimeDerivativeNodalKernel
    variable = trapped
  []
  [trapping]
    type = TrappingNodalKernel
    variable = trapped
    temperature = temperature
    alpha_t = ${alpha_t}
    N = 1
    Ct0 = ${Ct0}
    trapping_energy = 0
    mobile_concentration = mobile
  []
  [release]
    type = ReleasingNodalKernel
    variable = trapped
    temperature = temperature
    alpha_r = ${alpha_r}
    detrapping_energy = 0
  []
[]

[BCs]
  [left_flux]
    type = NeumannBC
    variable = mobile
    boundary = left
    value = ${flux}
  []
[]

[Postprocessors]
  [mobile_inventory]
    type = ElementIntegralVariablePostprocessor
    variable = mobile
  []
  [trapped_inventory]
    type = ElementIntegralVariablePostprocessor
    variable = trapped
  []
  # Inventory entered through the left boundary minus the inventory in the domain.
  # It is zero when the discretization conserves the inventory.
  [inventory_error]
    type = ParsedPostprocessor
    pp_names = 'mobile_inventory trapped_inventory'
    expression = '${flux} * t - mobile_inventory - trapped_inventory'
    use_t = true
  []
  [min_mobile]
    type = NodalExtremeValue
    variable = mobile
    value_type = min
  []
  [max_mobile]
    type = NodalExtremeValue
    variable = mobile
  []
  [max_trapped]
    type = NodalExtremeValue
    variable = trapped
  []
[]

[Executioner]
  type = Transient
  scheme = implicit-euler
  solve_type = NEWTON
  petsc_options_iname = '-pc_type'
  petsc_options_value = 'lu'
  line_search = none
  dt = ${dt}
  end_time = ${end_time}
  nl_rel_tol = 1e-8
  nl_abs_tol = 1e-14
[]

[Outputs]
  csv = true
[]
