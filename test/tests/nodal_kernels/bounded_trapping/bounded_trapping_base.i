# Common input of the tests of the option `bounded` of the trapping nodal kernels.
# This file is included by bounded_trapping.i and bounded_trapping_dimensionless.i.
# It does not define the [NodalKernels] block, which is specific to each kernel.
# Unit system: normalized.
#   - concentrations are atom fractions (N = 1)
#   - length in m
#   - time in s
# Parameters:
#   D        diffusivity (m^2/s)
#   alpha_t  trapping rate coefficient (1/s)
#   alpha_r  release rate coefficient (1/s)
#   flux     flux entering at the left boundary (atom fraction * m/s, written in m/s)
#   Ct0      fraction of the host sites that can trap (-)
# The temperature is constant and both activation energies are 0, so exp(0) = 1.
# The default parameters give a large trapping rate and a large time step.
# With these parameters, the implicit trapping equation has a second solution that is not
# physical (negative trapped concentration and trapped concentration above capacity).
D = '${units 1e-9 m^2/s}'
alpha_t = 1e9  # 1/s
alpha_r = 1e-2  # 1/s
flux = '${units 7.89e-9 m/s}'
Ct0 = 1e-4
L = '${units 2e-3 m}'
nx = 20
dt = '${units 1e-1 s}'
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

[BCs]
  [left_flux]
    type = NeumannBC
    variable = mobile
    boundary = left
    value = ${flux}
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
