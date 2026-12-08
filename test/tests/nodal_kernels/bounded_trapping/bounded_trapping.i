# Test of the option `bounded` of the trapping nodal kernels.
# Unit system: normalized (see bounded_trapping_base.i for the parameters and the unit system).

!include bounded_trapping_base.i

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
