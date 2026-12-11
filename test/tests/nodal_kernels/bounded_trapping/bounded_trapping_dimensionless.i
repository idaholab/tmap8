# Test of the option `bounded` of the dimensionless trapping nodal kernels.
# This is the same case as bounded_trapping.i, written with TrappingNodalKernelDimensionless.
# Unit system: normalized (see bounded_trapping_base.i for the parameters and the unit system).

# Dimensionless trapping rate: k_t_hat = alpha_t * C_m_ref * t_ref / N, with C_m_ref = 1, t_ref = 1 s and N = 1.
# The product alpha_t * t_ref is dimensionless.
# The trapped concentration is scaled with the trap concentration reference Ct_ref = Ct0.
Ct_ref = ${Ct0}
t_ref = 1  # s
kt_hat = ${fparse alpha_t * t_ref}

!include bounded_trapping_base.i

[Kernels]
  [coupled_time]
    factor = ${Ct_ref}
  []
[]

[NodalKernels]
  [time]
    type = TimeDerivativeNodalKernel
    variable = trapped
  []
  [trapping]
    type = TrappingNodalKernelDimensionless
    variable = trapped
    temperature = temperature
    dimensionless_trapping_rate_coefficient = ${kt_hat}
    trap_concentration_reference = ${Ct_ref}
    N = 1
    Ct0 = ${Ct0}
    trapping_energy = 0
    mobile_concentration = mobile
  []
  [release]
    type = ReleasingNodalKernelDimensionless
    variable = trapped
    temperature = temperature
    dimensionless_release_rate_coefficient = ${fparse alpha_r * t_ref}
    detrapping_energy = 0
  []
[]
