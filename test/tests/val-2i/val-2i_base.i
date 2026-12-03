# Base input file for validation case val-2i, holding the full model: mesh, variables,
# kernels, materials, functions, postprocessors and executioner, but no time stepper.
# It is included by val-2i.i and val-2i_light.i, which each add their own [TimeStepper].

# Validation Problem #2i
# "Deuterium retention in neutron-irradiated single-crystal tungsten" based on
# Shimada, M., Oya, Y., Wampler, W. R., Yamauchi, Y., Taylor, C. N., Garrison, L. M.,
# Buchenauer, D. A., & Hatano, Y. (2018). Deuterium retention in neutron-irradiated
# single-crystal tungsten. Fusion Engineering and Design, 136(B), 1161.
# DOI: 10.1016/j.fusengdes.2018.04.094

# General parameters
kB = '${units 1.380649e-23 J/K}' # Boltzmann constant (from PhysicalConstants.h - https://physics.nist.gov/cgi-bin/cuu/Value?r)

# Model parameters
TPE_hold_time = '${units 7200 s}'
TDS_initial_time = '${units 12000 s}'
simulation_time = '${units 19190 s}'
step_interval_max = 15 # (-)
step_interval_min = 6 # (-)
bound_value_min = 0

# Implantation parameters
flux_high = '${units 7.1e21 at/m^2/s -> at/mum^2/s}'
flux_low = '${units 0      at/mum^2/s}'
reflection_coefficient = 0.90 # (-)
transmission_coefficient = '${fparse 1 - ${reflection_coefficient}}' # (-)
initial_concentration = '${units 0.0 at/m^3 -> at/mum^3}'
width_source = '${units 1.79e-9 m -> mum}'
depth_source = '${units 2.64e-9 m -> mum}'

# Diffusion parameters
diffusivity_coefficient = '${fparse ${units 4.1e-7 m^2/s -> mum^2/s} / sqrt(2)}'
E_a = '${units 0.39 eV -> J}'

# Traps parameters
N = '${units 6.323e28 at/m^3 -> at/mum^3}'
trapping_energy = '${fparse ${units 0.39 eV -> J} / ${kB}}'
binding_energy = '${fparse ${units 1.41 eV -> J} / ${kB}}'
detrapping_energy = '${fparse ${trapping_energy} + ${binding_energy}}' # (K)
W_lattice_constant = '${units 3.16e-10 m -> mum}'
trapping_site_fraction = 0.002 # (-)
# Second trapping site, as used in the original TMAP4 model (CRPME004.inp). Its detrapping
# energy is specified directly (1.40 eV), rather than as a binding energy, to match TMAP4.
detrapping_energy_2 = '${fparse ${units 1.40 eV -> J} / ${kB}}' # (K)
trapping_site_fraction_2 = 1.0e-6 # (-)
trapping_rate_prefactor = '${fparse ${diffusivity_coefficient} / ${W_lattice_constant}^2}' # (1/s)
release_rate_prefactor = '${units 1e13 1/s}'
trap_per_free = 1e6 # (-)

# Thermal parameters
temperature_exposure = '${units 673 K}'
time_constant = '${units 1200 s}'
temperature_TDS = '${units 1173 K}'
temperature_rate = '${fparse ${units 10 K} / ${units 60 s}}'
temperature_ambient = '${units 293 K}'

[Mesh]
  [cmg]
    nx_scale = 2
    type = CartesianMeshGenerator
    dim = 1
    dx = '${fparse 15 * ${units 1.79e-9 m -> mum}}
          ${units 1e-9 m -> mum} ${units 1e-8 m -> mum} ${units 1e-7 m -> mum} ${units 1e-6 m -> mum} ${units 3.8711e-6 m -> mum} ${units 5e-6 m -> mum} ${fparse 9 * ${units 1e-5 m -> mum}} ${fparse 4 * ${units 1e-4 m -> mum}}'
    ix = '${fparse 10 * ${nx_scale}}
          ${fparse 1 * ${nx_scale}}    ${fparse 1 * ${nx_scale}}   ${fparse 1 * ${nx_scale}} ${fparse 1 * ${nx_scale}} ${fparse 1 * ${nx_scale}} ${fparse 50 * ${nx_scale}}   ${fparse 50 * ${nx_scale}} ${fparse 50 * ${nx_scale}}'
    subdomain_id = '0 0 0 0 0 0 0 0 0'
  []
[]

[Problem]
  type = ReferenceResidualProblem
  extra_tag_vectors = 'ref'
  reference_vector = 'ref'
[]

[Bounds]
  [concentration_lower_bound]
    type = ConstantBounds
    variable = bounds_dummy
    bounded_variable = mobile
    bound_type = lower
    bound_value = ${bound_value_min}
  []
  [trapped_lower_bound]
    type = ConstantBounds
    variable = bounds_dummy
    bounded_variable = trapped
    bound_type = lower
    bound_value = ${bound_value_min}
  []
  [trapped_2_lower_bound]
    type = ConstantBounds
    variable = bounds_dummy
    bounded_variable = trapped_2
    bound_type = lower
    bound_value = ${bound_value_min}
  []
[]

[Variables]
  [mobile]
    order = FIRST
    family = LAGRANGE
    initial_condition = ${initial_concentration}
  []
  [trapped]
    order = FIRST
    family = LAGRANGE
  []
  [trapped_2]
    order = FIRST
    family = LAGRANGE
  []
[]

[AuxVariables]
  [temperature]
    initial_condition = ${temperature_exposure}
  []
  [source]
  []
  [bounds_dummy]
    order = FIRST
    family = LAGRANGE
  []
[]

[AuxKernels]
  [temperature_aux]
    type = FunctionAux
    variable = temperature
    function = temperature_function
    execute_on = 'initial timestep_end linear'
  []
  [source_aux]
    type = FunctionAux
    variable = source
    function = concentration_source_normal_function
    execute_on = 'initial timestep_end linear'
  []
[]

[Kernels]
  [time_diffusion_implantation]
    type = ADTimeDerivative
    variable = mobile
    extra_vector_tags = ref
  []
  [diffusion_implantation]
    type = ADMatDiffusion
    variable = mobile
    diffusivity = diffusivity
    extra_vector_tags = ref
  []
  [source]
    type = ADBodyForce
    variable = mobile
    function = concentration_source_normal_function
  []

  # Trapping kernels
  [coupled_time_trap]
    type = ADCoefCoupledTimeDerivative
    variable = mobile
    v = trapped
    coef = ${trap_per_free}
    extra_vector_tags = ref
  []
  [coupled_time_trap_2]
    type = ADCoefCoupledTimeDerivative
    variable = mobile
    v = trapped_2
    coef = ${trap_per_free}
    extra_vector_tags = ref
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
    mobile_concentration = mobile
    alpha_t = '${trapping_rate_prefactor}'
    trapping_energy = '${trapping_energy}'
    N = '${N}'
    Ct0 = '${trapping_site_fraction}'
    temperature = 'temperature'
    trap_per_free = ${trap_per_free}
    extra_vector_tags = ref
  []
  [release]
    type = ReleasingNodalKernel
    variable = trapped
    alpha_r = '${release_rate_prefactor}'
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
    alpha_t = '${trapping_rate_prefactor}'
    trapping_energy = '${trapping_energy}'
    N = '${N}'
    Ct0 = '${trapping_site_fraction_2}'
    temperature = 'temperature'
    trap_per_free = ${trap_per_free}
    extra_vector_tags = ref
  []
  [release_2]
    type = ReleasingNodalKernel
    variable = trapped_2
    alpha_r = '${release_rate_prefactor}'
    detrapping_energy = '${detrapping_energy_2}'
    temperature = 'temperature'
  []
[]

[BCs]
  [left]
    type = ADDirichletBC
    variable = mobile
    boundary = left
    value = 0
  []
  [right]
    type = ADDirichletBC
    variable = mobile
    boundary = right
    value = 0
  []
[]

[Materials]
  [diffusivity_tungsten]
    type = ADDerivativeParsedMaterial
    property_name = 'diffusivity'
    functor_names = 'temperature_function'
    functor_symbols = 'temperature_function'
    expression = '${diffusivity_coefficient} * exp(- ${E_a} / ${kB} / temperature_function)'
  []
  [converter_to_regular]
    type = MaterialADConverter
    ad_props_in = 'diffusivity'
    reg_props_out = 'diffusivity_nonAD'
    outputs = none
  []
[]

[Functions]
  [temperature_function]
    type = ParsedFunction
    # Temperature history has three phases (see val-2i.md):
    #   1. TPE plasma exposure hold at temperature_exposure, for t < TPE_hold_time.
    #   2. Newton's-law cool-down toward temperature_ambient with time constant
    #      time_constant, for TPE_hold_time < t < TDS_initial_time.
    #   3. TDS ramp, held once it reaches temperature_TDS, for t > TDS_initial_time.
    #      The rise is temperature_rate superimposed on the still-decaying cool-down, so
    #      the net rate is slightly below temperature_rate early in the ramp and
    #      approaches it as the cool-down term dies out.
    # The ramp is written as the cool-down curve plus the linear rise so that phases 2
    # and 3 join continuously (the cool-down has not fully decayed to temperature_ambient
    # by TDS_initial_time). The ramp-to-hold transition is imposed with min() rather than
    # a hard switch at a pre-computed ramp-end time, so that transition is continuous by
    # construction and independent of the time step: the furnace simply stops rising once
    # it reaches temperature_TDS, which happens at t ~ 17280 s.
    expression = 'if(t<${TPE_hold_time}, ${temperature_exposure},
                  if(t<${TDS_initial_time}, ${temperature_ambient} +
                       (${temperature_exposure} - ${temperature_ambient}) *
                       exp(-1.0 * (t - ${TPE_hold_time}) / ${time_constant}),
                  min(${temperature_rate} * (t - ${TDS_initial_time}) +
                       ${temperature_ambient} +
                       (${temperature_exposure} - ${temperature_ambient}) *
                       exp(-1.0 * (t - ${TPE_hold_time}) / ${time_constant}),
                      ${temperature_TDS})))'
  []

  [surface_flux_function]
    type = ParsedFunction
    expression = 'if(t<${TPE_hold_time}, ${flux_high}, ${flux_low})'
  []

  [source_distribution_function]
    type = ParsedFunction
    expression = '1 / ( ${width_source} * sqrt(2 * pi) ) * exp(-0.5 * ((x - ${depth_source}) / ${width_source} ) ^ 2)'
  []

  [concentration_source_normal_function]
    type = ParsedFunction
    symbol_names = 'source_distribution_function surface_flux_function transmission_coefficient'
    symbol_values = 'source_distribution_function surface_flux_function ${transmission_coefficient}'
    expression = 'source_distribution_function * surface_flux_function * transmission_coefficient'
  []

  [max_dt_size_function]
    type = ParsedFunction
    expression = 'if(t<${TDS_initial_time}, ${step_interval_max}, ${step_interval_min})'
  []
[]

[Postprocessors]
  [temperature] # (K)
    type = FunctionValuePostprocessor
    function = temperature_function
    execute_on = 'initial timestep_end'
  []
  [flux_surface_left] # (D / mum^2 / s)
    type = SideDiffusiveFluxIntegral
    variable = mobile
    diffusivity = 'diffusivity_nonAD'
    boundary = 'left'
    outputs = none
  []
  [scaled_flux_surface_left] # (D / m^2 / s)
    type = ScalePostprocessor
    scaling_factor = '${units 1 m^2 -> mum^2}'
    value = flux_surface_left
    execute_on = 'initial nonlinear linear timestep_end'
  []
  [flux_surface_right] # (D / mum^2 / s)
    type = SideDiffusiveFluxIntegral
    variable = mobile
    diffusivity = 'diffusivity_nonAD'
    boundary = 'right'
    outputs = none
  []
  [scaled_flux_surface_right] # (D / m^2 / s)
    type = ScalePostprocessor
    scaling_factor = '${units 1 m^2 -> mum^2}'
    value = flux_surface_right
    execute_on = 'initial nonlinear linear timestep_end'
    outputs = none
  []
  [max_time_step_size] # (s)
    type = FunctionValuePostprocessor
    function = max_dt_size_function
    execute_on = 'initial nonlinear linear timestep_end'
    outputs = none
  []
[]

[Preconditioning]
  [SMP]
    type = SMP
    full = true
  []
[]

[Executioner]
  type = Transient
  scheme = bdf2
  solve_type = NEWTON
  petsc_options_iname = '-pc_type -pc_factor_mat_solver_type -snes_type'
  petsc_options_value = 'lu mumps vinewtonrsls'

  end_time = ${simulation_time}
  line_search = 'l2'
  automatic_scaling = true
  nl_abs_tol = 1e-10
[]

[Outputs]
  file_base = 'val-2i_${temperature_exposure}_out'
  csv = true
  exodus = true
[]
