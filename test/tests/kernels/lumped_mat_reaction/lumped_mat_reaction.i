# Test of the LumpedMatReaction kernel.
# Two variables, u and v, decay with their own rate and are coupled through a lumped reaction term.
# The variable u is lumped (MassLumpedTimeDerivative), diffuses, and has two lumped reaction terms:
#   - an own decay with rate k_u (variable of the kernel),
#   - a loss proportional to the coupled variable v with rate k_uv (coupled variable 'v').
# The variable v only decays, with rate k_v.
# The initial conditions are uniform and the boundaries are closed, so the diffusion does not act.
# The solution is then uniform and follows the implicit Euler decay with a uniform step.
# The postprocessor `error_v` compares v with this solution. The variable u is checked with the gold file.
# Parameters (all rates in 1/s):
k_u = 0.5
k_v = 0.2
k_uv = 0.1
u0 = 1
v0 = 2
dt = '${units 0.1 s}'
n_steps = 10
nx = 10

[Mesh]
  [mesh]
    type = GeneratedMeshGenerator
    dim = 1
    nx = ${nx}
  []
[]

[Variables]
  [u]
    initial_condition = ${u0}
  []
  [v]
    initial_condition = ${v0}
  []
[]

[Kernels]
  [time_u]
    type = MassLumpedTimeDerivative
    variable = u
  []
  [diffusion_u]
    type = MatDiffusion
    variable = u
    diffusivity = 1
  []
  [decay_u]
    type = LumpedMatReaction
    variable = u
    reaction_rate = '${fparse -k_u}'
  []
  [coupled_loss_from_v]
    type = LumpedMatReaction
    variable = u
    v = v
    reaction_rate = '${fparse -k_uv}'
  []
  [time_v]
    type = MassLumpedTimeDerivative
    variable = v
  []
  [decay_v]
    type = LumpedMatReaction
    variable = v
    reaction_rate = '${fparse -k_v}'
  []
[]

[Postprocessors]
  [u_mean]
    type = ElementAverageValue
    variable = u
  []
  [v_mean]
    type = ElementAverageValue
    variable = v
  []
  # Implicit Euler: v_n = v_{n-1} / (1 + k_v dt)
  [v_exact]
    type = ParsedPostprocessor
    expression = '${v0} / (1 + ${k_v} * ${dt})^(t / ${dt})'
    use_t = true
  []
  [error_v]
    type = ParsedPostprocessor
    pp_names = 'v_mean v_exact'
    expression = 'abs(v_mean - v_exact) / v_exact'
  []
[]

[Executioner]
  type = Transient
  scheme = implicit-euler
  solve_type = NEWTON
  petsc_options_iname = '-pc_type'
  petsc_options_value = 'lu'
  dt = ${dt}
  num_steps = ${n_steps}
  nl_rel_tol = 1e-12
  nl_abs_tol = 1e-14
[]

[Outputs]
  csv = true
[]
