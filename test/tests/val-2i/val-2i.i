# Validation Problem #2i
# "Deuterium retention in neutron-irradiated single-crystal tungsten" based on
# Shimada, M., Oya, Y., Wampler, W. R., Yamauchi, Y., Taylor, C. N., Garrison, L. M.,
# Buchenauer, D. A., & Hatano, Y. (2018). Deuterium retention in neutron-irradiated
# single-crystal tungsten. Fusion Engineering and Design, 136(B), 1161.
# DOI: 10.1016/j.fusengdes.2018.04.094

# This input file uses the adaptive time stepper for the full TPE exposure, cool-down and
# TDS simulation. The model itself is defined in val-2i_base.i.

!include val-2i_base.i

[Executioner]
  [TimeStepper]
    type = IterationAdaptiveDT
    dt = 0.25
    iteration_window = 5
    optimal_iterations = 26
    growth_factor = 1.1
    cutback_factor = 0.9
    cutback_factor_at_failure = 0.5
    timestep_limiting_postprocessor = max_time_step_size
  []
[]

[Outputs]
  csv = true
[]
