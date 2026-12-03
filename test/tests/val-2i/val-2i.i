# Validation case val-2i, using the adaptive time stepper for the full TPE exposure,
# cool-down and TDS simulation. The model itself is defined in val-2i_base.i.

!include val-2i_base.i

[Executioner]
  [TimeStepper]
    type = IterationAdaptiveDT
    dt = 1.0
    iteration_window = 5
    optimal_iterations = 26
    growth_factor = 1.1
    cutback_factor = 0.9
    cutback_factor_at_failure = 0.5
    timestep_limiting_postprocessor = max_time_step_size
  []
[]
