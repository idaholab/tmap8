# Short, light version of validation case val-2i used for regression testing. The model itself is
# defined in val-2i_base.i.
#
# The start of the plasma exposure requires a small time step. While the implantation source is
# loading the initially empty traps, the bound-constrained solve cycles between active sets for the
# trapped-species lower bounds instead of converging. FunctionDT holds dt at 0.25 s through the
# first second, which is the most restrictive part, and then switches to 2 s.
#
# The step size the solve tolerates after that first second is not monotonic, so there is no single
# threshold below which the solve is safe. Sweeping the post-transient step from 1.5 to 3.5 s
# converges at 1.5, 1.75, 2.0, 2.5, 3.0, 3.1 and 3.25 s, but takes cutbacks at 2.25, 2.6, 2.75,
# 2.9, 3.2, 3.3 and 3.5 s. The 2 s step is therefore chosen from the lowest contiguous band of
# converging values rather than from just below a failure, which keeps the choice robust to small
# platform and solver differences. That band extends from below 1 s up to about 2.12 s (2.13 s and
# above take cutbacks until the next band opens at 2.5 s). Prescribing the step size this way keeps
# the time stepping reproducible for testing purposes while limiting the run time.

!include val-2i_base.i

[Functions]
  [time_step_function]
    type = PiecewiseConstant
    direction = LEFT_INCLUSIVE
    x = '0 1'
    y = '0.25 2.0'
  []
[]

[Executioner]
  [TimeStepper]
    type = FunctionDT
    function = time_step_function
  []
[]

[Outputs]
  # The output times are prescribed so that they do not depend on the time steps the solve
  # actually takes. If the solve takes a cutback, for example after a recovery from a checkpoint,
  # it still reports at these times and at no others, so the recovered run and the direct run
  # produce the same rows. The times match the step size prescribed above over the 20 s that the
  # regression test simulates, and must be updated together with it.
  [synced]
    type = CSV
    sync_times = '0 0.25 0.5 0.75 1 3 5 7 9 11 13 15 17 19 20'
    sync_only = true
  []
[]
