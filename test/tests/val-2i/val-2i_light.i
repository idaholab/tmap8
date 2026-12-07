# Short, light version of validation case val-2i used for regression testing. The model itself is
# defined in val-2i_base.i.
#
# The start of the plasma exposure requires a small time step. While the implantation source is
# loading the initially empty traps, the bound-constrained solve cycles between active sets for the
# trapped-species lower bounds instead of converging, and the step size at which this sets in scales
# with the source amplitude. FunctionDT holds dt at 0.25 s through the first second, which is the
# most restrictive part, and then switches to 2 s. The solve remains somewhat sensitive until about
# t = 5 s, so the 2 s step is held well below the size at which it first fails to converge, 3.5 s.
# Prescribing the step size this way keeps the time stepping reproducible for testing purposes while
# limiting the run time.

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
