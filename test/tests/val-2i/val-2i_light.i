# Short, light version of validation case val-2i used for regression testing. It uses a constant
# time stepper to give reproducible time stepping for testing purposes. The model itself is
# defined in val-2i_base.i.

!include val-2i_base.i

[Executioner]
  [TimeStepper]
    type = ConstantDT
    dt = 1.0
  []
[]
