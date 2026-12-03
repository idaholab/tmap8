# Short, light version of validation case val-2i used for regression testing. It uses a
# constant time step so that the reported time steps do not depend on the solver's recovery
# from the bound-constrained solve, making the CSV comparison portable across platforms.
# The model itself is defined in val-2i_base.i.

!include val-2i_base.i

[Executioner]
  [TimeStepper]
    type = ConstantDT
    dt = 1.0
  []
[]
