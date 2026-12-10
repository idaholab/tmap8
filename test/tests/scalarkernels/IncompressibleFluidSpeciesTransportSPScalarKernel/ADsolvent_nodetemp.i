# Test solvent type fluid (water, salt, etc) using the fluid node temperature for fluid properties
# and mass transfer. The tests spec sets use_node_temp = 1; all other tests use the
# segment-averaged bulk temperature (use_node_temp = 0). The analytical postprocessors evaluate
# the fluid properties at the same bulk temperature as the kernel.

!include ADsolvent.i
