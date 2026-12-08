# Interface coefficients for the gas type tests of the ADSpeciesWallMassFluxFunctorMaterial 'rate'
# flux law. Include this file before base.i, so that the units expressions are evaluated.

# Gas-type interface coefficients (only used when flux_law = rate). Sized so the steady-state
# concentration is O(1e-3 mol/m^3) with the dissociation sink about 10% of the advection term, so both
# surface terms are exercised well above the kernel's regularized-flow-sign (~1e-13) noise floor.
primary_dissociation_coefficient = '${units 3.5e-06 mol/Pa/m^2/s}'
primary_recombination_coefficient = '${units 2.8e-02 m^4/s}'
