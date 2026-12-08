# Liquid lithium AD Jacobian regression base
# Unit system: temperature in K; property units depend on the selected material type
# (diffusivity in m^2/s, solubility in atoms m^-3 Pa^-1/2). The tests scale the pre-exponential
# factor so that the property is of order one, which keeps the finite-difference Jacobian accurate.

[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 1
[]

[Variables]
  [temperature]
    initial_condition = 900
  []
[]

[Materials]
  [lithium_property]
    type = TritiumDiffusivityLithium
    temperature = temperature
    model = Moriyama1992
    validity_action = ignore
    property_name = property
    ad_property_name = ad_property
  []
[]

[Kernels]
  [ad_consumption]
    type = ADMatReactionFlexible
    variable = temperature
    reaction_rate_name = ad_property
  []
[]

[Executioner]
  type = Steady
  solve_type = NEWTON
[]
