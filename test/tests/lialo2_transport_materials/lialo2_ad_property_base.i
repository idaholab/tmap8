# gamma-LiAlO2 AD Jacobian regression base
# Unit system: temperature in K, diffusivity in m^2/s

[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 1
[]

[Variables]
  [temperature]
    initial_condition = 800
  []
[]

[Materials]
  [lialo2_property]
    type = TritiumDiffusivityLiAlO2
    temperature = temperature
    model = Okuno1986
    isotope = T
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