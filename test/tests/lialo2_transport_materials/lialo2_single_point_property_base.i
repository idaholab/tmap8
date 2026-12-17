# gamma-LiAlO2 single-point material property regression base
# Unit system: temperature in K, diffusivity in m^2/s

[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 1
[]

[AuxVariables]
  [temperature]
    family = MONOMIAL
    order = CONSTANT
  []
[]

[AuxKernels]
  [set_temperature]
    type = ConstantAux
    variable = temperature
    value = 800
    execute_on = INITIAL
  []
[]

[Materials]
  [lialo2_property]
    type = TritiumDiffusivityLiAlO2
    temperature = temperature
    model = Okuno1986
    isotope = T
    validity_action = ignore
    property_name = property
    ad_property_name = ad_property
  []
[]

[Postprocessors]
  [value]
    type = ElementAverageMaterialProperty
    mat_prop = property
    execute_on = INITIAL
  []
  [ad_value]
    type = ADElementAverageMaterialProperty
    mat_prop = ad_property
    execute_on = INITIAL
  []
[]

[Problem]
  solve = false
[]

[Executioner]
  type = Steady
[]

[Outputs]
  csv = true
  execute_on = INITIAL
[]