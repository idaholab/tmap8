# FLiBe material property evaluated at two temperatures
# Unit system: temperature in K, diffusivity in m^2/s, solubility in molecules/m^3/Pa
# The material model is not set here: each test selects it with cli_args

[Mesh]
  [base_mesh]
    type = GeneratedMeshGenerator
    dim = 1
    nx = 2
    xmax = 2
  []
  [subdomains]
    type = SubdomainPerElementGenerator
    input = base_mesh
    subdomain_ids = '0 1'
  []
[]

[AuxVariables]
  [temperature]
    family = MONOMIAL
    order = CONSTANT
  []
[]

[AuxKernels]
  [temperature_1]
    type = ConstantAux
    variable = temperature
    block = 0
    value = 850
    execute_on = INITIAL
  []
  [temperature_2]
    type = ConstantAux
    variable = temperature
    block = 1
    value = 860
    execute_on = INITIAL
  []
[]

[Materials]
  [flibe_property]
    type = TritiumDiffusivityFLiBe
    temperature = temperature
    property_name = property
    ad_property_name = ad_property
  []
[]

[Postprocessors]
  [value_1]
    type = ElementAverageMaterialProperty
    block = 0
    mat_prop = property
    execute_on = INITIAL
  []
  [ad_value_1]
    type = ADElementAverageMaterialProperty
    block = 0
    mat_prop = ad_property
    execute_on = INITIAL
  []
  [value_2]
    type = ElementAverageMaterialProperty
    block = 1
    mat_prop = property
    execute_on = INITIAL
  []
  [ad_value_2]
    type = ADElementAverageMaterialProperty
    block = 1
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
