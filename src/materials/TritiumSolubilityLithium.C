/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2026 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#include "TritiumSolubilityLithium.h"

registerMooseObject("TMAP8App", TritiumSolubilityLithium);

InputParameters
TritiumSolubilityLithium::validParams()
{
  auto params = ValidatedModelMaterial::validParams();
  params.addClassDescription("Computes hydrogen isotope Sieverts solubility in liquid lithium from "
                             "literature correlations, in atoms m$^{-3}$ Pa$^{-1/2}$, and provides "
                             "both regular and AD material properties.");
  params.addParam<MaterialPropertyName>(
      "property_name", "solubility", "The regular material property name for the solubility.");
  params.addParam<MaterialPropertyName>(
      "ad_property_name", "ad_solubility", "The AD material property name for the solubility.");
  params.addRequiredParam<MooseEnum>("model",
                                     MooseEnum(LithiumPropertyHelper::getSolubilityModelOptions()),
                                     "The liquid lithium hydrogen isotope solubility correlation.");
  params.addParam<MooseEnum>(
      "isotope",
      MooseEnum(LithiumPropertyHelper::getIsotopeOptions(), "T"),
      "The hydrogen isotope the solubility is requested for. It is compared with the isotope the "
      "selected model was measured for, and the 'validity_action' applies if they differ. No "
      "isotope scaling is applied to the solubility.");
  params.addRangeCheckedParam<Real>(
      "lithium_molar_mass",
      LithiumPropertyHelper::default_lithium_molar_mass,
      "lithium_molar_mass>0",
      "Molar mass of lithium in g/mol, used to convert the atom ratio of the correlations to a "
      "concentration. The default is natural lithium; set it for $^6$Li-enriched lithium.");
  params.addCoupledVar("pressure",
                       "The hydrogen isotope partial pressure in Pa. It is only used to check the "
                       "documented pressure range of the selected model, and the check is skipped "
                       "if it is not provided.");
  return params;
}

TritiumSolubilityLithium::TritiumSolubilityLithium(const InputParameters & parameters)
  : ValidatedModelMaterial(parameters, LithiumPropertyHelper::solubilityModelData),
    _lithium_molar_mass(getParam<Real>("lithium_molar_mass")),
    _pressure(isCoupled("pressure") ? &adCoupledValue("pressure") : nullptr),
    _solubility(declareProperty<Real>(getParam<MaterialPropertyName>("property_name"))),
    _ad_solubility(declareADProperty<Real>(getParam<MaterialPropertyName>("ad_property_name")))
{
  applyParamValidityAction(
      LithiumPropertyHelper::isotopeMessage(
          name(),
          _model_name,
          _model_data.isotope,
          getParam<MooseEnum>("isotope").getEnum<LithiumPropertyHelper::Isotope>(),
          _model_data.metadata,
          /*scaling_available=*/false),
      "isotope");
}

void
TritiumSolubilityLithium::computeQpProperties()
{
  checkTemperatureValidity(MetaPhysicL::raw_value(_temperature[_qp]));
  if (_pressure)
    checkPressureValidity(MetaPhysicL::raw_value((*_pressure)[_qp]));

  const auto ad_value =
      LithiumPropertyHelper::computeSolubility(_model_data, _temperature[_qp], _lithium_molar_mass);
  _solubility[_qp] = MetaPhysicL::raw_value(ad_value);
  _ad_solubility[_qp] = ad_value;
}
