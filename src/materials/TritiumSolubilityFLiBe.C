/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2026 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#include "TritiumSolubilityFLiBe.h"

registerMooseObject("TMAP8App", TritiumSolubilityFLiBe);

InputParameters
TritiumSolubilityFLiBe::validParams()
{
  auto params = ValidatedModelMaterial::validParams();
  params.addClassDescription(
      "Computes hydrogen isotope Henry's law solubility in FLiBe, in molecules/m$^3$/Pa, from "
      "literature correlations and provides both regular and AD material properties.");
  params.addParam<MaterialPropertyName>(
      "property_name", "solubility", "The regular material property name for the solubility.");
  params.addParam<MaterialPropertyName>(
      "ad_property_name", "ad_solubility", "The AD material property name for the solubility.");
  params.addRequiredParam<MooseEnum>("model",
                                     MooseEnum(FLiBePropertyHelper::getSolubilityModelOptions()),
                                     "The FLiBe hydrogen isotope Henry's law solubility "
                                     "correlation. There is no default because the "
                                     "published values differ by about three orders of magnitude.");
  return params;
}

TritiumSolubilityFLiBe::TritiumSolubilityFLiBe(const InputParameters & parameters)
  : ValidatedModelMaterial(parameters, FLiBePropertyHelper::solubilityModelData),
    _solubility(declareProperty<Real>(getParam<MaterialPropertyName>("property_name"))),
    _ad_solubility(declareADProperty<Real>(getParam<MaterialPropertyName>("ad_property_name")))
{
}

void
TritiumSolubilityFLiBe::computeQpProperties()
{
  checkTemperatureValidity(MetaPhysicL::raw_value(_temperature[_qp]));

  const auto ad_value = FLiBePropertyHelper::computeSolubility(_model_data, _temperature[_qp]);
  _solubility[_qp] = MetaPhysicL::raw_value(ad_value);
  _ad_solubility[_qp] = ad_value;
}
