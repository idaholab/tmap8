/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2026 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#include "TritiumDiffusivityFLiBe.h"

registerMooseObject("TMAP8App", TritiumDiffusivityFLiBe);

InputParameters
TritiumDiffusivityFLiBe::validParams()
{
  auto params = ValidatedModelMaterial::validParams();
  params.addClassDescription("Computes hydrogen isotope diffusivity in FLiBe from literature "
                             "correlations and provides both "
                             "regular and AD material properties.");
  params.addParam<MaterialPropertyName>(
      "property_name", "diffusivity", "The regular material property name for the diffusivity.");
  params.addParam<MaterialPropertyName>(
      "ad_property_name", "ad_diffusivity", "The AD material property name for the diffusivity.");
  params.addRequiredParam<MooseEnum>("model",
                                     MooseEnum(FLiBePropertyHelper::getDiffusivityModelOptions()),
                                     "The FLiBe hydrogen isotope diffusivity correlation.");
  return params;
}

TritiumDiffusivityFLiBe::TritiumDiffusivityFLiBe(const InputParameters & parameters)
  : ValidatedModelMaterial(parameters, FLiBePropertyHelper::diffusivityModelData),
    _diffusivity(declareProperty<Real>(getParam<MaterialPropertyName>("property_name"))),
    _ad_diffusivity(declareADProperty<Real>(getParam<MaterialPropertyName>("ad_property_name")))
{
}

void
TritiumDiffusivityFLiBe::computeQpProperties()
{
  checkTemperatureValidity(MetaPhysicL::raw_value(_temperature[_qp]));

  const auto ad_value = FLiBePropertyHelper::computeDiffusivity(_model_data, _temperature[_qp]);
  _diffusivity[_qp] = MetaPhysicL::raw_value(ad_value);
  _ad_diffusivity[_qp] = ad_value;
}
