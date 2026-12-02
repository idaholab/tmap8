/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2026 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#include "TritiumDiffusivityLithium.h"

registerMooseObject("TMAP8App", TritiumDiffusivityLithium);

namespace
{
/// Isotope requested in the input, as the helper enum
LithiumPropertyHelper::Isotope
requestedLithiumIsotope(const InputParameters & parameters)
{
  return parameters.get<MooseEnum>("isotope").getEnum<LithiumPropertyHelper::Isotope>();
}
}

InputParameters
TritiumDiffusivityLithium::validParams()
{
  auto params = ValidatedModelMaterial::validParams();
  params.addClassDescription("Computes hydrogen isotope diffusivity in liquid lithium from "
                             "literature correlations, with optional classical isotope scaling, "
                             "and provides both regular and AD material properties.");
  params.addParam<MaterialPropertyName>(
      "property_name", "diffusivity", "The regular material property name for the diffusivity.");
  params.addParam<MaterialPropertyName>(
      "ad_property_name", "ad_diffusivity", "The AD material property name for the diffusivity.");
  params.addRequiredParam<MooseEnum>(
      "model",
      MooseEnum(LithiumPropertyHelper::getDiffusivityModelOptions()),
      "The liquid lithium hydrogen isotope diffusivity correlation.");
  params.addParam<MooseEnum>("isotope",
                             MooseEnum(LithiumPropertyHelper::getIsotopeOptions(), "T"),
                             "The hydrogen isotope the diffusivity is requested for.");
  params.addParam<bool>("isotope_scaling",
                        false,
                        "Whether to scale the pre-exponential factor of the model from the "
                        "isotope it was measured for to the requested isotope with the classical "
                        "factor sqrt(m_measured / m_requested). If false and the isotopes differ, "
                        "the 'validity_action' applies.");
  params.addCoupledVar("pressure",
                       "The hydrogen isotope partial pressure in Pa. It is only used to check the "
                       "documented pressure range of the selected model, and the check is skipped "
                       "if it is not provided.");
  return params;
}

TritiumDiffusivityLithium::TritiumDiffusivityLithium(const InputParameters & parameters)
  : ValidatedModelMaterial(
        parameters,
        [&parameters](const LithiumPropertyHelper::DiffusivityModel model)
        {
          return LithiumPropertyHelper::diffusivityModelDataForIsotope(
              model, requestedLithiumIsotope(parameters), parameters.get<bool>("isotope_scaling"));
        }),
    _pressure(isCoupled("pressure") ? &adCoupledValue("pressure") : nullptr),
    _diffusivity(declareProperty<Real>(getParam<MaterialPropertyName>("property_name"))),
    _ad_diffusivity(declareADProperty<Real>(getParam<MaterialPropertyName>("ad_property_name")))
{
  // The model data was scaled to the requested isotope if requested; otherwise compare directly
  applyParamValidityAction(
      LithiumPropertyHelper::isotopeMessage(name(),
                                            _model_name,
                                            _model_data.isotope,
                                            requestedLithiumIsotope(parameters),
                                            _model_data.metadata,
                                            /*scaling_available=*/true),
      "isotope");
}

void
TritiumDiffusivityLithium::computeQpProperties()
{
  checkTemperatureValidity(MetaPhysicL::raw_value(_temperature[_qp]));
  if (_pressure)
    checkPressureValidity(MetaPhysicL::raw_value((*_pressure)[_qp]));

  const auto ad_value = LithiumPropertyHelper::computeDiffusivity(_model_data, _temperature[_qp]);
  _diffusivity[_qp] = MetaPhysicL::raw_value(ad_value);
  _ad_diffusivity[_qp] = ad_value;
}
