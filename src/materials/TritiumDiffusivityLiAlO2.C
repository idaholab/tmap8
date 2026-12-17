/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2026 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#include "TritiumDiffusivityLiAlO2.h"

registerMooseObject("TMAP8App", TritiumDiffusivityLiAlO2);

namespace
{
/// Selected model, as the helper enum
LiAlO2PropertyHelper::DiffusivityModel
selectedLiAlO2Model(const InputParameters & parameters)
{
  return parameters.get<MooseEnum>("model").getEnum<LiAlO2PropertyHelper::DiffusivityModel>();
}

/// Isotope requested in the input, or the isotope the selected model was measured for if unset
HydrogenIsotope::Isotope
requestedLiAlO2Isotope(const InputParameters & parameters)
{
  if (parameters.isParamValid("isotope"))
    return parameters.get<MooseEnum>("isotope").getEnum<HydrogenIsotope::Isotope>();
  return LiAlO2PropertyHelper::diffusivityModelData(selectedLiAlO2Model(parameters)).isotope;
}
}

InputParameters
TritiumDiffusivityLiAlO2::validParams()
{
  auto params = ValidatedModelMaterial::validParams();
  params.addClassDescription(
      "Computes hydrogen isotope diffusivity in gamma-LiAlO$_2$ from literature correlations, with "
      "classical isotope scaling, and provides both regular and AD material properties.");
  params.addParam<MaterialPropertyName>(
      "property_name", "diffusivity", "The regular material property name for the diffusivity.");
  params.addParam<MaterialPropertyName>(
      "ad_property_name", "ad_diffusivity", "The AD material property name for the diffusivity.");
  params.addRequiredParam<MooseEnum>(
      "model",
      MooseEnum(LiAlO2PropertyHelper::getDiffusivityModelOptions()),
      "The gamma-LiAlO$_2$ hydrogen isotope diffusivity correlation.");
  params.addParam<MooseEnum>(
      "isotope",
      MooseEnum(HydrogenIsotope::getIsotopeOptions()),
      "The hydrogen isotope the diffusivity is requested for. If it is not provided, the isotope "
      "the selected model was measured for is used, and a warning says so.");
  params.addParam<bool>("isotope_scaling",
                        true,
                        "Whether to scale the pre-exponential factor of the model from the "
                        "isotope it was measured for to the requested isotope with the classical "
                        "factor sqrt(m_measured / m_requested). If false and the isotopes differ, "
                        "the 'validity_action' applies.");
  return params;
}

TritiumDiffusivityLiAlO2::TritiumDiffusivityLiAlO2(const InputParameters & parameters)
  : ValidatedModelMaterial(
        parameters,
        [&parameters](const LiAlO2PropertyHelper::DiffusivityModel model)
        {
          return LiAlO2PropertyHelper::diffusivityModelDataForIsotope(
              model, requestedLiAlO2Isotope(parameters), parameters.get<bool>("isotope_scaling"));
        }),
    _diffusivity(declareProperty<Real>(getParam<MaterialPropertyName>("property_name"))),
    _ad_diffusivity(declareADProperty<Real>(getParam<MaterialPropertyName>("ad_property_name")))
{
  const auto requested = requestedLiAlO2Isotope(parameters);
  if (!isParamValid("isotope"))
    mooseWarning("The 'isotope' parameter is not set, so the diffusivity is computed for isotope ",
                 HydrogenIsotope::isotopeName(requested),
                 ", the isotope model '",
                 _model_name,
                 "' was measured for. Set 'isotope' to silence this warning.");

  // The model data was scaled to the requested isotope if requested; otherwise compare directly
  applyParamValidityAction(
      HydrogenIsotope::isotopeMessage(
          name(), _model_name, _model_data.isotope, requested, _model_data.metadata),
      "isotope");
}

void
TritiumDiffusivityLiAlO2::computeQpProperties()
{
  checkTemperatureValidity(MetaPhysicL::raw_value(_temperature[_qp]));

  const auto ad_value = LiAlO2PropertyHelper::computeDiffusivity(_model_data, _temperature[_qp]);
  _diffusivity[_qp] = MetaPhysicL::raw_value(ad_value);
  _ad_diffusivity[_qp] = ad_value;
}
