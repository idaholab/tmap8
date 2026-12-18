/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2026 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#pragma once

#include "ValidatedModelMaterial.h"

#include "CeramicDiffusivityHelper.h"

#include <functional>

/**
 * Base class for the hydrogen isotope diffusivity materials of the lithium ceramic breeders. It
 * evaluates one Arrhenius correlation selected with the 'model' parameter, scales it from the
 * isotope it was measured for to the requested 'isotope' with the classical factor
 * sqrt(m_measured / m_requested) unless 'isotope_scaling' is false, checks the temperature validity
 * range, and provides the diffusivity as both a regular and an AD material property.
 *
 * A derived class only adds the required MooseEnum parameter 'model', with the options of its
 * ModelEnum, and passes the lookup function of its model data to the constructor.
 *
 * @tparam ModelEnum enum class of the available models (declared with CreateMooseEnumClass)
 */
template <typename ModelEnum>
class TritiumDiffusivityCeramicBase
  : public ValidatedModelMaterial<ModelEnum, CeramicDiffusivity::DiffusivityModelData>
{
public:
  /// Function returning the data of a model, as published
  using Lookup = std::function<CeramicDiffusivity::DiffusivityModelData(ModelEnum)>;

  static InputParameters validParams();

  /**
   * @param parameters the input parameters
   * @param lookup function returning the data of a model, as published
   */
  TritiumDiffusivityCeramicBase(const InputParameters & parameters, const Lookup & lookup);

protected:
  void computeQpProperties() override;

  /// Regular diffusivity material property
  MaterialProperty<Real> & _diffusivity;
  /// AD diffusivity material property
  ADMaterialProperty<Real> & _ad_diffusivity;

private:
  using Base = ValidatedModelMaterial<ModelEnum, CeramicDiffusivity::DiffusivityModelData>;

  /**
   * Isotope requested in the input, or the isotope the selected model was measured for if unset
   * @param parameters the input parameters
   * @param lookup function returning the data of a model, as published
   */
  static HydrogenIsotope::Isotope requestedIsotope(const InputParameters & parameters,
                                                   const Lookup & lookup);
};

template <typename ModelEnum>
InputParameters
TritiumDiffusivityCeramicBase<ModelEnum>::validParams()
{
  InputParameters params = Base::validParams();
  params.addParam<MaterialPropertyName>(
      "property_name", "diffusivity", "The regular material property name for the diffusivity.");
  params.addParam<MaterialPropertyName>(
      "ad_property_name", "ad_diffusivity", "The AD material property name for the diffusivity.");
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

template <typename ModelEnum>
HydrogenIsotope::Isotope
TritiumDiffusivityCeramicBase<ModelEnum>::requestedIsotope(const InputParameters & parameters,
                                                           const Lookup & lookup)
{
  if (parameters.isParamValid("isotope"))
    return parameters.get<MooseEnum>("isotope").template getEnum<HydrogenIsotope::Isotope>();
  return lookup(parameters.get<MooseEnum>("model").template getEnum<ModelEnum>()).isotope;
}

template <typename ModelEnum>
TritiumDiffusivityCeramicBase<ModelEnum>::TritiumDiffusivityCeramicBase(
    const InputParameters & parameters, const Lookup & lookup)
  : Base(parameters,
         [&parameters, &lookup](const ModelEnum model)
         {
           return CeramicDiffusivity::dataForIsotope(lookup(model),
                                                     requestedIsotope(parameters, lookup),
                                                     parameters.get<bool>("isotope_scaling"));
         }),
    _diffusivity(this->template declareProperty<Real>(
        this->template getParam<MaterialPropertyName>("property_name"))),
    _ad_diffusivity(this->template declareADProperty<Real>(
        this->template getParam<MaterialPropertyName>("ad_property_name")))
{
  const auto requested = requestedIsotope(parameters, lookup);
  if (!this->isParamValid("isotope"))
    this->mooseWarning(
        "The 'isotope' parameter is not set, so the diffusivity is computed for isotope ",
        HydrogenIsotope::isotopeName(requested),
        ", the isotope model '",
        this->_model_name,
        "' was measured for. Set 'isotope' to silence this warning.");

  // The model data was scaled to the requested isotope if requested; otherwise compare directly
  this->applyParamValidityAction(HydrogenIsotope::isotopeMessage(this->name(),
                                                                 this->_model_name,
                                                                 this->_model_data.isotope,
                                                                 requested,
                                                                 this->_model_data.metadata),
                                 "isotope");
}

template <typename ModelEnum>
void
TritiumDiffusivityCeramicBase<ModelEnum>::computeQpProperties()
{
  const auto qp = this->_qp;
  this->checkTemperatureValidity(MetaPhysicL::raw_value(this->_temperature[qp]));

  const auto ad_value =
      CeramicDiffusivity::computeDiffusivity(this->_model_data, this->_temperature[qp]);
  _diffusivity[qp] = MetaPhysicL::raw_value(ad_value);
  _ad_diffusivity[qp] = ad_value;
}
