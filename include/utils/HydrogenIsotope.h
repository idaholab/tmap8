/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2026 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#pragma once

#include "MooseEnum.h"
#include "MooseError.h"
#include "ModelValidity.h"

#include <cmath>
#include <string>

/**
 * Hydrogen isotope enum and helper functions shared by the materials that evaluate literature
 * correlations measured for a given hydrogen isotope (e.g. TritiumDiffusivityPbLi and
 * TritiumDiffusivityLiAlO2).
 */
namespace HydrogenIsotope
{
/// Hydrogen isotopes, ordered by increasing mass
CreateMooseEnumClass(Isotope, H, D, T);

/**
 * Mass number of a hydrogen isotope (-)
 * @param isotope the isotope
 */
inline Real
isotopeMassNumber(const Isotope isotope)
{
  switch (isotope)
  {
    case Isotope::H:
      return 1.0;
    case Isotope::D:
      return 2.0;
    case Isotope::T:
      return 3.0;
  }
  mooseError("Unsupported hydrogen isotope.");
}

/**
 * Name of a hydrogen isotope, used in messages
 * @param isotope the isotope
 */
inline std::string
isotopeName(const Isotope isotope)
{
  switch (isotope)
  {
    case Isotope::H:
      return "H";
    case Isotope::D:
      return "D";
    case Isotope::T:
      return "T";
  }
  mooseError("Unsupported hydrogen isotope.");
}

/**
 * Classical (mass) isotope scaling factor of a diffusivity prefactor, D_requested / D_measured =
 * sqrt(m_measured / m_requested), the ratio predicted by classical rate theory.
 * @param measured the isotope the correlation was measured for
 * @param requested the isotope the diffusivity is requested for
 */
inline Real
isotopeScalingFactor(const Isotope measured, const Isotope requested)
{
  return std::sqrt(isotopeMassNumber(measured) / isotopeMassNumber(requested));
}

/**
 * Build the message describing a model used for another isotope than the one it was measured for
 * without isotope scaling.
 * @param object_name name of the material object
 * @param model_name name of the selected model
 * @param measured the isotope the correlation was measured for
 * @param requested the isotope requested by the user
 * @param metadata the model metadata
 * @param treatment how the model is applied to the requested isotope, completing "isotope Y is
 *                  requested ..."
 * @return the message, or an empty string if the isotopes are the same
 */
inline std::string
isotopeMessage(const std::string & object_name,
               const std::string & model_name,
               const Isotope measured,
               const Isotope requested,
               const ModelValidity::ModelMetadata & metadata,
               const std::string & treatment = "without isotope scaling")
{
  if (measured == requested)
    return "";

  return "In " + object_name + ": model '" + model_name +
         "' is being used outside its documented validity range because it was measured for "
         "isotope " +
         isotopeName(measured) + " but isotope " + isotopeName(requested) + " is requested " +
         treatment + ". Source: " + metadata.citation + ". " + metadata.validity_note;
}
}
