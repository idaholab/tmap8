/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2026 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#include "gtest/gtest.h"

#include "FLiBePropertyHelper.h"
#include "ModelValidity.h"
#include "MooseTypes.h"
#include "ADReal.h"

#include <cmath>
#include <vector>

using namespace FLiBePropertyHelper;
using namespace ModelValidity;

namespace
{
/// All diffusivity models, so that tests loop over every model
const std::vector<DiffusivityModel> all_diffusivity_models = {DiffusivityModel::Calderoni2008,
                                                              DiffusivityModel::Nakamura2015};

/// All solubility models, so that tests loop over every model
const std::vector<SolubilityModel> all_solubility_models = {SolubilityModel::Malinauskas1974,
                                                            SolubilityModel::Nakamura2015};

/// Relative difference between two values
Real
relativeError(const Real value, const Real reference)
{
  return std::abs(value - reference) / std::abs(reference);
}
}

/// The enum option strings must stay in sync with the names used in input files
TEST(FLiBePropertyHelperTest, optionStrings)
{
  EXPECT_EQ(getDiffusivityModelOptions(), "Calderoni2008 Nakamura2015");
  EXPECT_EQ(getSolubilityModelOptions(), "Malinauskas1974 Nakamura2015");
}

/// The documented validity ranges (K), checked at the bounds and just outside them
TEST(FLiBePropertyHelperTest, ranges)
{
  const auto check = [](const ModelMetadata & metadata, const Real min_t, const Real max_t)
  {
    EXPECT_DOUBLE_EQ(metadata.min_temperature, min_t);
    EXPECT_DOUBLE_EQ(metadata.max_temperature, max_t);
    EXPECT_TRUE(isInRange(metadata, min_t));
    EXPECT_TRUE(isInRange(metadata, max_t));
    EXPECT_FALSE(isInRange(metadata, min_t - 1.0));
    EXPECT_FALSE(isInRange(metadata, max_t + 1.0));
  };
  check(diffusivityModelData(DiffusivityModel::Calderoni2008).metadata, 823.15, 973.15);
  check(diffusivityModelData(DiffusivityModel::Nakamura2015).metadata, 773.15, 873.15);
  check(solubilityModelData(SolubilityModel::Malinauskas1974).metadata, 773.0, 973.0);
  check(solubilityModelData(SolubilityModel::Nakamura2015).metadata, 773.15, 873.15);
}

/// The out-of-range message states the isotope and the measurement basis of every model
TEST(FLiBePropertyHelperTest, isotopeAndBasisInMessage)
{
  std::vector<ModelMetadata> all_metadata;
  for (const auto model : all_diffusivity_models)
    all_metadata.push_back(diffusivityModelData(model).metadata);
  for (const auto model : all_solubility_models)
    all_metadata.push_back(solubilityModelData(model).metadata);

  for (const auto & metadata : all_metadata)
  {
    const auto message = validityMessage("mat", "model", 300.0, metadata);
    EXPECT_NE(message.find(metadata.citation), std::string::npos) << message;
    EXPECT_NE(message.find("Isotope: "), std::string::npos) << message;
    EXPECT_NE(message.find("Basis: "), std::string::npos) << message;
  }
}

/// Diffusivities (m^2/s) against independently calculated values D_0 exp(-E_a / (R T))
TEST(FLiBePropertyHelperTest, diffusivityValues)
{
  const auto check = [](const DiffusivityModel model, const Real temperature, const Real expected)
  {
    const auto value = computeDiffusivity(diffusivityModelData(model), temperature);
    EXPECT_LT(relativeError(value, expected), 1e-9) << "T = " << temperature;
  };
  check(DiffusivityModel::Calderoni2008, 850.0, 2.388163731256738e-9);
  check(DiffusivityModel::Calderoni2008, 950.0, 4.474451107688815e-9);
  check(DiffusivityModel::Nakamura2015, 800.0, 4.729195332812138e-10);
  check(DiffusivityModel::Nakamura2015, 850.0, 5.909804002536656e-10);
}

/// Solubilities (molecules/m^3/Pa) against independently calculated values
TEST(FLiBePropertyHelperTest, solubilityValues)
{
  const auto check = [](const SolubilityModel model, const Real temperature, const Real expected)
  {
    const auto value = computeSolubility(solubilityModelData(model), temperature);
    EXPECT_LT(relativeError(value, expected), 1e-9) << "T = " << temperature;
  };
  check(SolubilityModel::Malinauskas1974, 850.0, 1.942344250996103e17);
  check(SolubilityModel::Malinauskas1974, 973.0, 3.267897283187590e17);
  check(SolubilityModel::Nakamura2015, 800.0, 5.684758715197651e19);
  check(SolubilityModel::Nakamura2015, 850.0, 1.436210732082795e20);
}

/// The Malinauskas1974 model must give back the Ostwald coefficients K_c = K_H R T that Lunn et al.
/// (2026) tabulate for the published correlation. The value at 873 K is not used in the model.
TEST(FLiBePropertyHelperTest, malinauskasOstwaldCoefficients)
{
  const auto ostwald = [](const Real temperature)
  {
    return computeSolubility(solubilityModelData(SolubilityModel::Malinauskas1974), temperature) /
           6.02214076e23 * 8.31446261815324 * temperature;
  };
  EXPECT_LT(relativeError(ostwald(773.0), 1.36e-3), 1e-9);
  // The tabulated value has three significant digits
  EXPECT_LT(relativeError(ostwald(873.0), 2.60e-3), 1e-2);
  EXPECT_LT(relativeError(ostwald(973.0), 4.39e-3), 1e-9);
}

/// The product of the Nakamura2015 diffusivity and solubility must agree with the permeability that
/// the paper reports separately, 1.37e-5 exp(-129.7 kJ/mol / (R T)) mol/m/s/Pa, to 5%
TEST(FLiBePropertyHelperTest, nakamuraPermeability)
{
  for (const Real temperature : {773.15, 823.15, 873.15})
  {
    const Real permeability =
        computeDiffusivity(diffusivityModelData(DiffusivityModel::Nakamura2015), temperature) *
        computeSolubility(solubilityModelData(SolubilityModel::Nakamura2015), temperature) /
        6.02214076e23;
    const Real published = 1.37e-5 * std::exp(-129.7e3 / (8.31446261815324 * temperature));
    EXPECT_LT(relativeError(permeability, published), 0.05) << "T = " << temperature;
  }
}

/// AD derivatives must equal the analytic derivatives with respect to temperature
TEST(FLiBePropertyHelperTest, adDerivativeMatchesAnalytic)
{
  const Real temperature = 850.0;
  ADReal t = temperature;
  Moose::derivInsert(t.derivatives(), 0, 1.0);

  for (const auto model : all_diffusivity_models)
  {
    const auto data = diffusivityModelData(model);
    const auto d = computeDiffusivity(data, t);
    // dD/dT = D E_a / (R T^2)
    const Real expected = MetaPhysicL::raw_value(d) * data.activation_energy /
                          (ideal_gas_constant * temperature * temperature);
    EXPECT_LT(relativeError(d.derivatives()[0], expected), 1e-12);
  }

  for (const auto model : all_solubility_models)
  {
    const auto data = solubilityModelData(model);
    const auto s = computeSolubility(data, t);
    // dK/dT = K E_a / (R T^2), with an additional -K / T for K_H = K_c / (R T)
    const Real expected =
        MetaPhysicL::raw_value(s) *
        (data.activation_energy / (ideal_gas_constant * temperature * temperature) -
         (data.is_ostwald ? 1.0 / temperature : 0.0));
    EXPECT_LT(relativeError(s.derivatives()[0], expected), 1e-12);
  }
}
