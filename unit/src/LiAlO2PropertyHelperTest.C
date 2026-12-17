/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2026 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#include "gtest/gtest.h"

#include "LiAlO2PropertyHelper.h"
#include "ModelValidity.h"
#include "MooseTypes.h"
#include "ADReal.h"

#include <cmath>
#include <vector>

using namespace LiAlO2PropertyHelper;
using namespace ModelValidity;

namespace
{
/// All diffusivity models, so that tests loop over every model
const std::vector<DiffusivityModel> all_diffusivity_models = {DiffusivityModel::Okuno1986,
                                                              DiffusivityModel::Bruning1982};

/// Relative difference between two values
Real
relativeError(const Real value, const Real reference)
{
  return std::abs(value - reference) / std::abs(reference);
}
}

/// The enum option strings must stay in sync with the names used in input files
TEST(LiAlO2PropertyHelperTest, optionStrings)
{
  EXPECT_EQ(getDiffusivityModelOptions(), "Okuno1986 Bruning1982");
  EXPECT_EQ(HydrogenIsotope::getIsotopeOptions(), "H D T");
}

/// The documented validity range (K), measured isotope and kind of each diffusivity model
TEST(LiAlO2PropertyHelperTest, modelMetadata)
{
  const auto check = [](const DiffusivityModel model,
                        const Real min_t,
                        const Real max_t,
                        const DiffusivityKind kind)
  {
    const auto data = diffusivityModelData(model);
    EXPECT_DOUBLE_EQ(data.metadata.min_temperature, min_t);
    EXPECT_DOUBLE_EQ(data.metadata.max_temperature, max_t);
    EXPECT_TRUE(data.metadata.check_temperature);
    EXPECT_FALSE(data.metadata.has_pressure_range);
    EXPECT_FALSE(data.metadata.has_composition_range);
    EXPECT_EQ(data.isotope, Isotope::T);
    EXPECT_EQ(data.kind, kind);
  };
  check(DiffusivityModel::Okuno1986, 630.0, 930.0, DiffusivityKind::bulk);
  check(DiffusivityModel::Bruning1982, 878.0, 1178.0, DiffusivityKind::effective);

  EXPECT_EQ(diffusivityKindName(DiffusivityKind::bulk), "bulk");
  EXPECT_EQ(diffusivityKindName(DiffusivityKind::effective), "effective");
}

/// Every model must accept its bounds and midpoint, and reject values just outside
TEST(LiAlO2PropertyHelperTest, isInRange)
{
  for (const auto model : all_diffusivity_models)
  {
    const auto m = diffusivityModelData(model).metadata;
    EXPECT_TRUE(isInRange(m, m.min_temperature)) << m.citation;
    EXPECT_TRUE(isInRange(m, m.max_temperature)) << m.citation;
    EXPECT_TRUE(isInRange(m, 0.5 * (m.min_temperature + m.max_temperature))) << m.citation;
    EXPECT_FALSE(isInRange(m, m.min_temperature - 1.0)) << m.citation;
    EXPECT_FALSE(isInRange(m, m.max_temperature + 1.0)) << m.citation;
  }

  const auto metadata = diffusivityModelData(DiffusivityModel::Okuno1986).metadata;
  const auto message = validityMessage("mat", "Okuno1986", 629.0, metadata);
  EXPECT_NE(message.find("In mat: model 'Okuno1986' is being used outside its documented validity "
                         "range because temperature 629.00 K is outside [630.00, 930.00] K. "
                         "Source: Okuno and Kudo (1986)."),
            std::string::npos)
      << message;
}

/// Diffusivities against the correlations evaluated in their published form and units (cm^2/s),
/// with the values calculated independently of the helper
TEST(LiAlO2PropertyHelperTest, diffusivityMatchesPaperForm)
{
  const Real R = PhysicalConstants::ideal_gas_constant;
  for (const Real temperature : {630.0, 700.0, 800.0, 930.0})
  {
    // Okuno and Kudo (1986), abstract: D = 2.1e-5 exp(-90.3 kJ/mol / (R T)) cm^2/s
    const Real okuno_cm2 = 2.1e-5 * std::exp(-90.3e3 / (R * temperature));
    EXPECT_LT(relativeError(computeDiffusivity(diffusivityModelData(DiffusivityModel::Okuno1986),
                                               temperature),
                            okuno_cm2 * 1e-4),
              1e-12)
        << "T = " << temperature;
  }
  for (const Real temperature : {878.0, 1000.0, 1100.0, 1178.0})
  {
    // Bruning, Guggi and Ihle (1982), eq. (5): ln(D / (cm^2/s)) = -5.78 - 9.73e3 / T
    const Real bruning_cm2 = std::exp(-5.78 - 9.73e3 / temperature);
    EXPECT_LT(relativeError(computeDiffusivity(diffusivityModelData(DiffusivityModel::Bruning1982),
                                               temperature),
                            bruning_cm2 * 1e-4),
              1e-12)
        << "T = " << temperature;
  }

  // Reference values in m^2/s, also used by the regression tests
  EXPECT_LT(
      relativeError(computeDiffusivity(diffusivityModelData(DiffusivityModel::Okuno1986), 800.0),
                    2.6690052227672e-15),
      1e-12);
  EXPECT_LT(
      relativeError(computeDiffusivity(diffusivityModelData(DiffusivityModel::Bruning1982), 1028.0),
                    2.3943579275409e-11),
      1e-12);
}

/// The two models are about two and a half orders of magnitude apart where their ranges overlap, as
/// reported by Lucuta et al. (1991)
TEST(LiAlO2PropertyHelperTest, modelsDisagreeByAboutTwoAndAHalfOrders)
{
  // Middle of the overlap of the two temperature ranges, 878-930 K
  const Real temperature = 900.0;
  const Real ratio =
      computeDiffusivity(diffusivityModelData(DiffusivityModel::Bruning1982), temperature) /
      computeDiffusivity(diffusivityModelData(DiffusivityModel::Okuno1986), temperature);
  EXPECT_GT(ratio, 300.0);
  EXPECT_LT(ratio, 1000.0);
}

/// The classical isotope scaling of the prefactor, only applied when requested
TEST(LiAlO2PropertyHelperTest, isotopeScaling)
{
  const auto published = diffusivityModelData(DiffusivityModel::Okuno1986);

  for (const auto isotope : {Isotope::H, Isotope::D, Isotope::T})
  {
    const auto unscaled =
        diffusivityModelDataForIsotope(DiffusivityModel::Okuno1986, isotope, false);
    EXPECT_EQ(unscaled.isotope, Isotope::T);
    EXPECT_DOUBLE_EQ(unscaled.prefactor, published.prefactor);

    const auto scaled = diffusivityModelDataForIsotope(DiffusivityModel::Okuno1986, isotope, true);
    EXPECT_EQ(scaled.isotope, isotope);
    EXPECT_DOUBLE_EQ(scaled.activation_energy, published.activation_energy);
  }

  // D_H / D_T = sqrt(3), D_D / D_T = sqrt(3 / 2)
  EXPECT_DOUBLE_EQ(
      diffusivityModelDataForIsotope(DiffusivityModel::Bruning1982, Isotope::H, true).prefactor,
      diffusivityModelData(DiffusivityModel::Bruning1982).prefactor * std::sqrt(3.0));
  EXPECT_DOUBLE_EQ(
      diffusivityModelDataForIsotope(DiffusivityModel::Bruning1982, Isotope::D, true).prefactor,
      diffusivityModelData(DiffusivityModel::Bruning1982).prefactor * std::sqrt(1.5));

  // The message names the object, model and both isotopes, and is empty for the same isotope
  EXPECT_EQ(HydrogenIsotope::isotopeMessage(
                "mat", "Okuno1986", Isotope::T, Isotope::T, published.metadata),
            "");
  const auto message = HydrogenIsotope::isotopeMessage(
      "mat", "Okuno1986", Isotope::T, Isotope::D, published.metadata);
  EXPECT_NE(message.find("In mat: model 'Okuno1986' is being used outside its documented validity "
                         "range because it was measured for isotope T but isotope D is requested "
                         "without isotope scaling. Source: Okuno and Kudo (1986)."),
            std::string::npos)
      << message;
}

/// AD derivatives must equal the analytic derivative dD/dT = D Ea / (R T^2). This checks the
/// derivative independently of the finite-difference Jacobian regression test.
TEST(LiAlO2PropertyHelperTest, adDerivativeMatchesAnalytic)
{
  for (const auto model : all_diffusivity_models)
    for (const Real temperature : {700.0, 900.0, 1100.0})
    {
      const auto data = diffusivityModelData(model);
      ADReal t = temperature;
      Moose::derivInsert(t.derivatives(), 0, 1.0);

      const auto d = computeDiffusivity(data, t);
      const Real expected = MetaPhysicL::raw_value(d) * data.activation_energy /
                            (ideal_gas_constant * temperature * temperature);
      EXPECT_LT(relativeError(d.derivatives()[0], expected), 1e-12);
    }
}
