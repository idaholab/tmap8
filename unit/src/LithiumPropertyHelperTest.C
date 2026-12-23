/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2026 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#include "gtest/gtest.h"

#include "LithiumPropertyHelper.h"
#include "ModelValidity.h"
#include "MooseTypes.h"
#include "ADReal.h"

#include <cmath>
#include <functional>
#include <vector>

using namespace LithiumPropertyHelper;
using namespace ModelValidity;

namespace
{
/// All diffusivity models, so that tests loop over every model
const std::vector<DiffusivityModel> all_diffusivity_models = {
    DiffusivityModel::Alire1976, DiffusivityModel::Moriyama1992, DiffusivityModel::Fukada2005};

/// All solubility models, so that tests loop over every model
const std::vector<SolubilityModel> all_solubility_models = {SolubilityModel::Veleckis1974,
                                                            SolubilityModel::Katsuta1977,
                                                            SolubilityModel::Smith1979Hydrogen,
                                                            SolubilityModel::Smith1979Deuterium,
                                                            SolubilityModel::Smith1979Tritium,
                                                            SolubilityModel::Fukada2005,
                                                            SolubilityModel::Fukada2005Refit};

/// Relative difference between two values
Real
relativeError(const Real value, const Real reference)
{
  return std::abs(value - reference) / std::abs(reference);
}

/// Midpoint of the documented temperature range of a model
Real
midTemperature(const ModelMetadata & metadata)
{
  return 0.5 * (metadata.min_temperature + metadata.max_temperature);
}
}

/// The enum option strings must stay in sync with the names used in input files
TEST(LithiumPropertyHelperTest, optionStrings)
{
  EXPECT_EQ(getDiffusivityModelOptions(), "Alire1976 Moriyama1992 Fukada2005");
  EXPECT_EQ(getSolubilityModelOptions(),
            "Veleckis1974 Katsuta1977 Smith1979Hydrogen Smith1979Deuterium Smith1979Tritium "
            "Fukada2005 Fukada2005Refit");
  EXPECT_EQ(getIsotopeOptions(), "H D T");
}

/// The documented temperature (K) and pressure (Pa) ranges and the measured isotopes
TEST(LithiumPropertyHelperTest, modelRanges)
{
  const auto check = [](const ModelMetadata & metadata,
                        const Real min_t,
                        const Real max_t,
                        const bool has_pressure_range,
                        const Real min_p = 0.0,
                        const Real max_p = 0.0)
  {
    EXPECT_DOUBLE_EQ(metadata.min_temperature, min_t);
    EXPECT_DOUBLE_EQ(metadata.max_temperature, max_t);
    EXPECT_EQ(metadata.has_pressure_range, has_pressure_range);
    if (has_pressure_range)
    {
      EXPECT_NEAR(metadata.min_pressure, min_p, 1e-9 * min_p);
      EXPECT_NEAR(metadata.max_pressure, max_p, 1e-9 * max_p);
    }
  };

  check(diffusivityModelData(DiffusivityModel::Alire1976).metadata,
        898.15,
        1178.15,
        true,
        13.0,
        1333.0);
  check(diffusivityModelData(DiffusivityModel::Moriyama1992).metadata, 640.0, 1000.0, false);
  check(diffusivityModelData(DiffusivityModel::Fukada2005).metadata, 773.15, 923.15, false);

  const Real torr = 101325.0 / 760.0;
  check(solubilityModelData(SolubilityModel::Veleckis1974).metadata,
        983.15,
        1176.15,
        true,
        0.5 * torr,
        760.0 * torr);
  check(solubilityModelData(SolubilityModel::Katsuta1977).metadata, 741.15, 909.15, false);
  for (const auto model : {SolubilityModel::Smith1979Hydrogen,
                           SolubilityModel::Smith1979Deuterium,
                           SolubilityModel::Smith1979Tritium})
    check(solubilityModelData(model).metadata, 973.15, 1273.15, true, 0.1 * torr, 760.0 * torr);
  for (const auto model : {SolubilityModel::Fukada2005, SolubilityModel::Fukada2005Refit})
    check(solubilityModelData(model).metadata, 773.15, 923.15, false);

  EXPECT_EQ(diffusivityModelData(DiffusivityModel::Alire1976).isotope, Isotope::H);
  EXPECT_EQ(diffusivityModelData(DiffusivityModel::Moriyama1992).isotope, Isotope::T);
  EXPECT_EQ(diffusivityModelData(DiffusivityModel::Fukada2005).isotope, Isotope::H);
  EXPECT_EQ(solubilityModelData(SolubilityModel::Smith1979Deuterium).isotope, Isotope::D);
  EXPECT_EQ(solubilityModelData(SolubilityModel::Smith1979Tritium).isotope, Isotope::T);
}

/// The diffusivities must reproduce the correlations evaluated in their published form
TEST(LithiumPropertyHelperTest, diffusivityMatchesPaperForm)
{
  const Real R = 8.31446261815324;
  for (const Real temperature : {700.0, 900.0, 1100.0})
  {
    // Alire (1976): D (cm^2/s) = 13 exp(-2.5e4 cal/mol / (R T))
    EXPECT_LT(relativeError(computeDiffusivity(diffusivityModelData(DiffusivityModel::Alire1976),
                                               temperature),
                            13.0e-4 * std::exp(-2.5e4 * 4.184 / (R * temperature))),
              1e-12);
    // Moriyama et al. (1992), Eq. (6): log10 D (cm^2/s) = -8.562 + 1.737 log10 T - 110 / T
    EXPECT_LT(
        relativeError(
            computeDiffusivity(diffusivityModelData(DiffusivityModel::Moriyama1992), temperature),
            1e-4 * std::pow(10.0, -8.562 + 1.737 * std::log10(temperature) - 110.0 / temperature)),
        1e-12);
    // Fukada et al. (2005), Eq. (10): D (m^2/s) = 1.38 exp(-162 kJ/mol / (R T))
    EXPECT_LT(relativeError(computeDiffusivity(diffusivityModelData(DiffusivityModel::Fukada2005),
                                               temperature),
                            1.38 * std::exp(-162.0e3 / (R * temperature))),
              1e-12);
  }
}

/// The Moriyama et al. (1992) fit must reproduce their Table 1 data (0.5 mm capillary) within 40%.
/// Four points agree within the 20% accuracy stated by the authors; the deviations are 38% at 997 K
/// and 27% at 943 K
TEST(LithiumPropertyHelperTest, moriyamaMatchesTable1)
{
  const auto data = diffusivityModelData(DiffusivityModel::Moriyama1992);
  // {temperature (K), D (cm^2/s)}
  const std::vector<std::pair<Real, Real>> table = {{997.0, 2.5e-4},
                                                    {943.0, 4.2e-4},
                                                    {913.0, 2.8e-4},
                                                    {793.0, 2.2e-4},
                                                    {737.0, 2.1e-4},
                                                    {686.0, 1.5e-4}};
  for (const auto & [temperature, d] : table)
    EXPECT_LT(relativeError(computeDiffusivity(data, temperature), d * 1e-4), 0.4);
}

/// The solubilities must reproduce the concentration obtained directly from the published form
TEST(LithiumPropertyHelperTest, solubilityMatchesPaperForm)
{
  const Real R = 8.31446261815324;
  const Real atm = 101325.0;
  const Real torr = atm / 760.0;
  // {model, function returning the atom ratio for a pressure P (Pa) at a temperature T (K)}
  const std::vector<std::pair<SolubilityModel, std::function<Real(Real, Real)>>> forms = {
      // ln K' (atm^-1/2) = -6.498 + 6182 / T, x = K' sqrt(P_atm)
      {SolubilityModel::Veleckis1974,
       [=](Real T, Real P) { return std::exp(-6.498 + 6182.0 / T) * std::sqrt(P / atm); }},
      // log10 K_T (Pa^1/2/(H/Li)) = 4.92 - 2320 / T, sqrt(P) = K_T x
      {SolubilityModel::Katsuta1977,
       [](Real T, Real P) { return std::sqrt(P) / std::pow(10.0, 4.92 - 2320.0 / T); }},
      // ln K_s (torr^1/2/mole fraction) = A - B / T, sqrt(P_torr) = K_s x
      {SolubilityModel::Smith1979Hydrogen,
       [=](Real T, Real P) { return std::sqrt(P / torr) / std::exp(9.842 - 6242.0 / T); }},
      {SolubilityModel::Smith1979Deuterium,
       [=](Real T, Real P) { return std::sqrt(P / torr) / std::exp(9.515 - 5644.0 / T); }},
      {SolubilityModel::Smith1979Tritium,
       [=](Real T, Real P) { return std::sqrt(P / torr) / std::exp(9.226 - 5085.0 / T); }},
      // corrected Eq. (11): x = 4.80e-6 exp(51.4 kJ/mol / (R T)) sqrt(P)
      {SolubilityModel::Fukada2005,
       [=](Real T, Real P) { return 4.80e-6 * std::exp(51.4e3 / (R * T)) * std::sqrt(P); }},
      {SolubilityModel::Fukada2005Refit,
       [=](Real T, Real P) { return 9.175e-6 * std::exp(47.3e3 / (R * T)) * std::sqrt(P); }}};

  for (const auto & [model, atom_ratio] : forms)
  {
    const auto data = solubilityModelData(model);
    for (const Real temperature : {data.metadata.min_temperature,
                                   midTemperature(data.metadata),
                                   data.metadata.max_temperature})
      for (const Real pressure : {1.0, 1.0e2, 1.0e4})
      {
        const Real concentration = computeSolubility(data, temperature) * std::sqrt(pressure);
        const Real expected = lithiumAtomDensity(temperature) * atom_ratio(temperature, pressure);
        EXPECT_LT(relativeError(concentration, expected), 1e-12);
      }
  }
}

/// Independent determinations of the hydrogen solubility must agree with each other: Smith et al.
/// (1979) with Veleckis et al. (1974) over their common range (within 10%), and the corrected
/// Fukada et al. (2005) fit (within 10%) and Katsuta et al. (1977) (within 30%; the difference is
/// 22% at 741 K, 230 K below the range of Smith et al.) with Smith et al. (1979) extrapolated
TEST(LithiumPropertyHelperTest, hydrogenSolubilitiesAgree)
{
  const auto smith = solubilityModelData(SolubilityModel::Smith1979Hydrogen);
  const auto veleckis = solubilityModelData(SolubilityModel::Veleckis1974);
  const auto fukada = solubilityModelData(SolubilityModel::Fukada2005);
  const auto katsuta = solubilityModelData(SolubilityModel::Katsuta1977);
  for (const Real temperature : {983.15, 1080.0, 1176.15})
    EXPECT_LT(relativeError(computeSolubility(smith, temperature),
                            computeSolubility(veleckis, temperature)),
              0.1);
  for (const Real temperature : {773.15, 850.0, 923.15})
    EXPECT_LT(relativeError(computeSolubility(fukada, temperature),
                            computeSolubility(smith, temperature)),
              0.1);
  for (const Real temperature : {741.15, 909.15})
    EXPECT_LT(relativeError(computeSolubility(katsuta, temperature),
                            computeSolubility(smith, temperature)),
              0.3);
}

/// The solubility must decrease with temperature. The Sieverts constants sqrt(P)/N of Smith et al.
/// (1979) increase with the isotope mass, so the solubilities decrease with it: H > D > T
TEST(LithiumPropertyHelperTest, solubilityTrends)
{
  for (const auto model : all_solubility_models)
  {
    const auto data = solubilityModelData(model);
    EXPECT_LT(data.activation_energy, 0.0);
    EXPECT_GT(computeSolubility(data, data.metadata.min_temperature),
              computeSolubility(data, data.metadata.max_temperature));
  }
  for (const Real temperature : {973.15, 1123.15, 1273.15})
  {
    const Real h =
        computeSolubility(solubilityModelData(SolubilityModel::Smith1979Hydrogen), temperature);
    const Real d =
        computeSolubility(solubilityModelData(SolubilityModel::Smith1979Deuterium), temperature);
    const Real t =
        computeSolubility(solubilityModelData(SolubilityModel::Smith1979Tritium), temperature);
    EXPECT_GT(h, d);
    EXPECT_GT(d, t);
  }
}

/// The density must reproduce the APEX correlation and decrease with temperature, and the atom
/// density must scale with the inverse of the molar mass
TEST(LithiumPropertyHelperTest, density)
{
  // Values evaluated by hand from rho = 278.5 - 0.04657 T + 274.6 (1 - T/3500)^0.467
  EXPECT_NEAR(lithiumDensity(500.0), 510.742, 1e-3);
  EXPECT_NEAR(lithiumDensity(800.0), 484.502, 1e-3);
  EXPECT_NEAR(lithiumDensity(1200.0), 448.324, 1e-3);
  EXPECT_GT(lithiumDensity(600.0), lithiumDensity(700.0));

  const Real n_natural = lithiumAtomDensity(800.0);
  EXPECT_LT(relativeError(n_natural, 484.502e3 * 6.02214076e23 / 6.941), 1e-6);
  EXPECT_LT(relativeError(lithiumAtomDensity(800.0, 6.015), n_natural * 6.941 / 6.015), 1e-12);
}

/// The classical isotope scaling must multiply the prefactor by sqrt(m_measured / m_requested)
TEST(LithiumPropertyHelperTest, isotopeScaling)
{
  const auto measured = diffusivityModelData(DiffusivityModel::Moriyama1992);
  const auto scaled =
      diffusivityModelDataForIsotope(DiffusivityModel::Moriyama1992, Isotope::H, true);
  EXPECT_LT(relativeError(scaled.prefactor, measured.prefactor * std::sqrt(3.0)), 1e-12);
  EXPECT_EQ(scaled.isotope, Isotope::H);
  const auto unscaled =
      diffusivityModelDataForIsotope(DiffusivityModel::Moriyama1992, Isotope::H, false);
  EXPECT_DOUBLE_EQ(unscaled.prefactor, measured.prefactor);
  EXPECT_EQ(unscaled.isotope, Isotope::T);
}

/// The isotope mismatch message must be empty for the same isotope, and otherwise name the
/// isotopes, mention the scaling only when it is available, and give the source
TEST(LithiumPropertyHelperTest, isotopeMessage)
{
  const auto metadata = solubilityModelData(SolubilityModel::Smith1979Hydrogen).metadata;
  EXPECT_EQ(isotopeMessage("obj", "Smith1979Hydrogen", Isotope::H, Isotope::H, metadata, false),
            "");
  const auto message =
      isotopeMessage("obj", "Smith1979Hydrogen", Isotope::H, Isotope::T, metadata, false);
  EXPECT_NE(message.find("measured for isotope H but isotope T is requested. Source: Smith et al. "
                         "(1979)"),
            std::string::npos);
  EXPECT_NE(isotopeMessage("obj", "Alire1976", Isotope::H, Isotope::T, metadata, true)
                .find("requested without isotope scaling"),
            std::string::npos);
}

/// The diffusivities and solubilities must be positive and finite inside and outside their ranges
TEST(LithiumPropertyHelperTest, positiveAndFiniteOverTemperatureSweep)
{
  for (Real temperature = 460.0; temperature <= 1500.0; temperature += 40.0)
  {
    for (const auto model : all_diffusivity_models)
    {
      const Real d = computeDiffusivity(diffusivityModelData(model), temperature);
      EXPECT_TRUE(std::isfinite(d));
      EXPECT_GT(d, 0.0);
    }
    for (const auto model : all_solubility_models)
    {
      const Real s = computeSolubility(solubilityModelData(model), temperature);
      EXPECT_TRUE(std::isfinite(s));
      EXPECT_GT(s, 0.0);
    }
  }
}

/// AD derivatives must equal the analytic derivatives, including the temperature exponent of the
/// Moriyama et al. (1992) diffusivity and the temperature dependence of the lithium atom density
TEST(LithiumPropertyHelperTest, adDerivativeMatchesAnalytic)
{
  const Real temperature = 900.0;

  for (const auto model : all_diffusivity_models)
  {
    const auto data = diffusivityModelData(model);
    ADReal t = temperature;
    Moose::derivInsert(t.derivatives(), 0, 1.0);

    const auto d = computeDiffusivity(data, t);
    // D = D_0 T^n exp(-Ea / (R T)), so dD/dT = D (n / T + Ea / (R T^2))
    const Real expected =
        MetaPhysicL::raw_value(d) *
        (data.temperature_exponent / temperature +
         data.activation_energy / (ideal_gas_constant * temperature * temperature));
    EXPECT_LT(relativeError(d.derivatives()[0], expected), 1e-12);
  }

  for (const auto model : all_solubility_models)
  {
    const auto data = solubilityModelData(model);
    ADReal t = temperature;
    Moose::derivInsert(t.derivatives(), 0, 1.0);

    const auto s = computeSolubility(data, t);
    // K = N_Li(T) X_0 exp(-Ea / (R T)), so dK/dT = K (Ea / (R T^2) + d ln(rho) / dT) with
    // d rho / dT = -0.04657 - 274.6 * 0.467 / 3500 * (1 - T / 3500)^(0.467 - 1)
    const Real drho_dT =
        -density_linear - density_critical_coefficient * density_critical_exponent /
                              density_critical_temperature *
                              std::pow(1.0 - temperature / density_critical_temperature,
                                       density_critical_exponent - 1.0);
    const Real expected =
        MetaPhysicL::raw_value(s) *
        (data.activation_energy / (ideal_gas_constant * temperature * temperature) +
         drho_dT / lithiumDensity(temperature));
    EXPECT_LT(relativeError(s.derivatives()[0], expected), 1e-12);
  }
}
