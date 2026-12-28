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
#include "TMAP8PhysicalConstants.h"

#include <cmath>
#include <string>
#include <tuple>
#include <utility>

/**
 * Shared data and helper functions for the liquid lithium transport property materials
 * (TritiumDiffusivityLithium and TritiumSolubilityLithium).
 *
 * Each literature model is described by a plain data struct holding its correlation coefficients,
 * the hydrogen isotope it was measured for, and its documented validity range.
 *
 * The coefficients are stored in the units g/mol (molar mass), kg/m$^3$ (density), m$^2$/s, J/mol,
 * K, Pa and atoms m$^{-3}$ Pa$^{-1/2}$, after the conversions documented with each model.
 */
namespace LithiumPropertyHelper
{
/// Ideal gas constant, from TMAP8PhysicalConstants
const Real ideal_gas_constant = PhysicalConstants::ideal_gas_constant;
/// Avogadro number (1/mol), from TMAP8PhysicalConstants
const Real avogadro_number = PhysicalConstants::avogadro_number;

/// Conversion from torr (mm of mercury) to Pa, from TMAP8PhysicalConstants
const Real torr_to_Pa = PhysicalConstants::torr_to_Pa;

/// Conversion from the cm$^2$/s of the literature diffusivities to m$^2$/s
const Real cm2_to_m2 = 1.0e-4;

/// Default molar mass of natural lithium (g/mol), the default of the 'lithium_molar_mass'
/// parameter
const Real default_lithium_molar_mass = 6.941;

/// Conversion from the kg of the density correlation to the g of the molar mass (g/kg)
const Real g_per_kg = 1000.0;

/**
 * Density of liquid natural lithium recommended in the APEX database (Sze et al., 1999), from Ohse
 * (1985): rho = 278.5 - 0.04657 T + 274.6 (1 - T / 3500)^0.467, in kg/m^3, for 455-1500 K.
 */
/// Constant term of the density correlation (kg/m^3)
const Real density_constant = 278.5;
/// Linear coefficient of the density correlation (kg/m^3/K)
const Real density_linear = 0.04657;
/// Coefficient of the critical-point term of the density correlation (kg/m^3)
const Real density_critical_coefficient = 274.6;
/// Critical temperature of the density correlation (K)
const Real density_critical_temperature = 3500.0;
/// Exponent of the critical-point term of the density correlation (-)
const Real density_critical_exponent = 0.467;
/// Documented temperature range of the density correlation (K)
const Real density_min_temperature = 455.0;
const Real density_max_temperature = 1500.0;

/**
 * Mass density of liquid lithium (kg/m^3), APEX database correlation (see above). It is not
 * clipped outside its documented range, 455-1500 K.
 * @param temperature the temperature (K); may be a regular or AD type
 */
template <typename T>
inline T
lithiumDensity(const T & temperature)
{
  using std::pow;
  return density_constant - density_linear * temperature +
         density_critical_coefficient *
             pow(1.0 - temperature / density_critical_temperature, density_critical_exponent);
}

/**
 * Number density of lithium atoms, N_Li = rho N_A / M (atoms/m^3), with rho from lithiumDensity()
 * converted to g/m^3.
 * @param temperature the temperature (K); may be a regular or AD type
 * @param lithium_molar_mass the molar mass of lithium (g/mol)
 */
template <typename T>
inline T
lithiumAtomDensity(const T & temperature,
                   const Real lithium_molar_mass = default_lithium_molar_mass)
{
  return lithiumDensity(temperature) * g_per_kg * avogadro_number / lithium_molar_mass;
}

/// Hydrogen isotope diffusivity models available for liquid lithium
CreateMooseEnumClass(DiffusivityModel, Alire1976, Moriyama1992, Fukada2005);

/// Hydrogen isotope solubility models available for liquid lithium
CreateMooseEnumClass(SolubilityModel,
                     Veleckis1974,
                     Katsuta1977,
                     Smith1979Hydrogen,
                     Smith1979Deuterium,
                     Smith1979Tritium,
                     Fukada2005,
                     Fukada2005Refit);

/// Hydrogen isotopes, ordered by increasing mass
CreateMooseEnumClass(Isotope, H, D, T);

/// Documented validity range and provenance shared by all models
using ModelValidity::ModelMetadata;

/**
 * Add the documented pressure range to the metadata of a model.
 * @param metadata the metadata of the model
 * @param min_pressure lower bound of the documented pressure range (Pa)
 * @param max_pressure upper bound of the documented pressure range (Pa)
 */
inline ModelMetadata
withPressureRange(ModelMetadata metadata, const Real min_pressure, const Real max_pressure)
{
  metadata.min_pressure = min_pressure;
  metadata.max_pressure = max_pressure;
  metadata.has_pressure_range = true;
  return metadata;
}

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
 * sqrt(m_measured / m_requested).
 * @param measured the isotope the correlation was measured for
 * @param requested the isotope the diffusivity is requested for
 */
inline Real
isotopeScalingFactor(const Isotope measured, const Isotope requested)
{
  return std::sqrt(isotopeMassNumber(measured) / isotopeMassNumber(requested));
}

/**
 * Build the message describing a model used for another isotope than the one it was measured for.
 * @param object_name name of the material object
 * @param model_name name of the selected model
 * @param measured the isotope the correlation was measured for
 * @param requested the isotope requested by the user
 * @param metadata the model metadata
 * @param scaling_available whether the class offers isotope scaling (diffusivity only)
 * @return the message, or an empty string if the isotopes are the same
 */
inline std::string
isotopeMessage(const std::string & object_name,
               const std::string & model_name,
               const Isotope measured,
               const Isotope requested,
               const ModelMetadata & metadata,
               const bool scaling_available)
{
  if (measured == requested)
    return "";

  return "In " + object_name + ": model '" + model_name +
         "' is being used outside its documented validity range because it was measured for "
         "isotope " +
         isotopeName(measured) + " but isotope " + isotopeName(requested) + " is requested" +
         (scaling_available ? " without isotope scaling" : "") + ". Source: " + metadata.citation +
         ". " + metadata.validity_note;
}

/**
 * Diffusivity model D = prefactor T^temperature_exponent exp(-activation_energy / (R T)). The
 * temperature exponent is zero for an Arrhenius correlation.
 */
struct DiffusivityModelData
{
  /// Citation, validity range and notes
  ModelMetadata metadata;
  /// Pre-exponential factor D_0 (m$^2$/s/K$^n$)
  Real prefactor;
  /// Activation energy E_a (J/mol)
  Real activation_energy;
  /// Hydrogen isotope the correlation was measured for
  Isotope isotope;
  /// Exponent n of the temperature in the pre-exponential term (-)
  Real temperature_exponent = 0.0;
};

/**
 * Look up the coefficients and validity range of a diffusivity model, as published.
 * @param model the diffusivity model
 * @return the model data
 */
inline DiffusivityModelData
diffusivityModelData(const DiffusivityModel model)
{
  switch (model)
  {
    case DiffusivityModel::Alire1976:
      // Alire (1976), abstract and Section D: D (cm^2/s) = 13 exp(-2.5e4 (cal/mol) / (R T)) for
      // H2 in liquid Li contained in Nb and Nb/1%Zr, 625-905 C and 13-1333 Pa.
      return {withPressureRange({"Alire (1976)",
                                 625.0 + 273.15,
                                 905.0 + 273.15,
                                 "Hydrogen, absorption into liquid Li in Nb and Nb/1%Zr "
                                 "containers, finite-cylinder diffusion model."},
                                13.0,
                                1333.0),
              13.0 * cm2_to_m2,
              2.5e4 * PhysicalConstants::cal_to_J,
              Isotope::H};

    case DiffusivityModel::Moriyama1992:
      // Moriyama et al. (1992), Eq. (6): log10 D (cm^2/s) = -8.562 + 1.737 log10 T - 110 / T,
      // a Stokes-Einstein fit of the 0.5 mm capillary tritium data at 686-997 K (abstract: 640-1000
      // K) using the viscosity of Shpil'rain et al. Rewritten as D = D_0 T^1.737 exp(-E_a / (R T))
      // with D_0 = 10^-8.562 cm^2/s/K^1.737 and E_a = 110 R ln(10). The review of Moriyama et al.
      // (1995) quotes the same fit in m^2/s (-12.562).
      return {{"Moriyama et al. (1992)",
               640.0,
               1000.0,
               "Tritium, capillary method with neutron-irradiated Li. Stokes-Einstein fit "
               "(log10 D = -8.562 + 1.737 log10 T - 110/T, D in cm^2/s); not Arrhenius."},
              std::pow(10.0, -8.562) * cm2_to_m2,
              110.0 * std::log(10.0) * ideal_gas_constant,
              Isotope::T,
              1.737};

    case DiffusivityModel::Fukada2005:
      // Fukada et al. (2005), Eq. (10): D = 1.38 exp(-162 kJ/mol / (R T)) m^2/s, 500-650 C. The
      // sign of the exponent is missing in the abstract but present in Eq. (10) and in the
      // conclusions.
      // No pressure range: the upstream gas was 100 or 1000 vppm H2 in Ar, but the total pressure
      // is not reported.
      return {{"Fukada et al. (2005)",
               500.0 + 273.15,
               650.0 + 273.15,
               "Hydrogen, capillary permeation method with 100 or 1000 vppm H2 in Ar upstream."},
              1.38,
              162.0e3,
              Isotope::H};
  }
  mooseError("Unsupported lithium diffusivity model.");
}

/**
 * Look up the diffusivity model data for a requested isotope. With isotope scaling the prefactor
 * is multiplied by the classical scaling factor, sqrt(m_measured / m_requested).
 * @param model the diffusivity model
 * @param requested the requested isotope
 * @param isotope_scaling whether to scale the prefactor to the requested isotope
 * @return the model data, with the isotope set to the requested one if it was scaled
 */
inline DiffusivityModelData
diffusivityModelDataForIsotope(const DiffusivityModel model,
                               const Isotope requested,
                               const bool isotope_scaling)
{
  auto data = diffusivityModelData(model);
  if (isotope_scaling)
  {
    data.prefactor *= isotopeScalingFactor(data.isotope, requested);
    data.isotope = requested;
  }
  return data;
}

/**
 * Compute the diffusivity D = D_0 T^n exp(-E_a / (R T)).
 * @param data the model data
 * @param temperature the temperature (K); may be a regular or AD type
 */
template <typename T>
inline T
computeDiffusivity(const DiffusivityModelData & data, const T & temperature)
{
  using std::exp;
  using std::pow;
  T value = data.prefactor * exp(-data.activation_energy / (ideal_gas_constant * temperature));
  if (data.temperature_exponent != 0.0)
    value *= pow(temperature, data.temperature_exponent);
  return value;
}

/**
 * Sieverts solubility model in the form used by TMAP8: K_s = N_Li(T) X_0 exp(-E_a / (R T)), such
 * that C = K_s sqrt(P) with C in atoms/m^3 and P in Pa. X_0 is the pre-exponential factor of the
 * atom ratio (H/Li) per Pa^1/2, and E_a is negative because the solubility in lithium decreases
 * with temperature.
 */
struct SolubilityModelData
{
  /// Citation, validity range and notes
  ModelMetadata metadata;
  /// Pre-exponential factor X_0 of the atom ratio (Pa$^{-1/2}$)
  Real prefactor;
  /// Activation energy E_a (J/mol), negative because the solubility decreases with temperature
  Real activation_energy;
  /// Hydrogen isotope the correlation was measured for
  Isotope isotope;
};

/**
 * Convert a published fit ln(K) = a + b / T of the inverse Sieverts constant K = sqrt(P) / x, with
 * P in the given unit and x the atom ratio or mole fraction, to the prefactor X_0 (Pa^-1/2) and
 * activation energy E_a (J/mol) of x = X_0 exp(-E_a / (R T)) sqrt(P[Pa]):
 *   X_0 = exp(-a) / sqrt(pressure_unit_to_Pa),   E_a = b R.
 * @param a constant term of the natural-log fit (-)
 * @param b coefficient of the inverse temperature in the natural-log fit (K)
 * @param pressure_unit_to_Pa conversion from the pressure unit of the fit to Pa
 * @return {X_0, E_a}
 */
inline std::pair<Real, Real>
convertInverseSievertsFit(const Real a, const Real b, const Real pressure_unit_to_Pa)
{
  return {std::exp(-a) / std::sqrt(pressure_unit_to_Pa), b * ideal_gas_constant};
}

/**
 * Look up the coefficients and validity range of a solubility model, converted to the form of
 * SolubilityModelData.
 * @param model the solubility model
 * @return the model data
 */
inline SolubilityModelData
solubilityModelData(const SolubilityModel model)
{
  // Pressure range of Smith et al. (1979), 0.1-760 torr
  const Real smith_min_pressure = 0.1 * torr_to_Pa;
  const Real smith_max_pressure = 760.0 * torr_to_Pa;
  const auto smith = [&](const std::string & isotope_name, const Real a, const Real b)
  {
    // Smith et al. (1979), Eqs. (3)-(5): ln K_s (torr^1/2 / mole fraction) = a - b / T
    const auto [prefactor, activation_energy] = convertInverseSievertsFit(a, -b, torr_to_Pa);
    return std::make_tuple(withPressureRange({"Smith et al. (1979)",
                                              700.0 + 273.15,
                                              1000.0 + 273.15,
                                              isotope_name + " in the Sieverts region (mole "
                                                             "fraction of LiQ below 0.1)."},
                                             smith_min_pressure,
                                             smith_max_pressure),
                           prefactor,
                           activation_energy);
  };

  switch (model)
  {
    case SolubilityModel::Veleckis1974:
    {
      // Veleckis et al. (1974), Eq. (24): ln K' (atm^-1/2) = -6.498 + 6182 / T, with
      // K' = N_LiH / sqrt(P_atm) in the dilute-solution limit, 710-903 C and 0.5-760 torr.
      // K' is the solubility itself, i.e. the inverse of a Sieverts constant sqrt(P)/x.
      const auto [prefactor, activation_energy] =
          convertInverseSievertsFit(6.498, -6182.0, PhysicalConstants::atm_to_Pa);
      return {withPressureRange({"Veleckis et al. (1974)",
                                 710.0 + 273.15,
                                 903.0 + 273.15,
                                 "Hydrogen, dilute-solution limit of the Li-LiH isotherms."},
                                0.5 * torr_to_Pa,
                                760.0 * torr_to_Pa),
              prefactor,
              activation_energy,
              Isotope::H};
    }

    case SolubilityModel::Katsuta1977:
    {
      // Katsuta et al. (1977), Eq. (4): log10 K_T (Pa^1/2 / (H/Li)) = 4.92 - 2.32e3 / T, from the
      // isotherms of Fig. 3 at 468-636 C. Converted from log10 to ln.
      const auto [prefactor, activation_energy] =
          convertInverseSievertsFit(4.92 * std::log(10.0), -2.32e3 * std::log(10.0), 1.0);
      return {{"Katsuta et al. (1977)",
               468.0 + 273.15,
               636.0 + 273.15,
               "Hydrogen, dilute solutions in liquid Li equilibrated through a Nb membrane."},
              prefactor,
              activation_energy,
              Isotope::H};
    }

    case SolubilityModel::Smith1979Hydrogen:
    {
      const auto [metadata, prefactor, activation_energy] = smith("Hydrogen", 9.842, 6242.0);
      return {metadata, prefactor, activation_energy, Isotope::H};
    }

    case SolubilityModel::Smith1979Deuterium:
    {
      const auto [metadata, prefactor, activation_energy] = smith("Deuterium", 9.515, 5644.0);
      return {metadata, prefactor, activation_energy, Isotope::D};
    }

    case SolubilityModel::Smith1979Tritium:
    {
      const auto [metadata, prefactor, activation_energy] = smith("Tritium", 9.226, 5085.0);
      return {metadata, prefactor, activation_energy, Isotope::T};
    }

    case SolubilityModel::Fukada2005:
      // Fukada et al. (2005), Eq. (11) and Fig. 5, as corrected: K = 4.80e-6 exp(51.4 kJ/mol /
      // (R T)) (H/Li) Pa^-1/2. As printed, K = 0.480 exp(-51.4 / (R T)), which lies about 50 times
      // below the data of Fig. 5 at 800 K and increases with temperature, whereas the
      // data and the plotted line decrease with temperature. The prefactor 4.80e-6 and the
      // positive exponent reproduce the data of Fig. 5 and agree with Veleckis et al. (1974).
      return {{"Fukada et al. (2005), corrected",
               500.0 + 273.15,
               650.0 + 273.15,
               "Hydrogen, capillary permeation method. Eq. (11) as printed is "
               "inconsistent with Fig. 5; the corrected form 4.80e-6 exp(+51.4 "
               "kJ/mol/RT) is used."},
              4.80e-6,
              -51.4e3,
              Isotope::H};

    case SolubilityModel::Fukada2005Refit:
      // Least-squares fit of ln K against 1/T to the five digitized data points of Fig. 5 of
      // Fukada et al. (2005), provided for TMAP8: K = 9.175e-6 exp(47.3 kJ/mol / (R T))
      // (H/Li) Pa^-1/2. The corrected Eq. (11) above is within 1.4% of Veleckis et al. (1974).
      return {{"Fukada et al. (2005), data of Fig. 5 refitted in TMAP8",
               500.0 + 273.15,
               650.0 + 273.15,
               "Hydrogen, Arrhenius refit of the five digitized data points of "
               "Fig. 5."},
              9.175e-6,
              -47.3e3,
              Isotope::H};
  }
  mooseError("Unsupported lithium solubility model.");
}

/**
 * Compute the Sieverts solubility K_s = N_Li(T) X_0 exp(-E_a / (R T)) (atoms m^-3 Pa^-1/2), such
 * that C = K_s sqrt(P) with C in atoms/m^3 and P in Pa. The atom ratio H/Li (equal to the mole
 * fraction of LiQ in the Li-LiQ pseudo-binary) is converted to a concentration with the number
 * density of all lithium atoms, assuming that the dissolved hydrogen does not change the molar
 * volume of lithium.
 * @param data the model data
 * @param temperature the temperature (K); may be a regular or AD type
 * @param lithium_molar_mass the molar mass of lithium (g/mol)
 */
template <typename T>
inline T
computeSolubility(const SolubilityModelData & data,
                  const T & temperature,
                  const Real lithium_molar_mass = default_lithium_molar_mass)
{
  using std::exp;
  return lithiumAtomDensity(temperature, lithium_molar_mass) * data.prefactor *
         exp(-data.activation_energy / (ideal_gas_constant * temperature));
}
} // namespace LithiumPropertyHelper
