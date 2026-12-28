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

/**
 * Shared data and helper functions for the FLiBe (2LiF-BeF$_2$) transport property materials
 * (TritiumDiffusivityFLiBe and TritiumSolubilityFLiBe).
 *
 * The correlations are not unit-agnostic: they assume SI units. The temperature is in K, the
 * diffusivity in m$^2$/s, the activation energies in J/mol, and the Henry's law solubility in
 * molecules m$^{-3}$ Pa$^{-1}$. Molecules are H$_2$, D$_2$ or T$_2$, not atoms.
 */
namespace FLiBePropertyHelper
{
/// Ideal gas constant, from TMAP8PhysicalConstants
const Real ideal_gas_constant = PhysicalConstants::ideal_gas_constant;
/// Avogadro number (1/mol), from TMAP8PhysicalConstants
const Real avogadro_number = PhysicalConstants::avogadro_number;

/**
 * Values of the combined H$_2$/D$_2$ Ostwald coefficient correlation of Malinauskas and Richardson
 * (1974) at the two ends of its temperature range, as tabulated by Lunn et al. (2026). The Ostwald
 * coefficient is the ratio of the gas concentration in the salt to that in the gas phase.
 */
/// Lower temperature (K)
const Real malinauskas_min_temperature = 773.0;
/// Upper temperature (K)
const Real malinauskas_max_temperature = 973.0;
/// Ostwald coefficient at the lower temperature (-)
const Real malinauskas_min_ostwald = 1.36e-3;
/// Ostwald coefficient at the upper temperature (-)
const Real malinauskas_max_ostwald = 4.39e-3;

/// Hydrogen isotope diffusivity models available for FLiBe
CreateMooseEnumClass(DiffusivityModel, Calderoni2008, Nakamura2015);

/// Hydrogen isotope Henry's law solubility models available for FLiBe
CreateMooseEnumClass(SolubilityModel, Malinauskas1974, Nakamura2015);

/// Documented validity range and provenance shared by all models
using ModelValidity::ModelMetadata;

/// Arrhenius diffusivity model: D = prefactor * exp(-activation_energy / (R T))
struct DiffusivityModelData
{
  /// Citation, validity range and notes, including the isotope measured
  ModelMetadata metadata;
  /// Pre-exponential factor D_0 (m$^2$/s)
  Real prefactor;
  /// Activation energy E_a (J/mol)
  Real activation_energy;
};

/**
 * Henry's law solubility model, C = K_H P with C in molecules/m^3 and P in Pa. The published
 * quantity Q = prefactor * exp(-activation_energy / (R T)) is either K_H in mol/m^3/Pa or the
 * dimensionless Ostwald coefficient K_c, for which K_H = K_c / (R T) in mol/m^3/Pa.
 */
struct SolubilityModelData
{
  /// Citation, validity range and notes, including the isotope and the measurement basis
  ModelMetadata metadata;
  /// Pre-exponential factor of the published quantity (mol/m$^3$/Pa, or - if is_ostwald)
  Real prefactor;
  /// Activation energy E_a of the published quantity (J/mol)
  Real activation_energy;
  /// Whether the published quantity is an Ostwald coefficient
  bool is_ostwald;
};

/**
 * Look up the coefficients and validity range of a diffusivity model.
 * @param model the diffusivity model
 * @return the model data
 */
inline DiffusivityModelData
diffusivityModelData(const DiffusivityModel model)
{
  // No default case: the compiler warns if a model is added to the enum without data
  switch (model)
  {
    case DiffusivityModel::Calderoni2008:
      return {{"Calderoni et al. (2008)",
               550.0 + 273.15,
               700.0 + 273.15,
               "Isotope: T. Basis: permeation transient, T$_2$ supplied through a nickel membrane, "
               "H$_2$ in the sweep gas."},
              9.3e-7,
              42154.0};

    case DiffusivityModel::Nakamura2015:
      return {{"Nakamura et al. (2015)",
               500.0 + 273.15,
               600.0 + 273.15,
               "Isotope: H. Basis: permeation transient, H$_2$ supplied through a Monel tube."},
              2.09e-8,
              25.2e3};
  }
  mooseError("Unsupported FLiBe diffusivity model.");
}

/**
 * Look up the coefficients and validity range of a solubility model.
 * @param model the solubility model
 * @return the model data
 */
inline SolubilityModelData
solubilityModelData(const SolubilityModel model)
{
  switch (model)
  {
    case SolubilityModel::Malinauskas1974:
    {
      // Arrhenius line through the two tabulated values of the published correlation. It gives
      // 2.61e-3 at 873 K, where the table gives 2.60e-3.
      const Real activation_energy =
          ideal_gas_constant * std::log(malinauskas_max_ostwald / malinauskas_min_ostwald) /
          (1.0 / malinauskas_min_temperature - 1.0 / malinauskas_max_temperature);
      const Real prefactor =
          malinauskas_min_ostwald *
          std::exp(activation_energy / (ideal_gas_constant * malinauskas_min_temperature));
      return {{"Malinauskas and Richardson (1974)",
               malinauskas_min_temperature,
               malinauskas_max_temperature,
               "Isotope: H and D, combined correlation. Basis: direct gas uptake (saturation and "
               "stripping)."},
              prefactor,
              activation_energy,
              /*is_ostwald=*/true};
    }

    case SolubilityModel::Nakamura2015:
      return {{"Nakamura et al. (2015)",
               500.0 + 273.15,
               600.0 + 273.15,
               "Isotope: H. Basis: derived from permeation, as the ratio of permeability to "
               "diffusivity."},
              6.57e2,
              104.8e3,
              /*is_ostwald=*/false};
  }
  mooseError("Unsupported FLiBe solubility model.");
}

/**
 * Compute the diffusivity D = D_0 exp(-E_a / (R T)).
 * @param data the model data
 * @param temperature the temperature (K); may be a regular or AD type
 */
template <typename T>
inline T
computeDiffusivity(const DiffusivityModelData & data, const T & temperature)
{
  using std::exp;
  return data.prefactor * exp(-data.activation_energy / (ideal_gas_constant * temperature));
}

/**
 * Compute the Henry's law solubility K_H (molecules/m^3/Pa), such that C = K_H P.
 * @param data the model data
 * @param temperature the temperature (K); may be a regular or AD type
 */
template <typename T>
inline T
computeSolubility(const SolubilityModelData & data, const T & temperature)
{
  using std::exp;
  T value = avogadro_number * data.prefactor *
            exp(-data.activation_energy / (ideal_gas_constant * temperature));
  if (data.is_ostwald)
    value /= ideal_gas_constant * temperature;
  return value;
}
}
