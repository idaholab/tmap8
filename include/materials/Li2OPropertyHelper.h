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
#include "CeramicDiffusivityHelper.h"
#include "ModelValidity.h"
#include "TMAP8PhysicalConstants.h"

#include <cmath>

/**
 * Shared data and helper functions for the Li$_2$O transport property materials
 * (TritiumDiffusivityLi2O and TritiumSolubilityLi2O).
 *
 * Each literature model is described by a plain data struct holding its correlation coefficients
 * and documented validity range. The diffusivity models use the CeramicDiffusivity data structure
 * shared with the other lithium ceramics, which also records the hydrogen isotope each correlation
 * was measured for and what kind of diffusivity it is.
 *
 * The correlations are not unit-agnostic: they assume SI units. The temperature is in K, the
 * diffusivity in m$^2$/s, the activation energies in J/mol, and the solubility in
 * atoms m$^{-3}$ Pa$^{-1/2}$ (the ideal gas constant is taken in J/mol/K). The literature
 * coefficients are stored in the units of the source or, where stated, converted to these units.
 */
namespace Li2OPropertyHelper
{
/// Ideal gas constant, from TMAP8PhysicalConstants
const Real ideal_gas_constant = PhysicalConstants::ideal_gas_constant;

/**
 * Lattice parameter of anti-fluorite Li$_2$O, a_0(T) = a_0_intercept + a_0_slope T, from a
 * weighted linear least-squares fit to Table I of Farley et al., J. Phys.: Condens. Matter 3, 4761
 * (1991) (293-1603 K, neutron diffraction and earlier data, weighted by the quoted errors).
 */
/// Intercept of the linear lattice parameter fit (m)
const Real li2o_lattice_parameter_intercept = 4.55224e-10;
/// Slope of the linear lattice parameter fit (m/K)
const Real li2o_lattice_parameter_slope = 1.69514e-14;

/// Atoms per Li$_2$O unit cell: 4 formula units (Li$_2$O) of 3 atoms each (-)
const Real li2o_atoms_per_unit_cell = 12.0;

/**
 * Number density of all lattice atoms (Li and O) in Li$_2$O, N_at = 12 / a_0(T)^3 (atoms/m^3). This
 * is the density relative to which O'Hira et al. (1989) define the atom fraction X. It decreases
 * with temperature because of the thermal expansion of Li$_2$O.
 * @param temperature the temperature (K); may be a regular or AD type
 */
template <typename T>
inline T
li2oAtomDensity(const T & temperature)
{
  const T lattice_parameter =
      li2o_lattice_parameter_intercept + li2o_lattice_parameter_slope * temperature;
  return li2o_atoms_per_unit_cell / (lattice_parameter * lattice_parameter * lattice_parameter);
}

/// Hydrogen isotope diffusivity models available for Li$_2$O
CreateMooseEnumClass(DiffusivityModel,
                     Ohira1989,
                     Tanifuji1987,
                     Kurasawa1991,
                     Terai1988Grain,
                     Terai1988GrainBoundary,
                     Bruning1982,
                     Billone1992,
                     Kudo1985Fluence5e15,
                     Kudo1985Fluence8e16,
                     Kudo1985Fluence9e17,
                     Kudo1985Pellet,
                     Katsuta1983Hydrogen,
                     Katsuta1983Deuterium);

/// Hydrogen isotope solubility models available for Li$_2$O
CreateMooseEnumClass(SolubilityModel, Ohira1989Tritium, Ohira1989Hydrogen);

/// Documented validity range and provenance shared by all models
using ModelValidity::ModelMetadata;

/// Conversion factor from cm$^2$/s to m$^2$/s, shared with the other ceramics
using CeramicDiffusivity::cm2_to_m2;

/// Diffusivity data structure and helper functions shared by the ceramic diffusivity materials
using CeramicDiffusivity::computeDiffusivity;
using CeramicDiffusivity::DiffusivityKind;
using CeramicDiffusivity::diffusivityKindName;
using CeramicDiffusivity::DiffusivityModelData;
using CeramicDiffusivity::Isotope;

/**
 * Solubility fit as published by O'Hira et al. (1989): log10(K) = a / T + b, with T in K and
 * K = sqrt(P) / X the Sieverts' constant, where P is the gas pressure in atm and X the atom
 * fraction of hydrogen isotope in the solid, X = n_H / (n_Li + n_O + n_H).
 */
struct SolubilityFit
{
  /// Citation, validity range and notes
  ModelMetadata metadata;
  /// Coefficient of the inverse temperature in the published fit (K)
  Real a;
  /// Constant term of the published fit (-)
  Real b;
};

/**
 * Sieverts' solubility in the form used by TMAP8, C = K_s sqrt(P) with
 * K_s = N_at(T) X_0 exp(-E_a / (R T)), C in atoms/m^3, P in Pa and K_s in atoms m^-3 Pa^-1/2,
 * derived from a published fit by convertSolubilityFit().
 */
struct SolubilityModelData
{
  /// Citation, validity range and notes
  ModelMetadata metadata;
  /// Coefficient a of the published fit, log10(K) = a / T + b (K)
  Real a;
  /// Constant b of the published fit, log10(K) = a / T + b (-)
  Real b;
  /// Pre-exponential factor X_0 of the atom fraction (Pa^-1/2)
  Real prefactor;
  /// Activation energy E_a (J/mol)
  Real activation_energy;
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
    case DiffusivityModel::Ohira1989:
      return {{"O'Hira et al. (1989)",
               600.0,
               711.0,
               "Unirradiated single-crystal Li$_2$O equilibrated with reduced tritium gas."},
              1.2e-11,
              45.1e3,
              Isotope::T,
              DiffusivityKind::bulk};

    case DiffusivityModel::Tanifuji1987:
      return {{"Tanifuji et al. (1987)",
               573.0,
               950.0,
               "Neutron-irradiated single-crystal Li$_2$O particles analyzed with a spherical "
               "diffusion model."},
              1.16e-5,
              101.0e3,
              Isotope::T,
              DiffusivityKind::bulk};

    case DiffusivityModel::Kurasawa1991:
      return {{"Kurasawa and Watanabe (1991)",
               450.0 + 273.15,
               820.0 + 273.15,
               "In-situ release interpretation for single-crystal Li$_2$O under sweep-gas "
               "chemistry effects. Close to the independent Bruning1982 correlation (same "
               "activation energy, prefactor about 1.3 times smaller)."},
              2.0e-7,
              81.7e3,
              Isotope::T,
              DiffusivityKind::effective};

    case DiffusivityModel::Terai1988Grain:
      return {{"Terai et al. (1988/1989)",
               360.0 + 273.15,
               600.0 + 273.15,
               "Polycrystalline Li$_2$O grain diffusivity from TTTEx analysis."},
              1.27e-9,
              54.9e3,
              Isotope::T,
              DiffusivityKind::bulk};

    case DiffusivityModel::Terai1988GrainBoundary:
      return {{"Terai et al. (1988/1989)",
               360.0 + 273.15,
               600.0 + 273.15,
               "Polycrystalline Li$_2$O grain-boundary diffusivity from TTTEx analysis."},
              1.61e-2,
              95.1e3,
              Isotope::T,
              DiffusivityKind::grain_boundary};

    case DiffusivityModel::Bruning1982:
      // Eq. (4): ln(D) = (-5.93 +/- 0.5) - (9.83 +/- 0.5) x 10^3 / T, with D in cm^2/s and T in K,
      // for 850 K < T < 1150 K. Hence D_0 = exp(-5.93) cm^2/s and E_a = 9.83e3 K * R.
      return {{"Bruning, Guggi and Ihle (1982)",
               850.0,
               1150.0,
               "Tritium diffusivity in neutron-irradiated single-crystal Li$_2$O spheres (0.8-2.5 "
               "mm radius, floating-zone grown), from isothermal release into dry helium analyzed "
               "with a spherical diffusion model with the sphere radius. For single crystals the "
               "bulk and effective diffusivities are the same. Independent of, but close to, "
               "Kurasawa1991 (same activation energy, prefactor about 1.3 times larger)."},
              std::exp(-5.93) * cm2_to_m2,
              9.83e3 * ideal_gas_constant,
              Isotope::T,
              DiffusivityKind::bulk};

    case DiffusivityModel::Billone1992:
      // Eq. (1): D = 4.03e-2 exp(-95.1 kJ/mol / (R T)) cm^2/s, the TIARA best fit of the
      // single-crystal data, in good agreement with them over 300-900 C.
      return {{"Billone, Attaya and Kopasz (1992)",
               300.0 + 273.15,
               900.0 + 273.15,
               "Best fit to the single-crystal lattice diffusivities of Guggi et al., Tanifuji et "
               "al. and Quanci, used in the TIARA code. Irradiation lowers the apparent "
               "diffusivity."},
              4.03e-2 * cm2_to_m2,
              95.1e3,
              Isotope::T,
              DiffusivityKind::bulk};

    // Kudo and Okuno (1985), table 3: D = D_0 exp(-Q / (R T)) cm^2/s for T+ diffusion in
    // neutron-irradiated Li2O, from isothermal HTO release under vacuum. The temperature ranges
    // are the data on the solid lines of fig. 2, rounded outward to 10 K; the authors apply the
    // diffusion analysis only above 570 K, where LiOT decomposition is no longer rate-limiting.
    // Fig. 2 symbols: open circles 5.4e15 cm^-2 powder (line 1), triangles 8.1e16 (line 2),
    // squares 8.9e17 (line 3) and filled circles the pellet (line 4).
    case DiffusivityModel::Kudo1985Fluence5e15:
      // log10(D_0) = -4.4 +/- 0.6, Q = 71.6 +/- 6.7 kJ/mol; data from 582 to 668 K
      return {{"Kudo and Okuno (1985)",
               580.0,
               670.0,
               "Tritium (T+) diffusivity in Li$_2$O crystal powder (about 10 micrometer particles) "
               "irradiated to 5.4e15 neutrons/cm$^2$ at about 320 K, from isothermal HTO release "
               "under vacuum analyzed with a spherical diffusion model with the particle radius."},
              std::pow(10.0, -4.4) * cm2_to_m2,
              71.6e3,
              Isotope::T,
              DiffusivityKind::bulk};

    case DiffusivityModel::Kudo1985Fluence8e16:
      // log10(D_0) = -4.1 +/- 0.5, Q = 77.4 +/- 5.6 kJ/mol; data from 591 to 678 K
      return {{"Kudo and Okuno (1985)",
               590.0,
               680.0,
               "Tritium (T+) diffusivity in Li$_2$O crystal powder (about 10 micrometer particles) "
               "irradiated to 8.1e16 neutrons/cm$^2$ at about 320 K, from isothermal HTO release "
               "under vacuum analyzed with a spherical diffusion model with the particle radius."},
              std::pow(10.0, -4.1) * cm2_to_m2,
              77.4e3,
              Isotope::T,
              DiffusivityKind::bulk};

    case DiffusivityModel::Kudo1985Fluence9e17:
      // log10(D_0) = -3.9 +/- 0.6, Q = 81.1 +/- 7.5 kJ/mol; data from 572 to 679 K
      return {{"Kudo and Okuno (1985)",
               570.0,
               680.0,
               "Tritium (T+) diffusivity in Li$_2$O crystal powder (about 10 micrometer particles) "
               "irradiated to 8.9e17 neutrons/cm$^2$ at about 320 K, from isothermal HTO release "
               "under vacuum analyzed with a spherical diffusion model with the particle radius."},
              std::pow(10.0, -3.9) * cm2_to_m2,
              81.1e3,
              Isotope::T,
              DiffusivityKind::bulk};

    case DiffusivityModel::Kudo1985Pellet:
      // log10(D_0) = 1.6 +/- 0.8, Q = 154.1 +/- 8.9 kJ/mol; data from 572 to 688 K
      return {{"Kudo and Okuno (1985)",
               570.0,
               690.0,
               "Effective tritium diffusivity in a sintered Li$_2$O pellet (76.5 % of the "
               "theoretical density, 4.3 micrometer average grain radius) irradiated to 5.4e15 "
               "neutrons/cm$^2$ at about 320 K, from isothermal HTO release under vacuum. The "
               "authors attribute its higher activation energy to HTO diffusion along the grain "
               "boundaries in addition to T+ diffusion; the diffusion length used is not stated."},
              std::pow(10.0, 1.6) * cm2_to_m2,
              154.1e3,
              Isotope::T,
              DiffusivityKind::effective};

    // Katsuta et al. (1983), fig. 5: E_a = 34 kJ/mol (H) and 40 kJ/mol (D) as stated in the text;
    // D_0 fitted to the lines of fig. 5 traced from a 600 dpi scan with these activation energies
    // (a free fit of the traced lines gives 33.7 and 39.3 kJ/mol). The temperature ranges are the
    // plotted data, rounded outward to 10 K.
    case DiffusivityModel::Katsuta1983Hydrogen:
      // Data from 857 to 1054 K
      return {{"Katsuta et al. (1983)",
               850.0,
               1060.0,
               "Protium diffusivity in sintered Li$_2$O pellets (type M, 83.6 % of the theoretical "
               "density, 1.4-2.25 % LiOH in the starting powder) equilibrated with H2 gas, from "
               "hot extraction analyzed with a spherical diffusion model with the particle radius "
               "from the specific surface area (2.6 micrometers)."},
              6.6e-14,
              34.0e3,
              Isotope::H,
              DiffusivityKind::bulk};

    case DiffusivityModel::Katsuta1983Deuterium:
      // Data from 856 to 1027 K
      return {{"Katsuta et al. (1983)",
               850.0,
               1030.0,
               "Deuterium diffusivity in sintered Li$_2$O pellets (type M, 83.6 % of the "
               "theoretical density, 1.4-2.25 % LiOH in the starting powder) equilibrated with D2 "
               "gas, from hot extraction analyzed with a spherical diffusion model with the "
               "particle radius from the specific surface area (2.6 micrometers)."},
              1.08e-13,
              40.0e3,
              Isotope::D,
              DiffusivityKind::bulk};
  }
  mooseError("Unsupported Li2O diffusivity model.");
}

/**
 * Look up the published fit and validity range of a solubility model.
 * @param model the solubility model
 * @return the fit exactly as published (log10 of Sieverts' constant, in atm^1/2)
 */
inline SolubilityFit
publishedSolubilityFit(const SolubilityModel model)
{
  switch (model)
  {
    case SolubilityModel::Ohira1989Tritium:
      return {{"O'Hira et al. (1989)",
               583.0,
               963.0,
               "Reduced-species tritium dissolution in single-crystal Li$_2$O."},
              1290.0,
              1.14};

    case SolubilityModel::Ohira1989Hydrogen:
      return {{"O'Hira et al. (1989)",
               476.0,
               963.0,
               "Reduced-species hydrogen dissolution in single-crystal Li$_2$O."},
              1271.0,
              2.33};
  }
  mooseError("Unsupported Li2O solubility model.");
}

/**
 * Convert a published solubility fit to the Sieverts solubility used by TMAP8.
 *
 * The published constant is K = sqrt(P_atm) / X, i.e. the inverse of the solubility, with the
 * gas pressure in atm and X the atom fraction. Inverting and changing units gives
 *   X = 10^(-b) 10^(-a / T) sqrt(P_atm),   C = N_at X,   P_atm = P / atm_to_Pa,
 * so that C = K_s sqrt(P) with K_s = N_at(T) X_0 exp(-E_a / (R T)) and
 *   X_0 = 10^(-b) / sqrt(atm_to_Pa)   (Pa^-1/2),
 *   E_a = a R ln(10)                  (J/mol).
 * The temperature dependence of N_at(T) is given by li2oAtomDensity().
 * @param fit the published fit
 * @return the data in the form used by TMAP8
 */
inline SolubilityModelData
convertSolubilityFit(const SolubilityFit & fit)
{
  return {fit.metadata,
          fit.a,
          fit.b,
          std::pow(10.0, -fit.b) / std::sqrt(PhysicalConstants::atm_to_Pa),
          fit.a * ideal_gas_constant * std::log(10.0)};
}

/**
 * Look up the Sieverts' solubility data of a model, converted from the published fit.
 * @param model the solubility model
 * @return the model data
 */
inline SolubilityModelData
solubilityModelData(const SolubilityModel model)
{
  return convertSolubilityFit(publishedSolubilityFit(model));
}

/**
 * Compute the Sieverts' solubility K_s = N_at(T) X_0 exp(-E_a / (R T)), such that C = K_s sqrt(P)
 * with C in atoms/m^3 and P in Pa. See convertSolubilityFit() for the relation to the published
 * fit.
 * @param data the model data
 * @param temperature the temperature (K); may be a regular or AD type
 */
template <typename T>
inline T
computeSolubility(const SolubilityModelData & data, const T & temperature)
{
  using std::exp;
  return li2oAtomDensity(temperature) * data.prefactor *
         exp(-data.activation_energy / (ideal_gas_constant * temperature));
}
}
