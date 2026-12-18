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

#include <cmath>
#include <string>

/**
 * Model data of the gamma-LiAlO$_2$ property materials (TritiumDiffusivityLiAlO2).
 *
 * Each literature model is described by a CeramicDiffusivity::DiffusivityModelData holding its
 * correlation coefficients, the hydrogen isotope it was measured for, what kind of diffusivity it
 * is, and its documented validity range.
 *
 * The code is unit-agnostic. The coefficients are stored in the units m$^2$/s, J/mol and K, after
 * the conversions documented in the model data.
 */
namespace LiAlO2PropertyHelper
{
/// Ideal gas constant and unit conversion factor, shared with the other ceramics
using CeramicDiffusivity::cm2_to_m2;
using CeramicDiffusivity::ideal_gas_constant;

/// Tritium diffusivity models available for gamma-LiAlO$_2$
CreateMooseEnumClass(DiffusivityModel, Okuno1986, Bruning1982);

/// Data structure and helper functions shared by the ceramic diffusivity materials
using CeramicDiffusivity::computeDiffusivity;
using CeramicDiffusivity::DiffusivityKind;
using CeramicDiffusivity::diffusivityKindName;
using CeramicDiffusivity::DiffusivityModelData;
using CeramicDiffusivity::Isotope;
using CeramicDiffusivity::ModelMetadata;

/**
 * Look up the coefficients and validity range of a diffusivity model, as published.
 * @param model the diffusivity model
 * @return the model data
 */
inline DiffusivityModelData
diffusivityModelData(const DiffusivityModel model)
{
  // No default case: the compiler warns if a model is added to the enum without data
  switch (model)
  {
    case DiffusivityModel::Okuno1986:
      // Abstract: D = 2.1e-5 exp(-90.3 kJ/mol / (R T)) cm^2/s, 630-930 K, with probable errors of
      // +/- 0.1 on log10(D_0) and +/- 1.0 kJ/mol on E_a. Table 2 gives log10(D_0) = -4.7, the
      // same value rounded: a fit of the data digitized from fig. 4 gives log10(D_0) = -4.68
      // (2.07e-5 cm^2/s) and E_a = 90.0 kJ/mol.
      return {{"Okuno and Kudo (1986)",
               630.0,
               930.0,
               "Tritium diffusivity in neutron-irradiated gamma-LiAlO2 crystal particles (12.2 "
               "micrometer average size), from isothermal HTO release under vacuum analyzed with a "
               "spherical diffusion model with the particle radius (6.1 micrometers)."},
              2.1e-5 * cm2_to_m2,
              90.3e3,
              Isotope::T,
              DiffusivityKind::bulk};

    case DiffusivityModel::Bruning1982:
      // Eq. (5): ln(D) = (-5.78 +/- 0.7) - (9.73 +/- 0.7) x 10^3 / T, with D in cm^2/s and T in K,
      // for 878 K < T < 1178 K. Hence D_0 = exp(-5.78) cm^2/s and E_a = 9.73e3 K * R.
      return {{"Bruning, Guggi and Ihle (1982)",
               878.0,
               1178.0,
               "Effective tritium diffusivity in neutron-irradiated, microcrystalline gamma-LiAlO2 "
               "spheres solidified from the melt (about 97 % of the theoretical density, 0.8-2.5 "
               "mm radius), from isothermal release into dry helium analyzed with a spherical "
               "diffusion model with the whole sample radius. "
               "About 500 times larger than Okuno1986 at 900 K; Okuno and Kudo (1986) note the "
               "different diffusion lengths (sample instead of particle radius) but do not resolve "
               "the discrepancy."},
              std::exp(-5.78) * cm2_to_m2,
              9.73e3 * ideal_gas_constant,
              Isotope::T,
              DiffusivityKind::effective};
  }
  mooseError("Unsupported LiAlO2 diffusivity model.");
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
  return CeramicDiffusivity::dataForIsotope(
      diffusivityModelData(model), requested, isotope_scaling);
}
}
