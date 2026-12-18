/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2026 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#pragma once

#include "MooseError.h"
#include "HydrogenIsotope.h"
#include "ModelValidity.h"
#include "TMAP8PhysicalConstants.h"

#include <cmath>
#include <string>

/**
 * Data structure and helper functions shared by the hydrogen isotope diffusivity materials of the
 * lithium ceramic breeders (TritiumDiffusivityCeramicBase and the classes derived from it, e.g.
 * TritiumDiffusivityLi2O and TritiumDiffusivityLiAlO2).
 *
 * Each ceramic provides its own model enum and a lookup function returning one
 * DiffusivityModelData per model. The data records the Arrhenius coefficients, the isotope the
 * correlation was measured for, what kind of diffusivity it is and its documented validity range,
 * so that every ceramic handles isotopes, scaling and validity in the same way.
 *
 * The code is unit-agnostic. The coefficients are stored in the units m$^2$/s, J/mol and K, after
 * the conversions documented in the model data of each ceramic.
 */
namespace CeramicDiffusivity
{
/// Ideal gas constant, from TMAP8PhysicalConstants
const Real ideal_gas_constant = PhysicalConstants::ideal_gas_constant;

/// Conversion factor from cm$^2$/s, the unit of most published diffusivities, to m$^2$/s (exact)
const Real cm2_to_m2 = 1.0e-4;

/// Hydrogen isotopes, shared with the other materials in HydrogenIsotope
using HydrogenIsotope::Isotope;

/// Documented validity range and provenance shared by all models
using ModelValidity::ModelMetadata;

/**
 * What a diffusivity correlation describes:
 * - bulk: lattice (intragranular) diffusivity, a property of the material, derived with the
 *   grain, particle or crystal radius as diffusion length;
 * - effective: diffusivity that also depends on the microstructure (grain size, porosity), the
 *   sweep gas or the irradiation conditions of the experiment it was derived from, e.g. derived
 *   with the whole sample radius of a polycrystalline sample;
 * - grain_boundary: diffusivity along the grain boundaries, from a model that separates the
 *   grain and grain-boundary transport paths.
 */
enum class DiffusivityKind
{
  bulk,
  effective,
  grain_boundary
};

/**
 * Name of a diffusivity kind, used in messages and tests
 * @param kind the diffusivity kind
 */
inline std::string
diffusivityKindName(const DiffusivityKind kind)
{
  switch (kind)
  {
    case DiffusivityKind::bulk:
      return "bulk";
    case DiffusivityKind::effective:
      return "effective";
    case DiffusivityKind::grain_boundary:
      return "grain_boundary";
  }
  mooseError("Unsupported diffusivity kind.");
}

/// Arrhenius diffusivity model: D = prefactor * exp(-activation_energy / (R T))
struct DiffusivityModelData
{
  /// Citation, validity range and notes, including the measurement conditions
  ModelMetadata metadata;
  /// Pre-exponential factor D_0 (m$^2$/s)
  Real prefactor;
  /// Activation energy E_a (J/mol)
  Real activation_energy;
  /// Hydrogen isotope the correlation was measured for
  Isotope isotope;
  /// What the correlation describes
  DiffusivityKind kind;
};

/**
 * Model data for a requested isotope. With isotope scaling the prefactor is multiplied by the
 * classical scaling factor, sqrt(m_measured / m_requested), and the isotope is set to the
 * requested one; otherwise the data is returned unchanged.
 * @param data the model data, as published
 * @param requested the requested isotope
 * @param isotope_scaling whether to scale the prefactor to the requested isotope
 * @return the model data for the requested isotope
 */
inline DiffusivityModelData
dataForIsotope(DiffusivityModelData data, const Isotope requested, const bool isotope_scaling)
{
  if (isotope_scaling)
  {
    data.prefactor *= HydrogenIsotope::isotopeScalingFactor(data.isotope, requested);
    data.isotope = requested;
  }
  return data;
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
}
