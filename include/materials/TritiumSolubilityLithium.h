/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2026 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#pragma once

#include "ValidatedModelMaterial.h"

#include "LithiumPropertyHelper.h"

/**
 * Computes the Sieverts solubility of hydrogen isotopes in liquid lithium from literature
 * correlations, converted to atoms m$^{-3}$ Pa$^{-1/2}$ with the liquid lithium atom density. The
 * solubility is provided as both a regular and an AD material property.
 */
class TritiumSolubilityLithium
  : public ValidatedModelMaterial<LithiumPropertyHelper::SolubilityModel,
                                  LithiumPropertyHelper::SolubilityModelData>
{
public:
  static InputParameters validParams();

  TritiumSolubilityLithium(const InputParameters & parameters);

protected:
  void computeQpProperties() override;

  /// Molar mass of lithium (g/mol)
  const Real _lithium_molar_mass;
  /// Pressure (Pa), if provided, used to check the documented pressure range
  const ADVariableValue * const _pressure;
  /// Regular solubility material property
  MaterialProperty<Real> & _solubility;
  /// AD solubility material property
  ADMaterialProperty<Real> & _ad_solubility;
};
