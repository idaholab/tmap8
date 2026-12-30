/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2026 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#pragma once

#include "ValidatedModelMaterial.h"

#include "FLiBePropertyHelper.h"

/**
 * Computes the Henry's law solubility of hydrogen isotopes in FLiBe (2LiF-BeF$_2$) from literature
 * correlations, in molecules/m$^3$/Pa.
 * The solubility is provided as both a regular and an AD material property.
 */
class TritiumSolubilityFLiBe
  : public ValidatedModelMaterial<FLiBePropertyHelper::SolubilityModel,
                                  FLiBePropertyHelper::SolubilityModelData>
{
public:
  static InputParameters validParams();

  TritiumSolubilityFLiBe(const InputParameters & parameters);

protected:
  void computeQpProperties() override;

  /// Regular solubility material property
  MaterialProperty<Real> & _solubility;
  /// AD solubility material property
  ADMaterialProperty<Real> & _ad_solubility;
};
