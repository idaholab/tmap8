/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2026 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#pragma once

#include "ValidatedModelMaterial.h"

#include "LiAlO2PropertyHelper.h"

/**
 * Computes the hydrogen isotope diffusivity in gamma-LiAlO$_2$ from literature correlations, with
 * classical isotope scaling enabled by default. The diffusivity is provided as both a regular and
 * an AD material property.
 */
class TritiumDiffusivityLiAlO2
  : public ValidatedModelMaterial<LiAlO2PropertyHelper::DiffusivityModel,
                                  LiAlO2PropertyHelper::DiffusivityModelData>
{
public:
  static InputParameters validParams();

  TritiumDiffusivityLiAlO2(const InputParameters & parameters);

protected:
  void computeQpProperties() override;

  /// Regular diffusivity material property
  MaterialProperty<Real> & _diffusivity;
  /// AD diffusivity material property
  ADMaterialProperty<Real> & _ad_diffusivity;
};
