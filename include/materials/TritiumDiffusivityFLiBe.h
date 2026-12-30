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
 * Computes the hydrogen isotope diffusivity in FLiBe (2LiF-BeF$_2$) from literature correlations.
 * The diffusivity is provided as both a regular and an AD material property.
 */
class TritiumDiffusivityFLiBe
  : public ValidatedModelMaterial<FLiBePropertyHelper::DiffusivityModel,
                                  FLiBePropertyHelper::DiffusivityModelData>
{
public:
  static InputParameters validParams();

  TritiumDiffusivityFLiBe(const InputParameters & parameters);

protected:
  void computeQpProperties() override;

  /// Regular diffusivity material property
  MaterialProperty<Real> & _diffusivity;
  /// AD diffusivity material property
  ADMaterialProperty<Real> & _ad_diffusivity;
};
