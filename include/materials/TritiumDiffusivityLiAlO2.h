/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2026 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#pragma once

#include "TritiumDiffusivityCeramicBase.h"

#include "LiAlO2PropertyHelper.h"

/**
 * Computes the hydrogen isotope diffusivity in gamma-LiAlO$_2$ from literature correlations, with
 * classical isotope scaling enabled by default. The diffusivity is provided as both a regular and
 * an AD material property. The isotope handling, scaling and validity checks are shared with the
 * other ceramics in TritiumDiffusivityCeramicBase.
 */
class TritiumDiffusivityLiAlO2
  : public TritiumDiffusivityCeramicBase<LiAlO2PropertyHelper::DiffusivityModel>
{
public:
  static InputParameters validParams();

  TritiumDiffusivityLiAlO2(const InputParameters & parameters);
};
