/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2026 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#pragma once

#include "TritiumDiffusivityCeramicBase.h"

#include "Li2OPropertyHelper.h"

/**
 * Computes the hydrogen isotope diffusivity in Li$_2$O from literature correlations, with
 * classical isotope scaling enabled by default. The diffusivity is provided as both a regular and
 * an AD material property. The isotope handling, scaling and validity checks are shared with the
 * other ceramics in TritiumDiffusivityCeramicBase.
 */
class TritiumDiffusivityLi2O
  : public TritiumDiffusivityCeramicBase<Li2OPropertyHelper::DiffusivityModel>
{
public:
  static InputParameters validParams();

  TritiumDiffusivityLi2O(const InputParameters & parameters);
};
