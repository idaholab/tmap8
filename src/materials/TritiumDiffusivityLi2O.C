/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2026 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#include "TritiumDiffusivityLi2O.h"

registerMooseObject("TMAP8App", TritiumDiffusivityLi2O);

InputParameters
TritiumDiffusivityLi2O::validParams()
{
  auto params = TritiumDiffusivityCeramicBase::validParams();
  params.addClassDescription(
      "Computes hydrogen isotope diffusivity in Li$_2$O from literature correlations, with "
      "classical isotope scaling, and provides both regular and AD material properties.");
  params.addRequiredParam<MooseEnum>("model",
                                     MooseEnum(Li2OPropertyHelper::getDiffusivityModelOptions()),
                                     "The Li$_2$O hydrogen isotope diffusivity correlation.");
  return params;
}

TritiumDiffusivityLi2O::TritiumDiffusivityLi2O(const InputParameters & parameters)
  : TritiumDiffusivityCeramicBase(parameters, Li2OPropertyHelper::diffusivityModelData)
{
}
