/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2026 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#include "TritiumDiffusivityLiAlO2.h"

registerMooseObject("TMAP8App", TritiumDiffusivityLiAlO2);

InputParameters
TritiumDiffusivityLiAlO2::validParams()
{
  auto params = TritiumDiffusivityCeramicBase::validParams();
  params.addClassDescription(
      "Computes hydrogen isotope diffusivity in gamma-LiAlO$_2$ from literature correlations, with "
      "classical isotope scaling, and provides both regular and AD material properties.");
  params.addRequiredParam<MooseEnum>(
      "model",
      MooseEnum(LiAlO2PropertyHelper::getDiffusivityModelOptions()),
      "The gamma-LiAlO$_2$ hydrogen isotope diffusivity correlation.");
  return params;
}

TritiumDiffusivityLiAlO2::TritiumDiffusivityLiAlO2(const InputParameters & parameters)
  : TritiumDiffusivityCeramicBase(parameters, LiAlO2PropertyHelper::diffusivityModelData)
{
}
