/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2025 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#pragma once

#include "ADKernel.h"

/**
 * This kernel adds to the residual a contribution of \f$ - coeff*K*vs \f$ where
 * coeff is a simple coefficient, \f$ K \f$ is a material property and \f$ vs \f$
 * is the product of the coupled variables listed in the `vs` parameter.
 * If `vs` is not set, \f$ vs = 1 \f$: the kernel's own variable is not used.
 */
class ADMatReactionFlexible : public ADKernel
{
public:
  static InputParameters validParams();

  ADMatReactionFlexible(const InputParameters & parameters);

protected:
  virtual ADReal computeQpResidual() override;

  /// Number of coupled variables in `vs` and their values (the product is the variable factor)
  const unsigned int _num_vs;
  const std::vector<const ADVariableValue *> _vs;

  /// Reaction rate
  const ADMaterialProperty<Real> & _reaction_rate;

  /**
   * An optional input-file supplied coefficient for multiplying the reaction
   * term. It can be used to include the stoichiometry of a reaction for specific
   * species.
   */
  const Real _coeff;
};
