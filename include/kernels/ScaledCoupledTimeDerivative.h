/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2025 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#pragma once

#include "CoupledTimeDerivative.h"

class ScaledCoupledTimeDerivative : public CoupledTimeDerivative
{
public:
  ScaledCoupledTimeDerivative(const InputParameters & parameters);

  static InputParameters validParams();

protected:
  virtual Real computeQpResidual() override;
  virtual Real computeQpOffDiagJacobian(unsigned int jvar) override;
  virtual void computeOffDiagJacobian(unsigned int jvar) override;

  /// Constant multiplier applied to the coupled time derivative
  const Real _factor;

  /// Whether the coupled time derivative is lumped (mass lumping)
  const bool _lumping;

  /// Time derivative of the coupled variable at the nodes of the current element (lumping only)
  const VariableValue * _v_dot_nodal;
};
