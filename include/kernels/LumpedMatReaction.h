/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2025 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#pragma once

#include "Kernel.h"

/**
 * Lumped (mass lumped) version of MatReaction. It adds -L * (psi_i, 1) * v_i to the residual at
 * node i, where L is a material property and v is the kernel variable or a coupled variable. Both
 * the residual and the Jacobian are lumped. The reaction rate must not depend on variables.
 */
class LumpedMatReaction : public Kernel
{
public:
  static InputParameters validParams();

  LumpedMatReaction(const InputParameters & parameters);

protected:
  virtual Real computeQpResidual() override;
  virtual Real computeQpJacobian() override;
  virtual void computeJacobian() override;
  virtual void computeOffDiagJacobian(unsigned int jvar) override;

  /// Reaction rate
  const MaterialProperty<Real> & _rate;

  /// Whether v is a coupled variable
  const bool _is_coupled;

  /// Number of the variable v
  const unsigned int _v_var;

  /// Values of v at the nodes of the current element
  const VariableValue * _v_nodal;
};
