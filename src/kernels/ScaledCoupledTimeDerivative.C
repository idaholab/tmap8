/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2025 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#include "ScaledCoupledTimeDerivative.h"

// MOOSE includes
#include "MooseVariable.h"

registerMooseObject("TMAP8App", ScaledCoupledTimeDerivative);

InputParameters
ScaledCoupledTimeDerivative::validParams()
{
  InputParameters params = CoupledTimeDerivative::validParams();
  params.addClassDescription(
      "Adds factor * (psi, dv/dt) to the residual of the primary variable. "
      "This covers both the standard scaled form and the dimensionless trapping form "
      "where factor = C_t_ref / C_m_ref. With `lumping = true`, the term is mass lumped: the "
      "residual at node i is factor * (psi_i, 1) * dv_i/dt, which has no coupling between "
      "neighboring nodes.");
  params.addParam<Real>("factor", 1, "Constant multiplier applied to the coupled time derivative.");
  params.addParam<bool>("lumping",
                        false,
                        "Whether to lump the coupled time derivative (mass lumping). Both the "
                        "residual and the Jacobian are lumped. It requires first-order Lagrange "
                        "variables.");
  return params;
}

ScaledCoupledTimeDerivative::ScaledCoupledTimeDerivative(const InputParameters & parameters)
  : CoupledTimeDerivative(parameters),
    _factor(getParam<Real>("factor")),
    _lumping(getParam<bool>("lumping")),
    _v_dot_nodal(nullptr)
{
  if (!_lumping)
    return;

  // The nodal values are indexed with the local test function index, which is the local node index
  // only for first-order Lagrange variables
  auto * const v = getVar("v", 0);
  const auto is_first_order_lagrange = [](const FEType & type)
  { return type.family == LAGRANGE && type.order == FIRST; };
  if (!is_first_order_lagrange(_var.feType()) || !v || !is_first_order_lagrange(v->feType()))
    paramError("lumping",
               "Lumping requires the primary variable and the coupled variable 'v' to be "
               "first-order Lagrange variables.");
  _v_dot_nodal = &v->dofValuesDot();
}

Real
ScaledCoupledTimeDerivative::computeQpResidual()
{
  if (_lumping)
    return _factor * _test[_i][_qp] * (*_v_dot_nodal)[_i];
  return _factor * CoupledTimeDerivative::computeQpResidual();
}

Real
ScaledCoupledTimeDerivative::computeQpOffDiagJacobian(unsigned int jvar)
{
  return _factor * CoupledTimeDerivative::computeQpOffDiagJacobian(jvar);
}

void
ScaledCoupledTimeDerivative::computeOffDiagJacobian(unsigned int jvar)
{
  if (!_lumping || jvar != _v_var)
  {
    CoupledTimeDerivative::computeOffDiagJacobian(jvar);
    return;
  }

  // Lumped Jacobian: only the diagonal entries (i, i) of the (primary, v) block are non-zero
  prepareMatrixTag(_assembly, _var.number(), jvar);
  for (_i = 0; _i < _test.size(); _i++)
    for (_qp = 0; _qp < _qrule->n_points(); _qp++)
      _local_ke(_i, _i) += _JxW[_qp] * _coord[_qp] * _factor * _test[_i][_qp] * _dv_dot[_qp];
  accumulateTaggedLocalMatrix();
}
