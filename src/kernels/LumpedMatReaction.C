/************************************************************/
/*                DO NOT MODIFY THIS HEADER                 */
/*   TMAP8: Tritium Migration Analysis Program, Version 8   */
/*                                                          */
/*   Copyright 2021 - 2025 Battelle Energy Alliance, LLC    */
/*                   ALL RIGHTS RESERVED                    */
/************************************************************/

#include "LumpedMatReaction.h"

// MOOSE includes
#include "MooseVariable.h"

registerMooseObject("TMAP8App", LumpedMatReaction);

InputParameters
LumpedMatReaction::validParams()
{
  InputParameters params = Kernel::validParams();
  params.addClassDescription(
      "Lumped version of MatReaction. Adds $-L (\\psi_i, 1) v_i$ to the residual at node i, "
      "where L is the reaction rate and v is the kernel variable or a coupled variable.");
  params.addCoupledVar("v",
                       "Set this to make v a coupled variable, otherwise it will use the "
                       "kernel's nonlinear variable for v");
  params.addRequiredParam<MaterialPropertyName>(
      "reaction_rate", "The reaction rate used with the kernel. It must not depend on variables.");
  return params;
}

LumpedMatReaction::LumpedMatReaction(const InputParameters & parameters)
  : Kernel(parameters),
    _rate(getMaterialProperty<Real>("reaction_rate")),
    _is_coupled(isCoupled("v")),
    _v_var(_is_coupled ? coupled("v") : _var.number()),
    _v_nodal(nullptr)
{
  if (_is_coupled && coupled("v") == _var.number())
    paramError("v", "In order to correctly couple the primal variable, leave 'v' blank");

  // The nodal values are indexed with the local test function index, which is the local node index
  // only for first-order Lagrange variables
  auto * const v = _is_coupled ? getVar("v", 0) : &_var;
  const auto is_first_order_lagrange = [](const FEType & type)
  { return type.family == LAGRANGE && type.order == FIRST; };
  if (!is_first_order_lagrange(_var.feType()) || !v || !is_first_order_lagrange(v->feType()))
    paramError("variable",
               "The lumped reaction requires the variable and the coupled variable 'v' to be "
               "first-order Lagrange variables.");
  _v_nodal = &v->dofValues();
}

Real
LumpedMatReaction::computeQpResidual()
{
  return -_rate[_qp] * (*_v_nodal)[_i] * _test[_i][_qp];
}

Real
LumpedMatReaction::computeQpJacobian()
{
  // Only used when v is the kernel variable
  return -_rate[_qp] * _test[_i][_qp];
}

void
LumpedMatReaction::computeJacobian()
{
  if (_is_coupled)
    return;

  prepareMatrixTag(_assembly, _var.number(), _var.number());
  for (_i = 0; _i < _test.size(); _i++)
    for (_qp = 0; _qp < _qrule->n_points(); _qp++)
      _local_ke(_i, _i) += _JxW[_qp] * _coord[_qp] * computeQpJacobian();
  accumulateTaggedLocalMatrix();
}

void
LumpedMatReaction::computeOffDiagJacobian(unsigned int jvar)
{
  // The diagonal block is assembled through this call too, as in Kernel::computeOffDiagJacobian
  if (jvar == _var.number())
  {
    computeJacobian();
    return;
  }

  if (!_is_coupled || jvar != _v_var)
    return;

  prepareMatrixTag(_assembly, _var.number(), jvar);
  for (_i = 0; _i < _test.size(); _i++)
    for (_qp = 0; _qp < _qrule->n_points(); _qp++)
      _local_ke(_i, _i) += _JxW[_qp] * _coord[_qp] * computeQpJacobian();
  accumulateTaggedLocalMatrix();
}
