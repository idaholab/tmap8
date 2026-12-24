//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "ADIncompressibleFluidSpeciesTransportSPScalarKernel.h"

// MOOSE includes
#include "ScalarCoupleable.h"

registerMooseObject("TMAP8App", ADIncompressibleFluidSpeciesTransportSPScalarKernel);

InputParameters
ADIncompressibleFluidSpeciesTransportSPScalarKernel::validParams()
{
  InputParameters params = ADIncompressibleEnergySPScalarKernel::validParams();
  params.addClassDescription(
      "Assembles transport equation for the primary species concentration over a 1D flow path "
      "segment.");
  // The heat transfer coefficient is required by the energy kernel but unused for mass transport
  params.makeParamNotRequired<MooseFunctorName>("heat_transfer_coefficient");
  params.set<MooseFunctorName>("heat_transfer_coefficient") = "0";
  params.suppressParameter<MooseFunctorName>("heat_transfer_coefficient");
  params.addCoupledVar("temperature",
                       {},
                       "Fluid temperature in segment. Takes a "
                       "scalar variable name");
  params.addCoupledVar("upstream_concentration",
                       {},
                       "Concentration of primary species upstream of current segment. Takes a "
                       "scalar variable name");
  params.addCoupledVar("downstream_concentration",
                       {},
                       "Concentration of primary species downstream of current segment. Takes a "
                       "scalar variable name");
  params.addCoupledVar(
      "precursors",
      {},
      "Concentration of species that decay directly into primary molecular/atomic species. Takes a "
      "list of scalar variable names");
  params.addParam<std::vector<MooseFunctorName>>(
      "precursor_half_lives",
      std::vector<MooseFunctorName>({}),
      "Half lives of species that decay into primary molecular or atomic species [s]. Takes a "
      "vector of functors.");
  params.addParam<MooseFunctorName>("half_life",
                                    "primary molecular or atomic species half life [s].");
  params.addRequiredParam<MooseFunctorName>(
      "mass_flux",
      "Mass flux of the primary species from the wall to the fluid [mol/m^2/s]. Takes a functor, "
      "for example from ADSpeciesWallMassFluxFunctorMaterial.");

  return params;
}

ADIncompressibleFluidSpeciesTransportSPScalarKernel::
    ADIncompressibleFluidSpeciesTransportSPScalarKernel(const InputParameters & parameters)
  : Base(parameters),
    _T(ScalarCoupleable::adCoupledScalarValue("temperature")),
    _Cup(ScalarCoupleable::adCoupledScalarValue("upstream_concentration")),
    _Cdown(ScalarCoupleable::adCoupledScalarValue("downstream_concentration")),
    _n_precursors(ScalarCoupleable::coupledScalarComponents("precursors")),
    _precursors(_n_precursors),
    _precursorHLs(
        this->template getParam<std::vector<MooseFunctorName>>("precursor_half_lives").size()),
    _primaryHL(this->template getFunctor<ADReal>("half_life")),
    _Jm(this->template getFunctor<ADReal>("mass_flux"))
{
  auto & PHL_names = MooseBase::getParam<std::vector<MooseFunctorName>>("precursor_half_lives");
  if (_n_precursors != PHL_names.size())
  {
    mooseError("Must provide consistent number of precursors and precursor half lives!");
  }
  for (const auto j : make_range(_n_precursors))
  {
    _precursors[j] = &(ScalarCoupleable::adCoupledScalarValue("precursors", j));
    _precursorHLs[j] = &(this->template getFunctor<ADReal>(PHL_names[j]));
  }
}

ADReal
ADIncompressibleFluidSpeciesTransportSPScalarKernel::computeQpResidual()
{
  ADReal mass_residual = 0;
  const Moose::PointArg qp = {Point(1, 2, 3)};
  const int i = 0;
  const auto state = Base::_is_implicit ? Moose::currentState() : Moose::oldState();
  // Smoothed sign of the mass flow rate, regularized at zero flow
  const auto s = Base::_m[i] / sqrt(Base::_m[i] * Base::_m[i] + 1.0e-08);
  // start by getting fluid properties
  const auto Tin = 1.0 / 2.0 * (1 - s) * Base::_Tdown[i] + 1.0 / 2.0 * (1 + s) * Base::_Tup[i];
  // Bulk temperature: segment average or node temperature
  const bool node_bulk = this->template getParam<bool>("use_fluid_node_temp");
  const auto Tm = node_bulk ? ADReal(_T[i]) : ADReal((_T[i] + Tin) / 2);
  const auto P = Base::_Pref(qp, state);
  const auto rho = Base::_fp.rho_from_p_T(P, Tm);
  const auto rho_ref = Base::_fp_ref ? Base::_fp_ref->rho_from_p_T(P, Tm) : rho;

  // Advection component
  mass_residual += (Base::_m[i] / 2.0 * (1 - s) * _Cdown[i] -
                    Base::_m[i] / 2.0 * (1 + s) * _Cup[i] + Base::_m[i] * s * Base::_u[i]) /
                   Base::_length(qp, state) / Base::_area(qp, state) / rho_ref;
  // Precursor decay
  for (const auto j : make_range(_n_precursors))
  {
    mass_residual -= (*(_precursors[j]))[i] * log(2) / (*(_precursorHLs[j]))(qp, state);
  }
  // Primary species decay
  mass_residual += Base::_u[i] * log(2) / _primaryHL(qp, state);
  // Wall mass transfer
  mass_residual -= _Jm(qp, state) * Base::_perimeter(qp, state) / Base::_area(qp, state);

  return mass_residual;
}

Real
ADIncompressibleFluidSpeciesTransportSPScalarKernel::computeQpJacobian()
{
  mooseError("Internal error, calling computeQpJacobian in AD class.");
  return 0.0;
}
