//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#pragma once

#include "SinglePhaseFluidProperties.h"
#include "ADIncompressibleEnergySPScalarKernel.h"

class SinglePhaseFluidProperties;

class ADIncompressibleFluidSpeciesTransportSPScalarKernel
  : public ADIncompressibleEnergySPScalarKernel
{
  using Base = ADIncompressibleEnergySPScalarKernel;

public:
  ADIncompressibleFluidSpeciesTransportSPScalarKernel(const InputParameters & parameters);
  static InputParameters validParams();

protected:
  virtual ADReal computeQpResidual() override;
  virtual Real computeQpJacobian() override;
  /// Coupled segment fluid temperature
  const ADVariableValue & _T;
  /// Coupled upstream fluid concentration
  const ADVariableValue & _Cup;
  /// Coupled downstream fluid concentration
  const ADVariableValue & _Cdown;
  /// Number of precursor species
  const size_t _n_precursors;
  /// Coupled precursor species concentrations
  std::vector<const ADVariableValue *> _precursors;
  /// Precursor half-lives
  std::vector<const Moose::Functor<ADReal> *> _precursorHLs;
  /// Primary species half-life
  const Moose::Functor<ADReal> & _primaryHL;
  /// Mass flux of the primary species from the wall to the fluid
  const Moose::Functor<ADReal> & _Jm;
};
