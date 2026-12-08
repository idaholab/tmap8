//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#pragma once

#include "FunctorMaterial.h"

class SinglePhaseFluidProperties;

/**
 * Computes the mass flux of a species from the wall to the fluid of a lumped path-integrated flow
 * segment, as a functor material property. The user selects the flux law.
 */
class ADSpeciesWallMassFluxFunctorMaterial : public FunctorMaterial
{
public:
  static InputParameters validParams();
  ADSpeciesWallMassFluxFunctorMaterial(const InputParameters & parameters);

protected:
  /// Available flux laws
  enum class FluxLaw
  {
    HENRY,
    SIEVERT,
    RATE,
    EQUILIBRIUM
  };

  /// Selected flux law
  const FluxLaw _flux_law;
  /// Fluid properties of the flowing fluid
  const SinglePhaseFluidProperties & _fp;
  /// Whether the fluid properties use the node temperature instead of the segment average
  const bool _use_node_temp;
  /// Mass flow rate through the segment
  const ADVariableValue & _m;
  /// Fluid temperature of the segment
  const ADVariableValue & _T_fluid;
  /// Fluid temperature at the nominal inlet neighbor
  const ADVariableValue & _T_fluid_inlet;
  /// Fluid temperature at the nominal outlet neighbor
  const ADVariableValue & _T_fluid_outlet;
  /// Primary species concentration in the fluid segment
  const ADVariableValue & _u;
  /// Number of dissociated atoms in the wall that form the primary species
  const size_t _n_diss;
  /// Concentrations of the dissociated atoms in the wall
  std::vector<const ADVariableValue *> _diss;
  /// Solubilities of the dissociated atoms in the wall
  std::vector<const Moose::Functor<ADReal> *> _wall_sol;
  /// System reference pressure
  const Moose::Functor<ADReal> & _P_ref;
  /// Cross-sectional area of the flow channel
  const Moose::Functor<ADReal> & _flow_area;
  /// Wetted perimeter of the flow channel
  const Moose::Functor<ADReal> & _wetted_perimeter;
  /// Primary species diffusivity in the fluid (null if the flux law does not use it)
  const Moose::Functor<ADReal> * _diffus;
  /// Primary species solubility in the fluid (null if the flux law does not use it)
  const Moose::Functor<ADReal> * _fluid_sol;
  /// Primary species dissociation coefficient (null if the flux law does not use it)
  const Moose::Functor<ADReal> * _dissoc;
  /// Primary species recombination coefficient (null if the flux law does not use it)
  const Moose::Functor<ADReal> * _recomb;
  /// Equilibrium constant of the primary species (null if the flux law does not use it)
  const Moose::Functor<ADReal> * _equib;
  /// Whether the primary species is a homonuclear molecule
  const bool _is_homonuc;
  /// Whether the fluid transports the dissociated atoms (true) or molecules (false)
  const bool _atomic;
  /// Penalty velocity that enforces the interface equilibrium (null if the flux law does not use it)
  const Moose::Functor<ADReal> * _penalty;
};
