//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "ADSpeciesWallMassFluxFunctorMaterial.h"

#include "SinglePhaseFluidProperties.h"

registerMooseObject("TMAP8App", ADSpeciesWallMassFluxFunctorMaterial);

InputParameters
ADSpeciesWallMassFluxFunctorMaterial::validParams()
{
  InputParameters params = FunctorMaterial::validParams();
  params.addClassDescription(
      "Computes the mass flux of a species from the wall to the fluid of a path-integrated flow "
      "segment, as a functor material property. The user selects the flux law.");
  params.addParam<MooseFunctorName>(
      "mass_flux_name",
      "Name of the mass flux functor property. Defaults to the name of this object.");
  MooseEnum flux_law("henry sievert rate equilibrium");
  params.addRequiredParam<MooseEnum>(
      "flux_law",
      flux_law,
      "Law used to compute the wall mass flux. 'henry': quasi-steady Henry's law, where the wall "
      "and the fluid both transport dissociated atoms. 'sievert': quasi-steady Sievert's law, "
      "where the wall transports dissociated atoms and the fluid transports molecules. 'rate': "
      "rate balance of dissociation and recombination at the interface. 'equilibrium': "
      "instantaneous transport limit of the 'henry' and 'sievert' laws, enforced with a penalty "
      "method. The fluid concentration is driven to the value in equilibrium with the wall.");
  params.addParam<bool>("use_fluid_node_temp",
                        true,
                        "Whether fluid properties and mass transfer use the fluid node "
                        "temperature (true) or the segment-averaged temperature (false). This "
                        "should match the setting of the species transport kernel.");

  params.addRequiredCoupledVar("mass_flow_rate",
                               "Mass flow rate through the segment. Takes a scalar variable name");
  params.addRequiredCoupledVar("T_fluid",
                               "Fluid temperature of the segment. Takes a scalar variable name");
  params.addRequiredCoupledVar(
      "T_fluid_inlet",
      "Fluid temperature of the nominal inlet segment/component. Takes a scalar variable name");
  params.addRequiredCoupledVar(
      "T_fluid_outlet",
      "Fluid temperature of the nominal outlet segment/component. Takes a scalar variable name");
  params.addRequiredCoupledVar("species_concentration",
                               "Concentration of the primary species in the fluid segment. Takes "
                               "a scalar variable name");
  params.addRequiredCoupledVar(
      "wall_dissociated_atoms",
      "Concentration of dissociated atoms in the wall that form the molecular primary species or "
      "are the atomic primary species. Takes a list of scalar variable names");
  params.addRequiredParam<UserObjectName>("fluid_properties",
                                          "The name of the user object for fluid properties");
  params.addRequiredParam<MooseFunctorName>("reference_pressure", "System reference pressure [Pa]");
  params.addRequiredParam<MooseFunctorName>("flow_area",
                                            "Cross-sectional area of the fluid flow channel [m^2]");
  params.addRequiredParam<MooseFunctorName>("wetted_perimeter",
                                            "Wetted perimeter of the fluid flow channel [m]");

  params.addParam<MooseFunctorName>(
      "species_diffusivity",
      "Diffusivity of the primary molecular or atomic species in the fluid [m^2/s]. Used by the "
      "'henry' and 'sievert' laws.");
  params.addParam<MooseFunctorName>(
      "fluid_solubility",
      "Solubility coefficient of the primary species in the fluid [mol/Pa*m^3]. Used by the "
      "'henry', 'sievert', 'rate' and 'equilibrium' laws.");
  params.addParam<std::vector<MooseFunctorName>>(
      "wall_solubility",
      {},
      "Solubility coefficient(s) of the dissociated atoms in the wall [mol/Pa*m^3] or "
      "[mol/Pa^0.5*m^3]. Henry's coefficient for the 'henry' law, Sievert's coefficient for the "
      "'sievert' law. Provide one value per variable in 'wall_dissociated_atoms'.");
  params.addParam<MooseFunctorName>(
      "dissociation_coeff",
      "Dissociation coefficient of the primary molecular species at the surface [mol/Pa*m^2*s]. "
      "Used by the 'rate' law.");
  params.addParam<MooseFunctorName>(
      "recombination_coeff",
      "Recombination coefficient of the primary molecular species at the surface [m^4/s]. Used by "
      "the 'rate' law.");
  params.addParam<bool>("is_homonuclear",
                        true,
                        "Whether the primary molecular species is a homonuclear molecule. Not "
                        "used by the 'henry' law.");
  params.addParam<MooseFunctorName>("equilibrium_constant",
                                    "Equilibrium constant of the primary heteronuclear molecular "
                                    "species, K_eq = p_ij^2 / (p_ii * p_jj) (dimensionless, "
                                    "usually about 4), following MELCOR-TMAP. It is the square of "
                                    "the constant eta in P_ij = eta * sqrt(P_ii * P_jj) used in "
                                    "some TMAP8 verification cases. Used by the 'sievert' and "
                                    "'equilibrium' laws for heteronuclear molecules.");
  MooseEnum species_form("atomic molecular", "molecular");
  params.addParam<MooseEnum>("species_form",
                             species_form,
                             "Whether the fluid transports the dissociated atoms ('atomic', "
                             "Henry's law) or molecules ('molecular', Sievert's law). Used by the "
                             "'equilibrium' law.");
  params.addParam<MooseFunctorName>(
      "penalty_velocity",
      "Penalty velocity that enforces the interface equilibrium [m/s]. The flux is the penalty "
      "velocity times the difference between the equilibrium fluid concentration and the fluid "
      "concentration. It must be much larger than the flux divided by the equilibrium "
      "concentration. Used by the 'equilibrium' law.");

  return params;
}

ADSpeciesWallMassFluxFunctorMaterial::ADSpeciesWallMassFluxFunctorMaterial(
    const InputParameters & parameters)
  : FunctorMaterial(parameters),
    _flux_law(getParam<MooseEnum>("flux_law").getEnum<FluxLaw>()),
    _fp(getUserObject<SinglePhaseFluidProperties>("fluid_properties")),
    _use_node_temp(getParam<bool>("use_fluid_node_temp")),
    _m(ScalarCoupleable::adCoupledScalarValue("mass_flow_rate")),
    _T_fluid(ScalarCoupleable::adCoupledScalarValue("T_fluid")),
    _T_fluid_inlet(ScalarCoupleable::adCoupledScalarValue("T_fluid_inlet")),
    _T_fluid_outlet(ScalarCoupleable::adCoupledScalarValue("T_fluid_outlet")),
    _u(ScalarCoupleable::adCoupledScalarValue("species_concentration")),
    _n_diss(ScalarCoupleable::coupledScalarComponents("wall_dissociated_atoms")),
    _diss(_n_diss),
    _wall_sol(_n_diss),
    _P_ref(getFunctor<ADReal>("reference_pressure")),
    _flow_area(getFunctor<ADReal>("flow_area")),
    _wetted_perimeter(getFunctor<ADReal>("wetted_perimeter")),
    _diffus(isParamValid("species_diffusivity") ? &getFunctor<ADReal>("species_diffusivity")
                                                : nullptr),
    _fluid_sol(isParamValid("fluid_solubility") ? &getFunctor<ADReal>("fluid_solubility")
                                                : nullptr),
    _dissoc(isParamValid("dissociation_coeff") ? &getFunctor<ADReal>("dissociation_coeff")
                                               : nullptr),
    _recomb(isParamValid("recombination_coeff") ? &getFunctor<ADReal>("recombination_coeff")
                                                : nullptr),
    _equib(isParamValid("equilibrium_constant") ? &getFunctor<ADReal>("equilibrium_constant")
                                                : nullptr),
    _is_homonuc(getParam<bool>("is_homonuclear")),
    _atomic(getParam<MooseEnum>("species_form") == "atomic"),
    _penalty(isParamValid("penalty_velocity") ? &getFunctor<ADReal>("penalty_velocity") : nullptr)
{
  // Check that the inputs needed by the selected law are present
  const auto require = [this](const std::string & param, const void * functor)
  {
    if (!functor)
      paramError(
          param, "This parameter is required by flux_law = ", getParam<MooseEnum>("flux_law"));
  };

  // The laws that use only the first wall species, or a fixed number of them, need that number
  const bool uses_first_wall_species_only = _flux_law == FluxLaw::HENRY ||
                                            (_flux_law != FluxLaw::RATE && _is_homonuc) ||
                                            (_flux_law == FluxLaw::EQUILIBRIUM && _atomic);
  if (uses_first_wall_species_only && _n_diss != 1)
    paramError("wall_dissociated_atoms",
               "Exactly one variable is required for flux_law = ",
               getParam<MooseEnum>("flux_law"),
               " with this species form, but ",
               _n_diss,
               " were given. Use is_homonuclear = false for several wall species.");
  if (_flux_law == FluxLaw::RATE && _is_homonuc && _n_diss != 1)
    paramError("wall_dissociated_atoms",
               "Exactly one variable is required for a homonuclear molecule with flux_law = rate, "
               "but ",
               _n_diss,
               " were given.");
  if (!_is_homonuc && _flux_law != FluxLaw::HENRY && _n_diss < 2)
    paramError("wall_dissociated_atoms",
               "At least two variables are required for a heteronuclear molecule.");

  const auto & wall_sol_names = getParam<std::vector<MooseFunctorName>>("wall_solubility");
  if (_flux_law != FluxLaw::RATE)
  {
    if (_n_diss != wall_sol_names.size())
      paramError("wall_solubility",
                 "The number of wall solubilities (",
                 wall_sol_names.size(),
                 ") must match the number of 'wall_dissociated_atoms' (",
                 _n_diss,
                 ").");
    for (const auto j : make_range(_n_diss))
      _wall_sol[j] = &getFunctor<ADReal>(wall_sol_names[j]);
  }
  // The laws with a mass transfer coefficient need the diffusivity. The equilibrium law has
  // no transport resistance
  if (_flux_law == FluxLaw::HENRY || _flux_law == FluxLaw::SIEVERT)
    require("species_diffusivity", _diffus);

  if (_flux_law == FluxLaw::HENRY)
    require("fluid_solubility", _fluid_sol);
  if (_flux_law == FluxLaw::SIEVERT)
  {
    require("fluid_solubility", _fluid_sol);
    if (!_is_homonuc)
      require("equilibrium_constant", _equib);
  }
  if (_flux_law == FluxLaw::EQUILIBRIUM)
  {
    require("fluid_solubility", _fluid_sol);
    require("penalty_velocity", _penalty);
    if (!_atomic && !_is_homonuc)
      require("equilibrium_constant", _equib);
  }
  if (_flux_law == FluxLaw::RATE)
  {
    require("fluid_solubility", _fluid_sol);
    require("dissociation_coeff", _dissoc);
    require("recombination_coeff", _recomb);
  }

  for (const auto j : make_range(_n_diss))
    _diss[j] = &(ScalarCoupleable::adCoupledScalarValue("wall_dissociated_atoms", j));

  const MooseFunctorName flux_name = isParamValid("mass_flux_name")
                                         ? getParam<MooseFunctorName>("mass_flux_name")
                                         : MooseFunctorName(name());
  const std::set<ExecFlagType> clearance_schedule(_execute_enum.begin(), _execute_enum.end());

  addFunctorProperty<ADReal>(
      flux_name,
      [this](const auto & r, const auto & t) -> ADReal
      {
        using std::pow, std::sqrt;

        // Scalar variables have a single component
        const unsigned int i = 0;

        if (_flux_law == FluxLaw::RATE)
        {
          // Rate balance of dissociation and recombination at the interface. This law does not
          // use the mass transfer coefficient, so no fluid properties are needed
          if ((*_recomb)(r, t) == 0.0 || (*_dissoc)(r, t) == 0.0)
            mooseError("The 'rate' flux law requires non-zero 'dissociation_coeff' and "
                       "'recombination_coeff'. Use flux_law = equilibrium for the instantaneous "
                       "transport limit.");
          // Molecule flux from the wall to the fluid, K_r sum_{i,j} C_i C_j - K_d p, with
          // p = C / S_f. The double sum counts each pair of different atoms twice (i with j and j
          // with i), but a homonuclear molecule only once
          if (_is_homonuc)
            return (*_recomb)(r, t) * pow((*_diss[0])[i], 2) -
                   (*_dissoc)(r, t) * _u[i] / (*_fluid_sol)(r, t);
          ADReal atoms = 1.0;
          for (const auto j : make_range(_n_diss))
            atoms *= (*_diss[j])[i];
          return 2.0 * (*_recomb)(r, t) * atoms - (*_dissoc)(r, t) * _u[i] / (*_fluid_sol)(r, t);
        }

        if (_flux_law == FluxLaw::EQUILIBRIUM)
        {
          // Fluid concentration in equilibrium with the wall: the fluid solubility times the
          // equilibrium partial pressure set by the wall atoms
          ADReal p_eq;
          if (_atomic)
            p_eq = (*_diss[0])[i] / (*_wall_sol[0])(r, t);
          else if (_is_homonuc)
            p_eq = pow((*_diss[0])[i] / (*_wall_sol[0])(r, t), 2);
          else
          {
            p_eq = 1.0;
            for (const auto j : make_range(_n_diss))
              p_eq *= (*_diss[j])[i] / (*_wall_sol[j])(r, t);
            p_eq *= sqrt((*_equib)(r, t));
          }
          // Penalty method: the flux drives the fluid concentration to the equilibrium value
          return (*_penalty)(r, t) * ((*_fluid_sol)(r, t) * p_eq - _u[i]);
        }

        // Smoothed sign of the mass flow rate. The constant 1e-8 [kg^2/s^2] regularizes it at zero
        // flow
        const auto s = _m[i] / sqrt(_m[i] * _m[i] + 1.0e-08);
        // Upwind the segment inlet temperature on the flow direction
        const auto T_in =
            1.0 / 2.0 * (1 - s) * _T_fluid_outlet[i] + 1.0 / 2.0 * (1 + s) * _T_fluid_inlet[i];
        // Bulk temperature: node temperature or segment average
        const auto T_m = _use_node_temp ? ADReal(_T_fluid[i]) : ADReal((_T_fluid[i] + T_in) / 2);

        const auto P_ref = _P_ref(r, t);
        const auto mu = _fp.mu_from_p_T(P_ref, T_m);
        const auto rho = _fp.rho_from_p_T(P_ref, T_m);

        const auto A = _flow_area(r, t);
        const auto D_h = 4.0 * A / _wetted_perimeter(r, t);
        const auto D = (*_diffus)(r, t);
        // Mass flux, regularized to be smooth at zero flow
        const auto G = _m[i] * s / A;
        // The floor keeps pow(Re, 0.8) differentiable at zero flow. The value 1e-3 is the same as
        // in ADDittusBoelterHTCFunctorMaterial
        const auto Re = max(G * D_h / mu, 1.0e-03);
        const auto Sc = mu / rho / D;
        // Mass transfer coefficient from the Linton-Sherwood correlation, Sh = 0.023 Re^0.8
        // Sc^(1/3)
        const auto K_T = 0.023 * pow(Re, 0.8) * pow(Sc, 1.0 / 3.0) * D / D_h;

        if (_flux_law == FluxLaw::HENRY)
          // The fluid concentration in equilibrium with the wall is S_f * C_w / S_w
          return K_T * ((*_fluid_sol)(r, t) / (*_wall_sol[0])(r, t) * (*_diss[0])[i] - _u[i]);

        // Sievert's law. The flux is a molecule flux, as the fluid transports molecules. The two
        // atoms consumed per molecule at the wall belong to the wall-side balance, not to this flux
        if (_is_homonuc)
          return K_T *
                 ((*_fluid_sol)(r, t) * pow((*_diss[0])[i] / (*_wall_sol[0])(r, t), 2) - _u[i]);

        // Heteronuclear molecule. The equilibrium partial pressure follows from the chemical
        // equilibrium of the molecule with its homonuclear molecules and from Sievert's law for
        // each atom. The fluid concentration at the surface is the fluid solubility times this
        // pressure
        ADReal p_eq = sqrt((*_equib)(r, t));
        for (const auto j : make_range(_n_diss))
          p_eq *= (*_diss[j])[i] / (*_wall_sol[j])(r, t);
        return K_T * ((*_fluid_sol)(r, t) * p_eq - _u[i]);
      },
      clearance_schedule);
}
