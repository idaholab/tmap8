# TritiumDiffusivityLiAlO2

!syntax description /Materials/TritiumDiffusivityLiAlO2

## Overview

`TritiumDiffusivityLiAlO2` computes the diffusivity $D$ of hydrogen isotopes, tritium by default,
in the $\gamma$-LiAlO$_2$ ceramic breeder. This diffusivity is presented as both a regular and AD
material property.
The property fits are implemented as published in the literature, after the unit conversions
stated in the notes column of [lialo2_diffusivity_models_table].

The diffusivity is computed as

!equation
D = f_{A}\, f_{iso}\, D_0 \exp\left(-\frac{f_{E} E_a}{RT}\right),

where $D_0$ is the pre-exponential factor in m$^2$/s,
$E_a$ is the activation energy in J/mol,
$R$ is the ideal gas constant in J/mol/K from [PhysicalConstants](source/utils/TMAP8PhysicalConstants.md),
and $T$ is the temperature in K.
The $f_i$ parameters are scaling parameters described below.

To select the model of diffusivity to use (i.e., $D_0$ and $E_a$),
the [!param](/Materials/TritiumDiffusivityLiAlO2/model)
parameter +must+ be provided, as the two available correlations differ by more than two orders of
magnitude (see [lialo2_diffusivity_models_figure]).
The different options are documented in [lialo2_diffusivity_models_table].

## Hydrogen Isotope and Isotope Scaling

The [!param](/Materials/TritiumDiffusivityLiAlO2/isotope) parameter selects the hydrogen isotope
(`H`, `D` or `T`) the diffusivity is requested for. If it is not provided, the isotope the selected
model was measured for (tritium for all the current models) is used, and a warning says so. Like the isotope mismatch message below, this warning is emitted once per
material object, so it can appear several times.
Each model records the isotope it was measured for (see [lialo2_diffusivity_models_table]).

[!param](/Materials/TritiumDiffusivityLiAlO2/isotope_scaling) ($f_{iso}$) is `true` by default:
when the requested isotope differs from the measured one, the pre-exponential factor is
multiplied by the classical mass factor

!equation
\frac{D_{requested}}{D_{measured}} = \sqrt{\frac{m_{measured}}{m_{requested}}},

where $m$ is the mass number of the isotope (1, 2 and 3 for H, D and T). This is the ratio predicted
by classical rate theory, and no isotope-specific data are available for $\gamma$-LiAlO$_2$.
If `isotope_scaling` is `false` and the isotopes differ, the `validity_action` applies, with a
message naming both isotopes. Isotope scaling composes with the parameter scaling described below.

## Scaling the Model Parameters

The pre-exponential factor and the activation energy of the selected model can be scaled with the
[!param](/Materials/TritiumDiffusivityLiAlO2/prefactor_scaling) ($f_A$) and
[!param](/Materials/TritiumDiffusivityLiAlO2/activation_energy_scaling) ($f_E$) parameters,
for example to explore the sensitivity of a simulation to the uncertainty of a correlation.
`prefactor_scaling` must not be negative (a value of 0 sets the property to zero), while
`activation_energy_scaling` may take any value, including a negative one.
Scaling does not change the documented validity range of the model, so the
`validity_action` still refers to the range of the unscaled correlation.

## Implemented Models

The implemented diffusivity models are summarized in [lialo2_diffusivity_models_table] and
plotted in [lialo2_diffusivity_models_figure]. The kind column says whether the correlation is a
bulk (intragranular) diffusivity, a property of the material, or an effective diffusivity that
also depends on the microstructure, sweep gas or irradiation conditions of the experiment.

!table id=lialo2_diffusivity_models_table caption=Implemented $\gamma$-LiAlO$_2$ hydrogen isotope diffusivity models, with the pre-exponential factor $D_0$ in m$^2$/s and the activation energy $E_a$ in J/mol of the expression above.
| Enum | $D_0$ (m$^2$/s), $E_a$ (J/mol) | Temperature range (K) | Measured isotope | Kind | Reference | Notes |
| :- | :- | :- | :- | :- | :- | :- |
| `Okuno1986` | $2.1\times10^{-9}$, $90.3\times10^{3}$ | 630-930 | tritium | bulk | [!cite](Okuno1986LiAlO2) | Neutron-irradiated $\gamma$-LiAlO$_2$ crystal particles (12.2 $\mu$m average size), isothermal HTO release under vacuum analyzed with a spherical diffusion model with the particle radius (6.1 $\mu$m). Published in the abstract as $D = 2.1\times10^{-5} \exp(-90.3~\text{kJ/mol}/RT)$ cm$^2$/s; table 2 of the same paper gives the rounded value $\log_{10} D_0 = -4.7$. |
| `Bruning1982` | $3.09\times10^{-7}$, $80.9\times10^{3}$ | 878-1178 | tritium | effective | [!cite](Bruning1982) | Neutron-irradiated, microcrystalline $\gamma$-LiAlO$_2$ spheres solidified from the melt (about 97% of the theoretical density, 0.8-2.5 mm radius), isothermal release into dry helium analyzed with a spherical diffusion model with the whole sample radius. Published as $\ln D = -5.78 - 9.73\times10^{3}/T$ with $D$ in cm$^2$/s, hence $D_0 = e^{-5.78}$ cm$^2$/s and $E_a = 9.73\times10^{3}~\text{K} \times R$. |

The two correlations are the ones considered the most reliable for $\gamma$-LiAlO$_2$ in the review
of [!cite](Lucuta1991TritiumDiffusionReview), which also notes that they have similar activation
energies but are about two and a half orders of magnitude apart where their temperature ranges
overlap. [!cite](Okuno1986LiAlO2) note that they used the radius of the crystal particles, while
[!cite](Bruning1982) used the radius of the whole sample, but they do not resolve the
discrepancy, and [!cite](Lucuta1991TritiumDiffusionReview) conclude that it is unclear which data
set is correct. Since [!cite](Bruning1982) describe their solidified melt as microcrystalline
but fit the release with the radius of the whole sphere, `Bruning1982` is listed as an effective
diffusivity of the sphere, while `Okuno1986`, fit with the radius of the crystal particles, is
listed as a bulk diffusivity. The choice of model should consider which length scale the
simulation resolves. The model `Bruning1982` is named after the year of the symposium where the work was
presented; the proceedings were published in 1983.

!media plot_lialo2_review_models.py
       image_name=lialo2_diffusivity_models.png
       style=width:80%;margin-bottom:2%;margin-left:auto;margin-right:auto
       id=lialo2_diffusivity_models_figure
       caption=Comparison of the implemented $\gamma$-LiAlO$_2$ tritium diffusivity models from [lialo2_diffusivity_models_table], each drawn over its documented temperature range.

## Behavior when outside of range of validity

The [!param](/Materials/TritiumDiffusivityLiAlO2/validity_action) parameter sets what TMAP8 does
when a model is evaluated outside its documented validity range, for the temperature (checked at
every evaluation) and the isotope (checked once, at construction):

- `ignore`: nothing happens and the model is silently extrapolated.
- `warning` (default): the simulation continues. Each out-of-range temperature evaluation is
  recorded in MOOSE's solution-invalidity system and summarized in the "Warnings History" table
  printed at the end of the run, with the number of occurrences per time step. Set
  [!param](/Problem/FEProblem/immediately_print_invalid_solution) to print them as they occur.
  An isotope mismatch is reported as a warning at construction, once per material object (MOOSE
  creates separate objects for elements, faces and neighbors, so it can appear several times).
- `error`: the run stops immediately with a message giving the model, the offending value
  and the documented range.

Extrapolating a correlation beyond the conditions it was fit to can give unphysical values, so
`warning` or `error` is advisable unless the extrapolation is intentional.

## Example Input File

The following block computes the tritium diffusivity of the `Okuno1986` model from a temperature
variable, and provides both the regular and the AD material property.

!listing test/tests/lialo2_transport_materials/lialo2_single_point_property_base.i block=Materials/lialo2_property

!syntax parameters /Materials/TritiumDiffusivityLiAlO2

!syntax inputs /Materials/TritiumDiffusivityLiAlO2

!syntax children /Materials/TritiumDiffusivityLiAlO2

!bibtex bibliography
