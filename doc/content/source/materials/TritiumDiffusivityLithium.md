# TritiumDiffusivityLithium

!syntax description /Materials/TritiumDiffusivityLithium

## Overview

`TritiumDiffusivityLithium` computes the diffusivity $D$ of hydrogen isotopes, tritium by default,
in liquid lithium. The diffusivity is provided as both a regular Real- and an AD-Real-valued
material property. The correlations are implemented as published and stored in m$^2$/s, with the
temperature in K. The [!param](/Materials/TritiumDiffusivityLithium/model) parameter +must+ be
provided, because the published liquid lithium diffusivities disagree by up to three orders of
magnitude (see [lithium_diffusivity_models_figure]).

The models have the form

!equation
D = f_{A}\, f_{iso}\, D_0\, T^{n} \exp\left(-\frac{f_{E} E_a}{RT}\right),

where $D_0$ is the pre-exponential factor, $n$ the temperature exponent ($n = 0$ for Arrhenius
correlations), $E_a$ the activation energy in J/mol, $R$ the ideal gas constant from
[PhysicalConstants](source/utils/TMAP8PhysicalConstants.md), and $T$ the temperature in K. The
factors $f_A$, $f_E$ and $f_{iso}$ are described below and equal 1 by default.

## Implemented Models

!table id=lithium_diffusivity_models_table caption=Implemented liquid lithium hydrogen isotope diffusivity models. $D_0$ is in m$^2$/s/K$^n$ and $E_a$ in J/mol. Quantities marked with \* are not documented.
| Enum | Published form | $D_0$, $n$, $E_a$ in TMAP8 | Temperature range (K) | Pressure range (Pa) | Measured isotope | Reference |
| :- | :- | :- | :- | :- | :- | :- |
| `Alire1976` | $D$ (cm$^2$/s) $= 13 \exp(-2.5\times10^{4}\,\text{cal/mol}/RT)$ | $1.3\times10^{-3}$, 0, $104.6\times10^{3}$ | 898.15-1178.15 | 13-1333 | H | [!cite](Alire1976Lithium) |
| `Moriyama1992` | $\log_{10} D$ (cm$^2$/s) $= -8.562 + 1.737 \log_{10} T - 110/T$ | $2.742\times10^{-13}$, 1.737, $2.106\times10^{3}$ | 640-1000 | \* | T | [!cite](Moriyama1992Lithium) |
| `Fukada2005` | $D$ (m$^2$/s) $= 1.38 \exp(-162\,\text{kJ/mol}/RT)$ | 1.38, 0, $162\times10^{3}$ | 773.15-923.15 | \* | H | [!cite](Fukada2005Lithium) |

Notes on the models:

- `Alire1976` was measured by the absorption of H$_2$ into liquid lithium held in Nb and Nb-1%Zr
  cylinders at 625-905 $^\circ$C and 13-1333 Pa. The activation energy of 25 kcal/mol is converted with
  the thermochemical calorie, `cal_to_J` in [PhysicalConstants](source/utils/TMAP8PhysicalConstants.md).
- `Moriyama1992` is the Stokes-Einstein correlation of [!cite](Moriyama1992Lithium),
  $D = 8.56\times10^{-8}\, T/\mu_{Li}$ (cm$^2$/s, $\mu_{Li}$ in cP), written with the lithium
  viscosity of Shpil'rain et al. [!cite](Shpilrain1965) as their Eq. (6). It is not of Arrhenius form; TMAP8 writes it as
  $D_0 T^{n} \exp(-E_a/RT)$ with $D_0 = 10^{-8.562}$ cm$^2$/s/K$^{1.737}$, $n = 1.737$ and
  $E_a = 110\, R \ln 10$. The tritium diffusivities were measured with a capillary method using
  neutron-irradiated lithium; the fit uses the 0.5 mm capillary data at 686-997 K, and the range
  640-1000 K is the one given in the abstract.
  The same correlation is quoted, in m$^2$/s, in the review of [!cite](Moriyama1995LiquidMetals).
  It reproduces four of the six 0.5 mm capillary measurements of their Table 1 within the 20%
  accuracy reported by the authors; the deviations are 38% at 997 K and 27% at 943 K.
- `Fukada2005` was measured with a capillary permeation method using 100 or 1000 vppm H$_2$ in Ar.
  The abstract of [!cite](Fukada2005Lithium) omits the minus sign of the exponent, which is
  present in their Eq. (10) and in the conclusions. The total gas pressure is not reported, so no
  pressure range is checked.

!alert note title=Disagreement between the liquid lithium diffusivities
`Moriyama1992` is close to the self-diffusivity of lithium and has a weak temperature dependence,
whereas `Alire1976` and `Fukada2005` have much larger activation energies and are lower by
factors of about 20-180 and 30-1300, respectively, over 773-923 K. [!cite](Fukada2005Lithium)
attribute the difference to the diffusion mechanism, possibly affected by impurities such as
oxygen or by a surface reaction. [!cite](Moriyama1992Lithium) consider the effect of the container
grain boundaries in [!cite](Alire1976Lithium) negligible and attribute its large activation energy
to a decomposition reaction at the lithium surface. The literature does not resolve this discrepancy, so the model should be
chosen to match the conditions of the simulation, or the spread used as an uncertainty.

!media plot_lithium_review_models.py
       image_name=lithium_diffusivity_models.png
       style=width:80%;margin-bottom:2%;margin-left:auto;margin-right:auto
       id=lithium_diffusivity_models_figure
       caption=Comparison of the implemented liquid lithium hydrogen isotope diffusivity models from [lithium_diffusivity_models_table], each drawn over its documented temperature range. The markers are the tritium diffusivities measured with the 0.5 mm capillary in Table 1 of [!cite](Moriyama1992Lithium).

## Isotope Selection and Scaling

The [!param](/Materials/TritiumDiffusivityLithium/isotope) parameter selects the hydrogen isotope
(`H`, `D` or `T`, default `T`) the diffusivity is requested for. Each model records the isotope it
was measured for. If the requested isotope differs, the `validity_action` applies, unless
[!param](/Materials/TritiumDiffusivityLithium/isotope_scaling) is `true`. With isotope scaling,
the pre-exponential factor is multiplied by the classical mass factor

!equation
f_{iso} = \sqrt{\frac{m_{measured}}{m_{requested}}},

where $m$ is the mass number of the isotope (1, 2 and 3 for H, D and T). This is the ratio predicted
by classical rate theory; it is not a measured isotope effect in liquid lithium.

## Scaling the Model Parameters

The pre-exponential factor and the activation energy can be scaled with the
[!param](/Materials/TritiumDiffusivityLithium/prefactor_scaling) ($f_A \geq 0$) and
[!param](/Materials/TritiumDiffusivityLithium/activation_energy_scaling) ($f_E$) parameters, for
example for a sensitivity study. For `Moriyama1992`, $f_E$ multiplies the small term $E_a$ of the
rewritten correlation, not the temperature exponent. Scaling does not change the documented
validity range of the model.

## Behavior when outside of range of validity

The [!param](/Materials/TritiumDiffusivityLithium/validity_action) parameter sets what TMAP8 does
when a model is evaluated outside its documented temperature range, when the coupled
[!param](/Materials/TritiumDiffusivityLithium/pressure) is outside its documented pressure range
(if the model has one), or when the requested isotope differs from the measured one without
isotope scaling:

- `ignore`: nothing happens and the model is silently extrapolated.
- `warning` (default): the simulation continues, and each out-of-range evaluation is recorded in
  MOOSE's solution-invalidity system and summarized at the end of the run. An isotope mismatch,
  which is checked once at construction, is reported as a warning.
- `error`: the run stops with a message giving the model, the offending value and the documented
  range.

The pressure is only used to check the documented range; the check is skipped if it is not
provided.

!syntax parameters /Materials/TritiumDiffusivityLithium

!syntax inputs /Materials/TritiumDiffusivityLithium

!syntax children /Materials/TritiumDiffusivityLithium

!bibtex bibliography
