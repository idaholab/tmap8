# TritiumDiffusivityLi2O

!syntax description /Materials/TritiumDiffusivityLi2O

## Overview

`TritiumDiffusivityLi2O` computes the diffusivity $D$ of hydrogen isotopes, tritium by default, in
the Li$_2$O ceramic breeder. This diffusivity is presented as both a regular and AD material
property. The property fits are implemented as published in the literature, after the unit
conversions stated in the notes column of [li2o_diffusivity_models_table].

The diffusivity is computed as

!equation
D = f_{A}\, f_{iso}\, D_0 \exp\left(-\frac{f_{E} E_a}{RT}\right),

where $D_0$ is the pre-exponential factor in m$^2$/s,
$E_a$ is the activation energy in J/mol,
$R$ is the ideal gas constant in J/mol/K from [PhysicalConstants](source/utils/TMAP8PhysicalConstants.md),
and $T$ is the temperature in K.
The $f_i$ parameters are scaling parameters described below.

To select the model of diffusivity to use (i.e., $D_0$ and $E_a$), the
[!param](/Materials/TritiumDiffusivityLi2O/model) parameter +must+ be provided, as the available
Li$_2$O correlations correspond to different specimens, irradiation states and microstructures,
and differ by several orders of magnitude (see [li2o_diffusivity_models_figure]).
The different options are documented in [li2o_diffusivity_models_table].

The isotope handling, the scaling and the validity checks are shared with the other lithium
ceramics, such as [TritiumDiffusivityLiAlO2](TritiumDiffusivityLiAlO2.md).

## Hydrogen Isotope and Isotope Scaling

The [!param](/Materials/TritiumDiffusivityLi2O/isotope) parameter selects the hydrogen isotope
(`H`, `D` or `T`) the diffusivity is requested for. If it is not provided, the isotope the selected
model was measured for is used, and a warning says so. Like the isotope mismatch message below, this warning is emitted once per
material object, so it can appear several times.
Each model records the isotope it was measured for (see [li2o_diffusivity_models_table]).

[!param](/Materials/TritiumDiffusivityLi2O/isotope_scaling) ($f_{iso}$) is `true` by default:
when the requested isotope differs from the measured one, the pre-exponential factor is
multiplied by the classical mass factor

!equation
\frac{D_{requested}}{D_{measured}} = \sqrt{\frac{m_{measured}}{m_{requested}}},

where $m$ is the mass number of the isotope (1, 2 and 3 for H, D and T). This is the ratio predicted
by classical rate theory. It gives, for example, the protium diffusivity from any of the tritium
models. The only isotope-specific data, `Katsuta1983Hydrogen` and `Katsuta1983Deuterium`, give a
protium-to-deuterium ratio of 1.31 at 950 K, compared with the classical $\sqrt{2} \approx 1.41$.
If `isotope_scaling` is `false` and the isotopes differ, the `validity_action` applies, with a
message naming both isotopes. Isotope scaling composes with the parameter scaling described below.

## Scaling the Model Parameters

The pre-exponential factor and the activation energy of the selected model can be scaled with the
[!param](/Materials/TritiumDiffusivityLi2O/prefactor_scaling) ($f_A$) and
[!param](/Materials/TritiumDiffusivityLi2O/activation_energy_scaling) ($f_E$) parameters,
for example to explore the sensitivity of a simulation to the uncertainty of a correlation or to
represent a specimen that differs from the one measured in the literature.
Both parameters default to 1, which gives the model as published.
`prefactor_scaling` must not be negative (a value of 0 sets the property to zero), while
`activation_energy_scaling` may take any value, including a negative one.
Scaling does not change the documented validity range of the model, so the
`validity_action` still refers to the range of the unscaled correlation.

## Implemented Models

The implemented diffusivity models are summarized in [li2o_diffusivity_models_table] and
plotted in [li2o_diffusivity_models_figure]. The kind column says whether the correlation is a
bulk (lattice, intragranular) diffusivity, a property of the material, an effective diffusivity
that also depends on the microstructure, sweep gas or irradiation conditions of the experiment, or
a grain-boundary diffusivity from a model that separates the grain and grain-boundary paths.

!table id=li2o_diffusivity_models_table caption=Implemented Li$_2$O hydrogen isotope diffusivity models, with the pre-exponential factor $D_0$ in m$^2$/s and the activation energy $E_a$ in J/mol of the expression above.
| Enum | $D_0$ (m$^2$/s), $E_a$ (J/mol) | Temperature range (K) | Measured isotope | Kind | Reference | Notes |
| :- | :- | :- | :- | :- | :- | :- |
| `Ohira1989` | $1.2\times10^{-11}$, $45.1\times10^{3}$ | 600-711 | tritium | bulk | [!cite](Ohira1989Li2O) | Unirradiated single-crystal Li$_2$O equilibrated with reduced tritium gas. |
| `Tanifuji1987` | $1.16\times10^{-5}$, $101\times10^{3}$ | 573-950 | tritium | bulk | [!cite](Tanifuji1987Li2O) | Tritium release from neutron-irradiated single-crystal Li$_2$O particles analyzed with a spherical diffusion model. |
| `Kurasawa1991` | $2.0\times10^{-7}$, $81.7\times10^{3}$ | 723.15-1093.15 | tritium | effective | [!cite](Kurasawa1991Li2O) | In-situ tritium release interpretation for single-crystal Li$_2$O under sweep-gas chemistry effects. |
| `Terai1988Grain` | $1.27\times10^{-9}$, $54.9\times10^{3}$ | 633.15-873.15 | tritium | bulk | [!cite](Terai1988TTTExLi2O) | Grain diffusivity from TTTEx polycrystalline Li$_2$O analysis under $\Phi = 10^{8}$ n/cm$^2$/s irradiation. |
| `Terai1988GrainBoundary` | $1.61\times10^{-2}$, $95.1\times10^{3}$ | 633.15-873.15 | tritium | grain boundary | [!cite](Terai1988TTTExLi2O) | Grain-boundary diffusivity from TTTEx polycrystalline Li$_2$O analysis under $\Phi = 10^{8}$ n/cm$^2$/s irradiation. |
| `Bruning1982` | $2.66\times10^{-7}$, $81.7\times10^{3}$ | 850-1150 | tritium | bulk | [!cite](Bruning1982) | Neutron-irradiated single-crystal Li$_2$O spheres (0.8-2.5 mm radius, floating-zone grown), isothermal release into dry helium analyzed with a spherical diffusion model with the sphere radius. For single crystals the bulk and effective diffusivities are the same. Published as eq. (4), $\ln D = -5.93 - 9.83\times10^{3}/T$ with $D$ in cm$^2$/s, hence $D_0 = e^{-5.93}$ cm$^2$/s and $E_a = 9.83\times10^{3}~\text{K} \times R$. |
| `Billone1992` | $4.03\times10^{-6}$, $95.1\times10^{3}$ | 573.15-1173.15 | tritium | bulk | [!cite](Billone1992TIARA) | Best fit to the single-crystal lattice diffusivities of Guggi et al., Tanifuji et al. and Quanci used in the TIARA code, in good agreement with them over 300-900 $^\circ$C. Published as eq. (1), $D = 4.03\times10^{-2} \exp(-95.1~\text{kJ/mol}/RT)$ cm$^2$/s. |
| `Kudo1985Fluence5e15` | $3.98\times10^{-9}$, $71.6\times10^{3}$ | 580-670 | tritium | bulk | [!cite](Kudo1985Li2O) | Li$_2$O crystal powder (about 10 $\mu$m particles) irradiated to $5.4\times10^{15}$ n/cm$^2$ at about 320 K, isothermal HTO release under vacuum analyzed with a spherical diffusion model with the particle radius. Table 3: $\log_{10} D_0 = -4.4 \pm 0.6$ ($D_0$ in cm$^2$/s), $Q = 71.6 \pm 6.7$ kJ/mol. |
| `Kudo1985Fluence8e16` | $7.94\times10^{-9}$, $77.4\times10^{3}$ | 590-680 | tritium | bulk | [!cite](Kudo1985Li2O) | As `Kudo1985Fluence5e15`, irradiated to $8.1\times10^{16}$ n/cm$^2$. Table 3: $\log_{10} D_0 = -4.1 \pm 0.5$, $Q = 77.4 \pm 5.6$ kJ/mol. |
| `Kudo1985Fluence9e17` | $1.26\times10^{-8}$, $81.1\times10^{3}$ | 570-680 | tritium | bulk | [!cite](Kudo1985Li2O) | As `Kudo1985Fluence5e15`, irradiated to $8.9\times10^{17}$ n/cm$^2$. Table 3: $\log_{10} D_0 = -3.9 \pm 0.6$, $Q = 81.1 \pm 7.5$ kJ/mol. |
| `Kudo1985Pellet` | $3.98\times10^{-3}$, $154.1\times10^{3}$ | 570-690 | tritium | effective | [!cite](Kudo1985Li2O) | Sintered Li$_2$O pellet (76.5% of the theoretical density, 4.3 $\mu$m average grain radius) irradiated to $5.4\times10^{15}$ n/cm$^2$, isothermal HTO release under vacuum; the diffusion length used is not stated. Table 3: $\log_{10} D_0 = 1.6 \pm 0.8$, $Q = 154.1 \pm 8.9$ kJ/mol. |
| `Katsuta1983Hydrogen` | $6.6\times10^{-14}$, $34\times10^{3}$ | 850-1060 | protium | bulk | [!cite](Katsuta1983Li2O) | Sintered Li$_2$O pellets (type M, 83.6% of the theoretical density, 1.4-2.25% LiOH in the starting powder) equilibrated with H$_2$, hot extraction analyzed with a spherical diffusion model with the particle radius from the specific surface area (2.6 $\mu$m). $E_a$ as stated in the text; $D_0$ fitted to the line of fig. 5. |
| `Katsuta1983Deuterium` | $1.08\times10^{-13}$, $40\times10^{3}$ | 850-1030 | deuterium | bulk | [!cite](Katsuta1983Li2O) | As `Katsuta1983Hydrogen`, equilibrated with D$_2$. |

Note that the models are not interchangeable descriptions of the same specimen.
They reflect different combinations of material microstructures and irradiation damage.

`Kurasawa1991` and `Bruning1982` are independent measurements on single-crystal Li$_2$O, but they
are very close: they have the same activation energy, and the prefactor of `Bruning1982` is
about 1.3 times larger. `Billone1992` is a fit to single-crystal data that include those of
`Tanifuji1987`, which it closely follows. The models `Bruning1982` and the LiAlO$_2$ model of the
same paper are named after the year of the symposium where the work was presented; the proceedings
were published in 1983.

The `Kudo1985` correlations are the revised Arrhenius parameters of table 3 of
[!cite](Kudo1985Li2O) for T$^+$ diffusion in neutron-irradiated Li$_2$O, one per fluence and one
for a sintered pellet. Their fig. 2 shows the data and fits as open circles and line 1
($5.4\times10^{15}$ n/cm$^2$ powder), triangles and line 2 ($8.1\times10^{16}$ n/cm$^2$), squares
and line 3 ($8.9\times10^{17}$ n/cm$^2$), and filled circles and line 4 (pellet). The authors apply
the diffusion analysis only above 570 K, where the release is no longer limited by the decomposition
of LiOT at the surface; the temperature ranges are those of the data on the solid lines of fig. 2,
rounded outward to 10 K. They found no significant effect of the neutron fluence on the
diffusivity. They attribute the higher activation energy of the pellet to the diffusion of HTO
along the grain boundaries in addition to T$^+$ diffusion, so `Kudo1985Pellet` is listed as an
effective diffusivity.

The `Katsuta1983` prefactors were obtained by fitting the lines of fig. 5 of
[!cite](Katsuta1983Li2O), traced from a 600 dpi scan, with the activation energies stated in the
text (a free fit of the traced lines gives 33.7 and 39.3 kJ/mol). The temperature ranges are those
of the plotted data, rounded outward to 10 K.

!media plot_li2o_review_models.py
       image_name=li2o_diffusivity_models.png
       style=width:80%;margin-bottom:2%;margin-left:auto;margin-right:auto
       id=li2o_diffusivity_models_figure
       caption=Comparison of the implemented Li$_2$O hydrogen isotope diffusivity models from [li2o_diffusivity_models_table], each drawn over its documented temperature range for the isotope it was measured for, with one panel per kind of specimen and the same axes in all panels. Solid lines are bulk diffusivities, dashed lines effective diffusivities and the dotted line a grain-boundary diffusivity.

## Behavior when outside of range of validity

The [!param](/Materials/TritiumDiffusivityLi2O/validity_action) parameter sets what TMAP8 does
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

The following block computes the protium diffusivity from the tritium model `Ohira1989` with the
default classical isotope scaling, and provides both the regular and the AD material property.

```
[Materials]
  [li2o_diffusivity]
    type = TritiumDiffusivityLi2O
    temperature = temperature
    model = Ohira1989
    isotope = H
  []
[]
```

!syntax parameters /Materials/TritiumDiffusivityLi2O

!syntax inputs /Materials/TritiumDiffusivityLi2O

!syntax children /Materials/TritiumDiffusivityLi2O

!bibtex bibliography
