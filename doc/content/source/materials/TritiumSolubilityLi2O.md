# TritiumSolubilityLi2O

!syntax description /Materials/TritiumSolubilityLi2O

## Overview

`TritiumSolubilityLi2O` provides reduced-species hydrogen isotope solubility $K_s$ for
Li$_2$O, derived from multiple available sources in the literature. For convenience and
use in a variety of simulation configurations, this class creates both a Real- and AD-Real-valued
material property from the same Material object. The current implementation targets reduced
gas-species hydrogen isotope dissolution behavior represented with a Sieverts-law type
coefficient,

!equation
C = K_s P^{1/2},

where $C$ is the concentration of hydrogen isotope in Li$_2$O in atoms/m$^3$, $P$ is the partial
pressure of the gas in Pa, and $K_s$ is the solubility in atoms/m$^{3}$/Pa$^{1/2}$ provided by
the selected literature model. It has the Arrhenius form

!equation
K_s = f_{A}\, K_0 \exp\left(-\frac{f_{E} E_a}{RT}\right),

where $K_0 = N(T) X_0$ is the pre-exponential factor in atoms/m$^{3}$/Pa$^{1/2}$, $X_0$ is the
pre-exponential factor of the dissolved amount per basis unit in Pa$^{-1/2}$, $N(T)$ is the number
density of the basis units of the model (lattice atoms or Li$_2$O formula units, see
[li2o_solubility_models_table]), $E_a$ is the activation energy in J/mol, $R$ is the ideal gas
constant (its value is provided by [PhysicalConstants](source/utils/TMAP8PhysicalConstants.md)), and
$T$ is the temperature in K. A positive $E_a$ means that the solubility increases with temperature
(endothermic dissolution), as in all the implemented models.
The $f_i$ terms are scaling parameters defined below.

Note that the literature does not necessarily report the solubility with the convention used above.
For example, [!cite](Ohira1989Li2O) reports the inverse of a solubility, for a pressure in atm and
per lattice atom, while [!cite](Katsuta1983Li2O) and [!cite](Billone1992TIARA) report it per
Li$_2$O molecule. TMAP8, therefore, converts these models to the consistent definition above, as
described in [this subsection](#conversion) and [the next one](#conversion-per-molecule).

## Hydrogen Isotope

The [!param](/Materials/TritiumSolubilityLi2O/isotope) parameter selects the hydrogen isotope
(`H`, `D` or `T`) the solubility is requested for. If it is not provided, the isotope the selected
model was measured for is used, and a warning says so. This warning is emitted once per material
object, so it can appear several times. Each model records the isotope it was measured for (see
[li2o_solubility_models_table]).

Unlike the diffusivity, the solubility has no classical isotope scaling, so a model requested for
another isotope than the one it was measured for is used unchanged (an isotope factor of 1), and the
`validity_action` applies, with a message naming both isotopes. Where the isotope dependence has
been measured, select the model of the requested isotope instead: [!cite](Ohira1989Li2O) state in their text an
isotope effect $K(\text{H})/K(\text{T}) = 15.7$ for their inverse Sieverts' constant
$K = \sqrt{P_{atm}}/X$, i.e., tritium is the more soluble isotope (the implemented fits
`Ohira1989Hydrogen` and `Ohira1989Tritium` give a ratio of 14.4-14.8 over 583-963 K), while the protium solubility of [!cite](Katsuta1983Li2O) is only about 1.2
times the deuterium solubility at 873 K (`Katsuta1983Hydrogen` and `Katsuta1983Deuterium`).

## Scaling the Model Parameters

The pre-exponential factor and the activation energy of the selected model can be scaled with the
[!param](/Materials/TritiumSolubilityLi2O/prefactor_scaling) ($f_{A} \geq 0$) and
[!param](/Materials/TritiumSolubilityLi2O/activation_energy_scaling) ($f_{E}$) parameters to explore, for example, the
sensitivity of a simulation to the uncertainty of a correlation, or to represent a specimen that
differs from the one measured in the literature.
Both parameters default to 1, which gives the model as published.

## Modeling Scope

The Li$_2$O literature does not currently support treating all reported chemistry as one scalar solubility model.

Two regimes need to stay distinct:

1. Reduced-species hydrogen isotope dissolution and transport.
   This is the regime targeted by this implementation of `TritiumSolubilityLi2O`.

2. Oxidized LiOH/LiOT solution chemistry.
   This regime matters for inventory and release at higher hydrogen isotope content, but it is not implemented here.

## Implemented Models

The implemented solubility models are summarized in [li2o_solubility_models_table] and plotted in
[li2o_solubility_models_figure].

!table id=li2o_solubility_models_table caption=Implemented Li$_2$O reduced-species hydrogen isotope solubility models, converted from the published correlations as described below. The models use the ideal gas constant provided by [PhysicalConstants](source/utils/TMAP8PhysicalConstants.md). $N_{at}(T)$ is the temperature-dependent number density of all lattice atoms (Li and O) defined to [convert the solubility model](#conversion), and $N_{at}(T)/3$ the number density of Li$_2$O formula units.
| Enum | Expression used in TMAP8 | Property units | Validity range (K) | Measured isotope | Basis | Reference | Notes |
| :- | :- | :- | :- | :- | :- | :- | :- |
| `Ohira1989Tritium` | $K_{s,T} = N_{at}(T)\, 2.28 \times 10^{-4}\exp(-24.70\times10^3/RT)$ | atoms/m$^{3}$/Pa$^{1/2}$ | 583-963 K | tritium | lattice atom | [!cite](Ohira1989Li2O) | Reduced-species tritium dissolution in single-crystal Li$_2$O |
| `Ohira1989Hydrogen` | $K_{s,H} = N_{at}(T)\, 1.47 \times 10^{-5}\exp(-24.33\times10^3/RT)$ | atoms/m$^{3}$/Pa$^{1/2}$ | 476-963 K | protium | lattice atom | [!cite](Ohira1989Li2O) | Reduced-species hydrogen dissolution in single-crystal Li$_2$O |
| `Katsuta1983Hydrogen` | $K_{s,H} = \frac{N_{at}(T)}{3}\, 2.58 \times 10^{-6}\exp(-16.0\times10^3/RT)$ | atoms/m$^{3}$/Pa$^{1/2}$ | 780-930 K | protium | Li$_2$O molecule | [!cite](Katsuta1983Li2O) | Sintered pellets (83.6% of the theoretical density) equilibrated with H$_2$ at about 36 kPa |
| `Katsuta1983Deuterium` | $K_{s,D} = \frac{N_{at}(T)}{3}\, 3.33 \times 10^{-6}\exp(-19.0\times10^3/RT)$ | atoms/m$^{3}$/Pa$^{1/2}$ | 820-960 K | deuterium | Li$_2$O molecule | [!cite](Katsuta1983Li2O) | As `Katsuta1983Hydrogen`, with D$_2$ |
| `Billone1992` | $K_{s} = \frac{N_{at}(T)}{3}\, 7.1 \times 10^{-6}\exp(-16.63\times10^3/RT)$ | atoms/m$^{3}$/Pa$^{1/2}$ | 473-973 K | tritium | Li$_2$O molecule | [!cite](Billone1992TIARA) | TIARA correlation of the single-crystal data of [!cite](Kudo1991Li2O), for a hydrogen partial pressure below about 200 Pa only |

!alert warning title=Inconsistency in temperature range for `Ohira1989Hydrogen` in [!cite](Ohira1989Li2O).
In [!cite](Ohira1989Li2O), the text above Eq. (3) states that the upper temperature of the range of validity of the hydrogen solubility is 596 K, but Fig. (3) of the same paper shows values up to approximately 963 K (as for tritium). In this implementation, we therefore use the value from the figure (i.e., 963 K) and assume that the upper limit in the text is a typo.

!media plot_li2o_review_models.py
       image_name=li2o_solubility_models.png
       style=width:80%;margin-bottom:2%;margin-left:auto;margin-right:auto
       id=li2o_solubility_models_figure
       caption=Comparison of the implemented Li$_2$O hydrogen isotope solubility correlations from [li2o_solubility_models_table].

The models differ widely. At 876 K and a hydrogen isotope pressure of 20 Pa, the atom fraction of
`Ohira1989Tritium` is $3.4\times10^{-5}$, about 30 times the single-crystal tritium solubility
measured at the same temperature and pressure by [!cite](Kudo1991Li2O), from the same group,
$1.1\times10^{-6}$ (also an atom fraction), which `Billone1992` reproduces: $3.24\times10^{-6}$
per Li$_2$O molecule, or $1.08\times10^{-6}$ per lattice atom. [!cite](Billone1992TIARA)
chose these single-crystal results over the higher powder results of the same work for the TIARA
code. The `Katsuta1983` models were measured at pressures about three orders of magnitude higher, in
sintered pellets.

The oxidized LiOH-in-Li$_2$O solution chemistry of [!cite](Tetenbaum1985LiOHInLi2O) and
[!cite](Billone1992TIARA), which depends on the moisture pressure, is not implemented here yet.

## Conversion of the O'Hira et al. correlations id=conversion

The correlations of [!cite](Ohira1989Li2O) are not reported in the form needed by TMAP8, and have
been converted. The paper defines the Sieverts' constant as

!equation
K = \frac{\sqrt{P_{atm}}}{X},

where $P_{atm}$ is the gas pressure in atm and $X = n_{H} / (n_{Li} + n_{O} + n_{H})$ is the atom
fraction of hydrogen isotope in the solid. It is therefore the *inverse* of a solubility, expressed
per total lattice atom and for a pressure in atm. The reported fits are

!equation
\log_{10} K = \frac{a}{T} + b,

with $K$ in atm$^{1/2}$ and $T$ in K, where $a = 1271 \pm 46$ K and $b = 2.33 \pm 0.07$ for hydrogen
(476-963 K), and $a = 1290 \pm 81$ K and $b = 1.14 \pm 0.11$ for tritium (583-963 K). Inverting the
definition of $K$ gives

!equation
X = 10^{-b}\,10^{-a/T}\sqrt{P_{atm}}.

The volumetric concentration is

!equation
C = N_{at}(T) X,

where $N_{at}(T)$ is the temperature-dependent number density of all lattice atoms (Li and O).
Because $X = n_H/(n_{Li} + n_O + n_H)$, the exact relation is

!equation
C = N_{at}(T) \frac{X}{1 - X},

so $C = N_{at}(T) X$ assumes $X \ll 1$ (i.e., $n_H \ll n_{Li} + n_O$).
Over the validity ranges, $X \lesssim 3.3\times10^{-3}$ at 1 atm (tritium at 963 K), and
$X$ scales with $\sqrt{P_{atm}}$ (about 1% at 9 atm), so the relative error of the approximation, about $X$, is well below the
uncertainty of the fit.
Therefore,

!equation
C = K_s \sqrt{P},
\qquad
K_s = N_{at}(T)\, X_0 \exp\left(-\frac{E_a}{RT}\right),
\qquad
X_0 = \frac{10^{-b}}{\sqrt{101325}},
\qquad
E_a = a R \ln(10),

with $C$ in atoms/m$^3$, $P$ in Pa, $K_s$ in atoms/m$^{3}$/Pa$^{1/2}$, $X_0$ in Pa$^{-1/2}$, and
$E_a$ in J/mol.
The number 101325 is the definition of one standard atmosphere in pascals: 1 atm = 101325 Pa exactly (available as
`atm_to_Pa` in [PhysicalConstants](source/utils/TMAP8PhysicalConstants.md)). The pressures in [!cite](Ohira1989Li2O) are in atm and TMAP8 uses
Pa, so $P_{atm} = P/101325$, where $P$ is the pressure in Pa.
This gives $X_0 = 1.47 \times 10^{-5}$ Pa$^{-1/2}$ and $E_a = 24.33$ kJ/mol for
hydrogen, and $X_0 = 2.28 \times 10^{-4}$ Pa$^{-1/2}$ and $E_a = 24.70$ kJ/mol for tritium.
These activation energies agree with the heats of dissolution measured in
[!cite](Ohira1989Li2O), $24.3 \pm 0.9$ kJ/mol for hydrogen and $25.3 \pm 1.2$ kJ/mol for tritium.

The atom density is

!equation
N_{at}(T) = \frac{12}{a_0(T)^3}.

It follows from the anti-fluorite structure of Li$_2$O (space group Fm$\bar{3}$m) [!citep](Zintl1934Li2O),
which has 4 formula units (12 atoms) per cubic unit cell.
The lattice parameter $a_0(T)$ is a weighted linear least-squares fit, using the
quoted uncertainties as weights, to the temperature-dependent lattice constants of Table I of
[!cite](Farley1991Li2O) (293-1603 K):

!equation
a_0(T) = 4.55224 \times 10^{-10} + 1.69514 \times 10^{-14}\, T,

with $a_0$ in m and $T$ in K.
The fit reproduces the tabulated values with a root-mean-square
deviation of 0.01 Å (0.2%), and corresponds to a linear thermal expansion coefficient of about
$3.6 \times 10^{-5}$ K$^{-1}$ near 700 K.
Because of this large thermal expansion, $N_{at}$ decreases by about 5% between 476 K
($1.207 \times 10^{29}$ atoms/m$^3$) and 963 K
($1.145 \times 10^{29}$ atoms/m$^3$), the validity range of [!cite](Ohira1989Li2O).
Using a temperature-dependent $N_{at}$ makes the solubility prefactor weakly temperature dependent,
so the effective activation energy of $K_s$ differs slightly from $E_a$.
At 293 K, the fit gives $a_0 = 4.602$ Å, equivalent to a density of 2.036 g/cm$^3$ with a molar
mass of 29.88 g/mol, which is 1.1% above the theoretical density of 2.013 g/cm$^3$ tabulated in
[!cite](Johnson1988CeramicBreeders).
The temperature dependence of $N_{at}$ was not applied in [!cite](Ohira1989Li2O) and is a modeling choice made in TMAP8.
In the implementation, the coefficients $a$ and $b$ of the paper, the coefficients of $a_0(T)$,
and the number of atoms per unit cell are kept as named constants, and $X_0$ and $E_a$ are derived
from them in the code.

## Conversion of the correlations per Li$_2$O molecule id=conversion-per-molecule

[!cite](Katsuta1983Li2O) and [!cite](Billone1992TIARA) give the dissolved amount $X$ as hydrogen
isotope atoms per Li$_2$O molecule (formula unit). The volumetric concentration is then

!equation
C = \frac{N_{at}(T)}{3} X,

with $N_{at}(T)/3$ the number density of Li$_2$O formula units, from the same lattice parameter
fit as $N_{at}(T)$ (4 formula units per unit cell).

Fig. 3 of [!cite](Katsuta1983Li2O) gives the amount of H or D dissolved in sintered pellets
equilibrated at about 36 kPa (270 torr), which the paper converts to a Sieverts' solubility per
atm$^{1/2}$ by multiplying by $\sqrt{760/270}$ (rounded to 1.7 in the text), with the activation
energies of 16 kJ/mol (H) and 19 kJ/mol (D) stated in the text:

!equation
X = S_0 \exp\left(-\frac{Q}{RT}\right)\sqrt{P_{atm}}.

$S_0$ was fitted to the lines of fig. 3, traced from a 600 dpi scan, with these activation
energies: the amounts at 270 torr have prefactors of $4.89\times10^{-4}$ (H) and
$6.31\times10^{-4}$ (D), hence $S_0 = 8.2\times10^{-4}$ and $1.06\times10^{-3}$ per atm$^{1/2}$.
Conclusion (2) of the paper gives a protium solubility of "about $5\times10^{-5}$
(H-atom/Li$_2$O-molecule$\cdot$atm$^{0.5}$) at 600 $^\circ$C", which is the amount at 270 torr
read from fig. 3 *before* this conversion; the converted value, $9.0\times10^{-5}$, is consistent
with fig. 4 of the same paper and is the one implemented. The temperature ranges are those of the
plotted data (785-926 K for H and 828-951 K for D), rounded outward to 10 K. Fig. 2 of the paper
shows that the amount of dissolved protium follows Sieverts' law between about 7 and 100 kPa at
823 K. Therefore, $X_0 = S_0 / \sqrt{101325}$ Pa$^{-1/2}$ and $E_a = Q$.

Eq. (9) of [!cite](Billone1992TIARA) gives

!equation
S_H = 7.1\, P_{H_2}^{1/2} \exp\left(-\frac{2000}{T}\right)~\text{mppm},

with $P_{H_2}$ in Pa and mppm the mole parts of hydrogen per million moles of Li$_2$O, converted
from the single-crystal data of [!cite](Kudo1991Li2O) at 876 K (603 $^\circ$C), which were measured
in carrier-free T$_2$. Therefore, $X_0 = 7.1\times10^{-6}$ Pa$^{-1/2}$ and
$E_a = 2000~\text{K} \times R = 16.63$ kJ/mol. [!cite](Billone1992TIARA) note a transition in the
data in the hydrogen partial pressure range of 200-5000 Pa ([!cite](Kudo1991Li2O) report a
discontinuity around 1-5 kPa), and retain only the low-pressure branch, because the hydrogen
partial pressure in most in-reactor purge flow experiments is below 200 Pa. The limit is on the hydrogen partial pressure: in the measurements of [!cite](Kudo1991Li2O)
the gas was carrier-free T$_2$ or an HT-H$_2$ mixture, so the partial and total pressures were the same.

!alert note title=Temperature range of `Billone1992`
[!cite](Billone1992TIARA) give no temperature range for eq. (9). The range implemented here,
473-973 K, is that of the measurements of [!cite](Kudo1991Li2O), whose heat of dissolution at
0.3 kPa, $16.5 \pm 2.0$ kJ/mol, the 2000 K term of eq. (9) matches. The magnitude of the
correlation was measured on single crystals at 876 K only.

## Behavior when outside of range of validity

The [!param](/Materials/TritiumSolubilityLi2O/validity_action) parameter sets what TMAP8 does when a model is evaluated
at a temperature outside its documented validity range (the ranges are listed in
[li2o_solubility_models_table]), checked at every evaluation, or for another isotope than the one
it was measured for, checked once at construction:

- `ignore`: nothing happens and the model is silently extrapolated.
- `warning` (default): the simulation continues without stopping, and each out-of-range evaluation is recorded in MOOSE's
  solution-invalidity system and summarized in the "Warnings History" table printed at the end of
  the run, with the number of occurrences per time step. Set
  [!param](/Problem/FEProblem/immediately_print_invalid_solution) to print them as they occur.
  An isotope mismatch is reported as a warning at construction, once per material object (MOOSE
  creates separate objects for elements, faces and neighbors, so it can appear several times).
- `error`: the run stops immediately with a message giving the model, the offending value
  and the documented range.

Extrapolating a correlation beyond the conditions it was fit to can give unphysical values, so
`warning` or `error` is recommended unless the extrapolation is intentional.

!syntax parameters /Materials/TritiumSolubilityLi2O

!syntax inputs /Materials/TritiumSolubilityLi2O

!syntax children /Materials/TritiumSolubilityLi2O

!bibtex bibliography
