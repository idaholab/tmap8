# TritiumSolubilityLithium

!syntax description /Materials/TritiumSolubilityLithium

## Overview

`TritiumSolubilityLithium` computes the Sieverts solubility $K_s$ of hydrogen isotopes in liquid
lithium, provided as both a regular Real- and an AD-Real-valued material property, such that

!equation
C = K_s P^{1/2},

where $C$ is the concentration of the dissolved hydrogen isotope in atoms/m$^3$, $P$ the partial
pressure of the diatomic gas Q$_2$ in Pa, and $K_s$ the solubility in atoms/m$^{3}$/Pa$^{1/2}$. All
implemented models have the form

!equation
K_s = N_{Li}(T)\, f_{A}\, X_0 \exp\left(-\frac{f_{E} E_a}{RT}\right),

where $X_0$ is the pre-exponential factor of the atom ratio Q/Li in Pa$^{-1/2}$, $E_a$ the
activation energy in J/mol, $R$ the ideal gas constant from
[PhysicalConstants](source/utils/TMAP8PhysicalConstants.md), $T$ the temperature in K, and
$N_{Li}(T)$ the number density of lithium atoms (see [#density]). The activation energies are
negative: the hydrogen isotope solubility in liquid lithium decreases as the temperature increases.
The scaling factors $f_A \geq 0$ and $f_E$ are set with the
[!param](/Materials/TritiumSolubilityLithium/prefactor_scaling) and
[!param](/Materials/TritiumSolubilityLithium/activation_energy_scaling) parameters and default to 1.

## Implemented Models

!table id=lithium_solubility_models_table caption=Implemented liquid lithium hydrogen isotope solubility models. The published forms use the units of the source; $X_0$ (Pa$^{-1/2}$) and $E_a$ (kJ/mol) are the coefficients used by TMAP8 after the conversion described in [#conversion]. Quantities marked with \* are not documented.
| Enum | Published form | $X_0$, $E_a$ in TMAP8 | Temperature range (K) | Pressure range (Pa) | Isotope | Reference |
| :- | :- | :- | :- | :- | :- | :- |
| `Veleckis1974` | $\ln K'$ (atm$^{-1/2}$) $= -6.498 + 6182/T$, $K' = N_{LiH}/\sqrt{P}$ (dilute limit) | $4.733\times10^{-6}$, $-51.40$ | 983.15-1176.15 | 66.7-$1.013\times10^{5}$ | H | [!cite](Veleckis1974Lithium), Eq. (24) |
| `Katsuta1977` | $\log_{10} K_T$ (Pa$^{1/2}$/(H/Li)) $= 4.92 - 2.32\times10^{3}/T$ | $1.202\times10^{-5}$, $-44.42$ | 741.15-909.15 | \* | H | [!cite](Katsuta1977Lithium), Eq. (4) |
| `Smith1979Hydrogen` | $\ln K_s$ (torr$^{1/2}$/mole fraction) $= 9.842 - 6242/T$ | $4.605\times10^{-6}$, $-51.90$ | 973.15-1273.15 | 13.3-$1.013\times10^{5}$ | H | [!cite](Smith1979Lithium), Eq. (3) |
| `Smith1979Deuterium` | $\ln K_s$ (torr$^{1/2}$/mole fraction) $= 9.515 - 5644/T$ | $6.386\times10^{-6}$, $-46.93$ | 973.15-1273.15 | 13.3-$1.013\times10^{5}$ | D | [!cite](Smith1979Lithium), Eq. (4) |
| `Smith1979Tritium` | $\ln K_s$ (torr$^{1/2}$/mole fraction) $= 9.226 - 5085/T$ | $8.526\times10^{-6}$, $-42.28$ | 973.15-1273.15 | 13.3-$1.013\times10^{5}$ | T | [!cite](Smith1979Lithium), Eq. (5) |
| `Fukada2005` | $K$ ((H/Li)/Pa$^{1/2}$) $= 4.80\times10^{-6} \exp(51.4\,\text{kJ/mol}/RT)$ (corrected) | $4.80\times10^{-6}$, $-51.4$ | 773.15-923.15 | \* | H | [!cite](Fukada2005Lithium), Eq. (11) |
| `Fukada2005Refit` | $K$ ((H/Li)/Pa$^{1/2}$) $= 9.175\times10^{-6} \exp(47.3\,\text{kJ/mol}/RT)$ | $9.175\times10^{-6}$, $-47.3$ | 773.15-923.15 | \* | H | Refit of Fig. 5 of [!cite](Fukada2005Lithium) |

Notes on the models:

- `Veleckis1974` is the dilute-solution limit of the Li-LiH isotherms measured at 710-903 $^\circ$C and
  0.5-760 torr. [!cite](Veleckis1974Lithium) state that it reproduces their full solution model
  within 1% for $N_{LiH} = 0.01$.
- `Katsuta1977` was measured on dilute solutions equilibrated with hydrogen through a Nb membrane;
  the temperature range is that of the isotherms of their Fig. 3 (468-636 $^\circ$C). Pressures were
  measured with gauges spanning 1.33 mPa to 0.13 kPa, but the range is not documented as a
  validity range, so it is not checked. It agrees with `Smith1979Hydrogen` extrapolated to the same
  temperatures within 12% at 825 K and 22% at 741 K, and is quoted as
  $1.2\times10^{-5}\exp(44400/RT)$ in [!cite](Moriyama1995LiquidMetals).
- `Smith1979Hydrogen`, `Smith1979Deuterium` and `Smith1979Tritium` were measured at 700-1000 $^\circ$C and
  0.1-760 torr in the Sieverts region (mole fraction of LiQ below about 0.1). The same correlations
  are quoted as $K_s = 4.6\times10^{-6}\exp(51900/RT)$, $6.4\times10^{-6}\exp(46900/RT)$ and
  $8.5\times10^{-6}\exp(42300/RT)$ (atom fraction/Pa$^{1/2}$) in
  [!cite](Moriyama1995LiquidMetals), which matches the conversion used here. `Smith1979Hydrogen`
  agrees with `Veleckis1974` within a few percent over their common range. The Sieverts constants
  $\sqrt{P}/N$ of [!cite](Smith1979Lithium) increase with the isotope mass, so the solubilities
  decrease with it: $K_{s,H} > K_{s,D} > K_{s,T}$.
- `Fukada2005` and `Fukada2005Refit` are discussed in the alert below.

!alert warning title=Correction of the solubility of [!cite](Fukada2005Lithium)
Eq. (11) and the label of Fig. 5 of [!cite](Fukada2005Lithium) give
$K = 0.480\exp(-51.4\,\text{kJ/mol}/R_gT)$ (H/Li)/Pa$^{0.5}$. This expression is about 50 times
lower than the data points of their Fig. 5 at 800 K and increases with temperature, whereas the
data and the plotted Sieverts line of Veleckis et al. decrease with temperature. The `Fukada2005`
model uses the corrected form $4.80\times10^{-6}\exp(+51.4\,\text{kJ/mol}/RT)$, which is the most
likely actual form of the reported fit: it reproduces the five data points of Fig. 5 with a root
mean square percentage error (RMSPE) of 23%. It is also, within 1.4% at all temperatures, the
dilute-limit correlation of `Veleckis1974` ($4.733\times10^{-6}\exp(+51.40\,\text{kJ/mol}/RT)$),
which is the Sieverts line plotted in Fig. 5. Eq. (11) may therefore describe that line rather
than an independent fit of the new data, which [!cite](Fukada2005Lithium) report to be
consistent with Veleckis et al. The `Fukada2005Refit` model,
$9.175\times10^{-6}\exp(+47.3\,\text{kJ/mol}/RT)$, is a least-squares fit of $\ln K$ against
$1/T$ to the five digitized data points of Fig. 5, provided for TMAP8, with an RMSPE of 25%. The
scatter of the five points (a factor of about 3) is larger than the difference between the two
fits.

!media plot_lithium_review_models.py
       image_name=lithium_solubility_models.png
       style=width:80%;margin-bottom:2%;margin-left:auto;margin-right:auto
       id=lithium_solubility_models_figure
       caption=Comparison of the implemented liquid lithium hydrogen isotope solubility models from [lithium_solubility_models_table], each drawn over its documented temperature range, with natural lithium. The markers are the data of Fig. 5 of [!cite](Fukada2005Lithium), digitized in TMAP8 and converted with the same lithium atom density.

## Conversion of the published correlations id=conversion

Most correlations are published as the inverse of a solubility, $K = \sqrt{P}/x$, with $x$ the
mole fraction of LiQ or the atom ratio Q/Li, and the pressure in torr or atm. For
`Smith1979*`, for example, $\ln K = A - B/T$ with $K$ in torr$^{1/2}$ per mole fraction, so

!equation
x = \frac{\sqrt{P_{torr}}}{\exp(A - B/T)} = X_0 \exp\left(-\frac{E_a}{RT}\right)\sqrt{P},
\qquad
X_0 = \frac{e^{-A}}{\sqrt{133.322}},
\qquad
E_a = -B R,

with $P$ in Pa. The torr is converted exactly as 1 torr = 101325/760 Pa, `torr_to_Pa` in
[PhysicalConstants](source/utils/TMAP8PhysicalConstants.md). `Veleckis1974` is converted in the
same way, with its pressure in atm, and `Katsuta1977` with its decimal logarithm converted to a
natural logarithm. In the implementation, the published coefficients are kept, and $X_0$ and $E_a$
are derived from them in the code.

In the Li-LiQ pseudo-binary, the mole fraction of LiQ is
$N_{LiQ} = n_{LiQ}/(n_{Li,free} + n_{LiQ}) = n_Q/n_{Li}$, with $n_{Li}$ the total amount of
lithium, so it equals the atom ratio Q/Li exactly. The concentration is then
$C = N_{Li}(T)\, x$, with $N_{Li}$ the number density of all lithium atoms, which assumes that the
dissolved hydrogen does not change the molar volume of lithium.

## Lithium atom density id=density

The atom density is $N_{Li}(T) = \rho(T) N_A / M_{Li}$, with $N_A$ the Avogadro number,
$M_{Li}$ the molar mass of lithium set with
[!param](/Materials/TritiumSolubilityLithium/lithium_molar_mass) (default 6.941 g/mol, natural
lithium), and $\rho$ the density of liquid lithium recommended in the APEX database
[!citep](Sze1999APEX), from [!cite](Ohse1985AlkaliMetals):

!equation
\rho(T) = 278.5 - 0.04657\,T + 274.6 \left(1 - \frac{T}{3500}\right)^{0.467},

in kg/m$^3$, for 455-1500 K. It gives 510.7, 484.5 and 448.3 kg/m$^3$ at 500, 800 and 1200 K
($N_{Li} = 4.431$, 4.204 and $3.890\times10^{28}$ atoms/m$^3$). The density is not checked against
its range, which contains the temperature ranges of all the solubility models. The density
correlation is for natural lithium; for $^6$Li-enriched lithium, only the molar mass is changed,
which neglects the small isotope effect on the molar volume.

## Modeling Scope

- +Dilute (Sieverts) region only.+ The correlations hold for mole fractions of LiQ below about 0.1
  [!citep](Smith1979Lithium). Because the solubility in lithium is large, this limit is reached at
  low pressures: with `Smith1979Hydrogen` at 973 K, the mole fraction reaches 0.1 at about 10 torr
  (1.3 kPa) and the Sieverts law gives 0.9 at 760 torr. The documented pressure ranges are the
  ranges of the experiments, which include the Li-LiQ two-phase plateau, and the material does not
  check the concentration. The user must check that the concentrations of the simulation remain
  dilute; the Li-LiQ plateau and the precipitation of LiQ are not modeled.
- +Isotopes dissolve independently.+ In the Sieverts region, each isotope follows its own Sieverts
  law [!citep](Smith1979Lithium). For a mixture, use one material per isotope with the Q$_2$ partial
  pressure of that isotope. Mixed molecules (HD, HT, DT) are not treated explicitly.
- +Isotope check.+ The [!param](/Materials/TritiumSolubilityLithium/isotope) parameter (default
  `T`) is compared with the isotope the model was measured for, and the `validity_action` applies
  if they differ. No isotope scaling is applied to the solubility; use the `Smith1979*` models for
  measured isotope effects.

## Behavior when outside of range of validity

The [!param](/Materials/TritiumSolubilityLithium/validity_action) parameter sets what TMAP8 does
when a model is evaluated outside its documented temperature range, when the coupled
[!param](/Materials/TritiumSolubilityLithium/pressure) is outside its documented pressure range
(if the model has one), or when the requested isotope differs from the measured one:

- `ignore`: nothing happens and the model is silently extrapolated.
- `warning` (default): the simulation continues, and each out-of-range evaluation is recorded in
  MOOSE's solution-invalidity system and summarized at the end of the run. An isotope mismatch,
  which is checked once at construction, is reported as a warning.
- `error`: the run stops with a message giving the model, the offending value and the documented
  range.

The pressure is only used to check the documented range; the check is skipped if it is not
provided.

!syntax parameters /Materials/TritiumSolubilityLithium

!syntax inputs /Materials/TritiumSolubilityLithium

!syntax children /Materials/TritiumSolubilityLithium

!bibtex bibliography
