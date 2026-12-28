# TritiumSolubilityFLiBe

!syntax description /Materials/TritiumSolubilityFLiBe

## Overview

`TritiumSolubilityFLiBe` provides the solubility of hydrogen isotopes in molten FLiBe (2LiF-BeF$_2$).
It creates a Real-valued and an AD-Real-valued material property.
The solubility follows Henry's law,

!equation
C = K_H P,

where $C$ is the concentration of dissolved H$_2$, D$_2$ or T$_2$ in molecules/m$^3$, $P$ is the partial pressure of the gas in Pa, and $K_H$ is the solubility in molecules/m$^3$/Pa.
Multiply $K_H$ by 2 to get a concentration of hydrogen isotope atoms.

!alert warning title=This is not a Sieverts' law solubility
Other solubility materials in TMAP8, such as [TritiumSolubilityLi2O.md], use Sieverts' law, $C = K_s P^{1/2}$, in atoms/m$^3$/Pa$^{1/2}$.
Do not use $K_H$ in an equation that contains $P^{1/2}$.
[SolubilityRatioMaterial.md] compares $C/K$ on the two sides of an interface.
It is thus correct only if both sides follow the same law, and not for an interface between FLiBe and a metal that follows Sieverts' law.

[EquilibriumBC.md] with `p = 1` and [InterfaceSorption.md] with `n_sorption = 1` apply Henry's law.
These objects take a pre-exponential factor and an activation energy as input, and do not read the material property.
The $K_H$ of `Malinauskas1974` contains a factor $1/T$, so the activation energy in [flibe_solubility_models_table] is not the activation energy of $K_H$.

The [!param](/Materials/TritiumSolubilityFLiBe/prefactor_scaling) and [!param](/Materials/TritiumSolubilityFLiBe/activation_energy_scaling) parameters multiply the pre-exponential factor and the activation energy in [flibe_solubility_models_table].
Both default to 1, which gives the model as published.

## Implemented Models

You must select a [!param](/Materials/TritiumSolubilityFLiBe/model).
There is no default, and TMAP8 does not recommend one of the models.
The two models differ by a factor of about 1000 at 873 K.
The cause of this difference is not known.

!table id=flibe_solubility_models_table caption=Implemented FLiBe Henry's law solubility models. $N_a$ is the Avogadro number.
| Enum | Expression (molecules/m$^3$/Pa) | Value at 873 K | Isotope | Basis | Validity range (K) | Reference |
| :- | :- | :- | :- | :- | :- | :- |
| `Malinauskas1974` | $N_a K_c / (RT)$, $K_c = 0.407 \exp(-36.6 \times 10^3/RT)$ | $2.2 \times 10^{17}$ | H and D, combined | Direct gas uptake (saturation and stripping) | 773-973 | [!cite](Malinauskas1974FLiBe) |
| `Nakamura2015` | $N_a\, 6.57 \times 10^2 \exp(-104.8 \times 10^3/RT)$ | $2.1 \times 10^{20}$ | H | Permeation, as permeability divided by diffusivity | 773.15-873.15 | [!cite](Nakamura2015FLiBe) |

### Malinauskas1974

[!cite](Malinauskas1974FLiBe) report the Ostwald coefficient $K_c$, which is the ratio of the gas concentration in the salt to the gas concentration in the gas phase.
For an ideal gas, $K_H = K_c / (RT)$ in mol/m$^3$/Pa.
The coefficients of the published correlation were not available for this implementation.
[!cite](Lunn2026FLiBe) tabulate its values: $10^3 K_c$ = 1.36, 2.60 and 4.39 at 773, 873 and 973 K.
TMAP8 uses the Arrhenius expression that passes through the first and last values.
It gives $10^3 K_c$ = 2.61 at 873 K.

The preliminary data of the same authors are in [!cite](ORNL4832): $10^3 K_c$ = 1.13, 3.17 and 3.87 for H$_2$ at 773, 873 and 973 K, and 2.74 and 4.17 for D$_2$ at 873 and 973 K.
The model agrees with these data to about 20%.
The authors found no isotope effect within the uncertainty of the data, and measured no tritium.

### Nakamura2015

[!cite](Nakamura2015FLiBe) measured a permeation flux that is proportional to the H$_2$ pressure between $10^5$ and $6 \times 10^5$ Pa at 773 and 823 K, and concluded that Henry's law applies.
At 873 K they measured only one pressure in this range.
They did not use their data at $10^4$ Pa, which are above the linear trend.
The product of the reported diffusivity and solubility is 4% lower than the permeability that the paper reports separately.
The paper uses both $j_H$ and $j_{H_2}$ for the flux.
TMAP8 interprets the solubility in moles of H$_2$, as in the definition of the permeability in the paper.
If the paper uses moles of H atoms, the solubility in molecules is lower by a factor of 2.

## Sources that are not implemented

The solubility of [!cite](Calderoni2008FLiBe), $7.892 \times 10^{-2} \exp(-35.403 \times 10^3/RT)$, is not implemented because its units cannot be determined from the paper.
The paper gives the units as mol/m$^3$/Pa.
However, it defines the solubility with a flux proportional to $P^{1/2}$ (its Eq. (2)), which requires mol/m$^3$/Pa$^{1/2}$, and it reports that the measurements confirm this pressure dependence.
Neither interpretation agrees with all the data in Fig. 2 of the paper.
With the coefficients of the paper and a salt thickness of 8.1 mm, the $P^{1/2}$ equation gives a flux that is 7 to 44 times lower than the data.
A flux proportional to $P$ is within a factor of about 2 of the data between 170 and 1210 Pa, but is 3 to 4 times lower than the data below 120 Pa, because it does not have the measured pressure dependence.
These factors come from values read from the figure.
[!cite](Lunn2026FLiBe) also report this problem.

The solubility of HF and DF in FLiBe is a different quantity and must not be used for H$_2$, D$_2$ or T$_2$.

## Behavior when outside of range of validity

The [!param](/Materials/TritiumSolubilityFLiBe/validity_action) parameter sets what TMAP8 does when a model is evaluated at a temperature outside its documented range:

- `ignore`: nothing happens and the model is silently extrapolated.
- `warning` (default): the simulation continues.
  MOOSE records each out-of-range evaluation and prints a summary in the "Warnings History" table at the end of the run.
- `error`: the run stops with a message that gives the model, the temperature, the range, the isotope, and the measurement basis.

!syntax parameters /Materials/TritiumSolubilityFLiBe

!syntax inputs /Materials/TritiumSolubilityFLiBe

!syntax children /Materials/TritiumSolubilityFLiBe

!bibtex bibliography
