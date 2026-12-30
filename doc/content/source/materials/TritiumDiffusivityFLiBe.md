# TritiumDiffusivityFLiBe

!syntax description /Materials/TritiumDiffusivityFLiBe

## Overview

`TritiumDiffusivityFLiBe` provides the diffusivity of hydrogen isotopes in molten FLiBe (2LiF-BeF$_2$).
It creates a Real-valued and an AD-Real-valued material property.
The diffusivity has the Arrhenius form

!equation
D = f_A\, D_0 \exp\left(-\frac{f_E E_a}{RT}\right),

where $D_0$ is the pre-exponential factor in m$^2$/s, $E_a$ is the activation energy in J/mol, $R$ is the ideal gas constant (from [PhysicalConstants](source/utils/TMAP8PhysicalConstants.md)), and $T$ is the temperature in K.
The [!param](/Materials/TritiumDiffusivityFLiBe/prefactor_scaling) ($f_A$) and [!param](/Materials/TritiumDiffusivityFLiBe/activation_energy_scaling) ($f_E$) parameters scale the selected model.
Both default to 1, which gives the model as published.

## Implemented Models

You must select a [!param](/Materials/TritiumDiffusivityFLiBe/model).
There is no default, and TMAP8 does not recommend one of the models.

!table id=flibe_diffusivity_models_table caption=Implemented FLiBe hydrogen isotope diffusivity models.
| Enum | Expression (m$^2$/s) | Isotope | Basis | Validity range (K) | Reference |
| :- | :- | :- | :- | :- | :- |
| `Calderoni2008` | $9.3 \times 10^{-7} \exp(-42.154 \times 10^3/RT)$ | T | Permeation transient, T$_2$ through a nickel membrane, 5 vol% H$_2$ in the sweep gas | 823.15-973.15 | [!cite](Calderoni2008FLiBe) |
| `Nakamura2015` | $2.09 \times 10^{-8} \exp(-25.2 \times 10^3/RT)$ | H | Permeation transient, H$_2$ through a Monel tube | 773.15-873.15 | [!cite](Nakamura2015FLiBe) |

At 873.15 K, `Calderoni2008` gives $2.8 \times 10^{-9}$ m$^2$/s and `Nakamura2015` gives $6.5 \times 10^{-10}$ m$^2$/s, a factor of 4.3.
The mass difference between T and H does not explain this factor, because the heavier isotope has the larger value.
The models are not scaled to another isotope.

[!cite](Calderoni2008FLiBe) could not identify the dissolved tritium species.
The values are thus effective diffusivities for the conditions of that experiment.
The authors fitted the diffusivity to the shape of the transient, so the unit problem of their solubility (see [TritiumSolubilityFLiBe.md]) does not affect it.

## Behavior when outside of range of validity

The [!param](/Materials/TritiumDiffusivityFLiBe/validity_action) parameter sets what TMAP8 does when a model is evaluated at a temperature outside its documented range:

- `ignore`: nothing happens and the model is silently extrapolated.
- `warning` (default): the simulation continues.
  MOOSE records each out-of-range evaluation and prints a summary in the "Warnings History" table at the end of the run.
- `error`: the run stops with a message that gives the model, the temperature, the range, the isotope, and the measurement basis.

!syntax parameters /Materials/TritiumDiffusivityFLiBe

!syntax inputs /Materials/TritiumDiffusivityFLiBe

!syntax children /Materials/TritiumDiffusivityFLiBe

!bibtex bibliography
