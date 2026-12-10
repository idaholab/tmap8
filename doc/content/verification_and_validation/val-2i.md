# val-2i

# Deuterium Retention in Neutron-irradiated Single-crystal Tungsten

## Case Description

!style halign=left
This case reproduces, in updated form, the analysis published in [!cite](Shimada2018).
In the original study, a modified form of the TMAP4 code (updated to include multiple trapping sites,
two of which are used in this study) was utilized to explore deuterium retention and trapping within
neutron-irradiated single-crystal tungsten samples.
Samples were first irradiated in the [High Flux Isotope Reactor (HFIR)](https://neutrons.ornl.gov/hfir) facility at Oak Ridge National Laboratory and then exposed to a deuterium plasma within the [Tritium Plasma Experiment (TPE)](https://inl.gov/fusion-safety/star/) at Idaho National Laboratory. This was undertaken as part of the US-Japan Technological Assessment of Plasma Facing Components for DEMO Reactors (PHENIX) project [!citep](Katoh2017phenix, Shimada2017phenix).

In the experimental phase, six single-crystal tungsten disks were prepared from micro-tensile specimens using electrical discharge machining; the dimensions of the samples after machining were $4.0 \times 4.0 \times 0.5$ mm$^3$. After mechanical polishing, heat treatment was not performed to remove any remaining surface damage due to the production process (e.g., shallow cracks from machining and parallel striations from polishing) prior to neutron irradiation. As opposed to mirror-like laboratory conditions, these were judged to represent more realistic surfaces that might be experienced in plasma facing components in fusion devices. Experimental conditions for both the HFIR and TPE phases of the experiment are shown in [val-2i-experimental-conditions].

!table id=val-2i-experimental-conditions caption=The experimental (HFIR irradiation and TPE plasma) conditions for val-2i, from [!cite](Shimada2018).
| Specimen ID | HFIR irradiation temp. (K) | TPE exposure temp. (K) | TPE exposure flux (m$^{-2} \cdot$ s$^{-1}$) | TPE exposure fluence (m$^{-2}$)
| - | - | - | - | - |
| W53A | 633  | 673 | $7.1 \times 10^{21}$ | $5.1 \times 10^{25}$ |
| W53B | 633  | 673 | $4.7 \times 10^{21}$ | $5.0 \times 10^{25}$ |
| W55A | 963  | 873 | $8.2 \times 10^{21}$ | $5.2 \times 10^{25}$ |
| W55B | 963  | 873 | $5.9 \times 10^{21}$ | $5.0 \times 10^{25}$ |
| W26A | 1073 | 973 | $8.4 \times 10^{21}$ | $5.0 \times 10^{25}$ |
| W26B | 1073 | 973 | $7.5 \times 10^{21}$ | $5.0 \times 10^{25}$ |

Note that the HFIR irradiation dose was calculated to approximately 0.1 dpa, and the incident ion energy in TPE was approximately 100 eV (more info available in [!cite](Shimada2018)). In this effort, the W53A, W55A, and W26A samples were used to compare experimental thermal desorption spectroscopy (TDS) measurements to modeling predictions.

2-4 hours after deuterium plasma exposure (long enough for the specimen to cool from the TPE exposure temperature to approximately 300 K), the specimens were transferred to the TDS vacuum chamber. The TDS measurement process consisted of three phases:

1. +Pumpdown phase:+ After placing a specimen in the chamber, the system was pumped down until a vacuum pressure of $1.0 \times 10^{-5}$ Pa was reached.
2. +Thermal desorption phase:+ The sample temperature was increased using a furnace at a linear ramp rate of 10 K/min to 1173 K, causing trapped deuterium to be released.
3. +Hold phase (0.5 hour):+ The sample temperature was held at 1173 K until the end of the experiment.

To replicate the TPE exposure, cooldown period, and TDS conditions, the temperature history used in the TMAP8 model is given as

\begin{equation}
\label{val-2i-temperature-function}
T(t) = \left\{
    \begin{array}{lr}
        T_{\text{TPE}},                        & t < t_{\text{TPE}}\\
        T_{\text{cool}}(t),                    & t_{\text{TPE}} < t < t_{\text{TDS}}\\
        \min\left[\beta (t - t_{\text{TDS}}) + T_{\text{cool}}(t),\ T_{\text{TDS}}\right], & t_{\text{TDS}} < t < t_{end}
    \end{array}
    \right.,
\end{equation}

!style halign=left
where the cool-down following the plasma exposure is described by Newton's law of cooling,

\begin{equation}
\label{val-2i-cooldown-function}
T_{\text{cool}}(t) = T_{\text{ambient}} + (T_{\text{TPE}} - T_{\text{ambient}}) \exp\left(-(t - t_{\text{TPE}}) / \tau\right),
\end{equation}

!style halign=left
and the parameters for the equations are given below in [val-2i-temperature-function-parameters].

!style halign=left
Two features of [val-2i-temperature-function] are worth noting. First, the desorption ramp is
superimposed on the cool-down curve $T_{\text{cool}}(t)$ rather than starting from
$T_{\text{ambient}}$. The cool-down has not fully decayed to $T_{\text{ambient}}$ by
$t_{\text{TDS}}$ (it reaches approximately 300 K, consistent with Figure 3 of
[!cite](Shimada2018)), so this keeps the cool-down and ramp phases continuous. Second, the
transition from the ramp to the hold at $T_{\text{TDS}}$ is imposed with a $\min$ operation
instead of a switch at a pre-computed ramp-end time. This makes that transition continuous by
construction and independent of the time step: the furnace simply stops rising once it reaches
$T_{\text{TDS}}$. The resulting hold begins at $t \approx 17,280$ s, consistent with the ramp
duration $(T_{\text{TDS}} - T_{\text{ambient}}) / \beta = 5,280$ s implied by $\beta$, and with
the plateau in the measured temperature history, which begins at $t \approx 17,250$ s within the
resolution of the digitized data. The simulation ends at $t_{end} = 19,190$ s, the end of the
temperature hold reported by [!cite](Shimada2018), which leaves a hold at $T_{\text{TDS}}$ of
approximately 1,910 s, or 0.53 h. This matches the hold implied by the stated TDS window and ramp
rate, $19,190 \text{ s} - t_{\text{TDS}} - (T_{\text{TDS}} - T_{\text{ambient}}) / \beta = 1,910$ s;
the "0.5 hour" quoted in the text of [!cite](Shimada2018) is a rounded description of that duration.

!alert note title=Temperature formulation in the original TMAP4 model
The original TMAP4 model ran the plasma exposure and the TDS phase as two separate calculations, and
its cool-down expression takes the same form as [val-2i-cooldown-function]. Because the TDS phase
was a restart, however, its ramp began at exactly $T_{\text{ambient}}$ rather than at the
temperature the cool-down had reached by $t_{\text{TDS}}$. In TMAP8 that temperature is 299.96,
298.02, and 297.58 K for the 673, 873, and 973 K cases, respectively, leaving a discontinuity of
6.96, 5.02, and 4.58 K at the hand-off. Reproducing that discontinuity in TMAP8 shifts the peak
desorption time by at most 1.6 s, equivalent to less than 0.3 K in peak desorption temperature at
the ramp rate $\beta$, and changes the integrated release by at most 0.005% in all three cases, so
TMAP8 uses the continuous profile of [val-2i-temperature-function] throughout.

!alert! note title=Cooling time constant discrepancy in the 973 K case
TMAP8 uses $\tau = 1,200$ s for all three cases, the value [!cite](Shimada2018) reports for all
three temperatures, both in its text and in the caption of its Figure 3. The original TMAP4 model
of the 973 K case uses 1,800 s in its temperature expression instead, which conflicts with the
header of that same input file, where 1,200 s is stated. The TMAP4 models of the 673 K and 873 K
cases both use 1,200 s. The published value is adopted here for all three cases, in preference to
the one outlying input file, so that a single cool-down expression applies throughout the case.

The consequence is that the 973 K comparison is not made at a common time constant. The cool-down
sets how much deuterium detraps before the desorption phase begins, and so the inventory each model
carries into it: under 1,800 s the 973 K cool-down is slower, reaching 317.26 K by $t_{\text{TDS}}$
rather than 297.58 K. Running the TMAP8 973 K case at 1,800 s moves its integrated release over the
TDS window from 0.5% to 1.2% below TMAP4's, so part of the residual 973 K disagreement reported in
[val-2i-comparison] is attributable to this difference rather than to the transport model.
!alert-end!

!table id=val-2i-temperature-function-parameters caption=The parameter definitions for [val-2i-temperature-function], drawn from [!cite](Shimada2018), except for the plasma exposure hold times, which are taken from the original TMAP4 input files (see [val-2i-implantation-parameters]). Multiple parameter values correspond to the  \[W53A, W55A, W26A\] cases.
| Parameter | Description | Value | Unit |
| - | - | - | - |
| $t_{\text{TPE}}$ | TPE hold time | \[7,200, 6,300, 6,000\] | s |
| $t_{\text{TDS}}$ | Start of desorption phase | 12,000 | s |
| $t_{end}$ | End of desorption process | 19,190 | s |
| $T_{\text{TPE}}$ | TPE plasma exposure temperature | \[673, 873, 973\] | K |
| $T_{\text{ambient}}$ | Ambient temperature | 293 | K |
| $\beta$ | Temperature ramp rate | 10 | K / min |
| $\tau$ | Time constant of cooling | 1,200 | s |
| $T_{\text{TDS}}$ | Desorption hold temperature | 1,173 | K |

This history is shown in graphical form below in [val-2i-temperature-history], reproducing Figure 3 from [!cite](Shimada2018).

!media val-2i_temperature_history.py
    image_name=val-2i_temperature_history.png
    style=width:50%;margin-bottom:2%;margin-left:auto;margin-right:auto
    id=val-2i-temperature-history
    caption=Temperature history used in the TMAP8 simulation for the 673 K exposure (specimen W53A), 873 K exposure (specimen W55A), and 973 K exposure (specimen W26A). This reproduces Figure 3 from [!cite](Shimada2018).

## Model Description

### Diffusion of Mobile Species

!style halign=left
In this model, one mobile species is considered: deuterium. The hydrogen isotope transport model
considers diffusion, two trapping sites, and an idealized treatment of the reactions at the exposed
surface. The governing equation for deuterium in this scenario is described as

\begin{equation}
\frac{\partial C_M}{\partial t} = \nabla \cdot D \nabla C_M - \sum_i \frac{\partial C_{T,i}}{\partial t} + S,
\end{equation}

where $C_M$ is the concentration of mobile deuterium, $D$ is the diffusivity, $C_{T,i}$ is the
concentration of deuterium trapped in site $i$, and $S$ is the deuterium implantation source term from
the TPE exposure. The diffusivity follows an Arrhenius relationship:

\begin{equation}
D = D_{0} \exp\left(-\frac{E_{a}}{k_B T}\right),
\end{equation}

where $D_{0}$ is the pre-exponential factor, $E_{a}$ is the activation energy, $k_B$ is the Boltzmann constant, and $T$ is temperature. The implantation profile is in the form of a normal distribution, whose one-dimensional form is given by

\begin{equation}
S(x, t) = S_s(t) \frac{1-R_{\text{ref}}}{w_s \sqrt{2 \pi}} \exp \left[-\frac{1}{2} \left(\frac{x - d_s}{w_s}\right)^2 \right],
\end{equation}

where $S_s$ is the surface flux as a function of time, $R_{\text{ref}}$ is a reflection coefficient (chosen to account for complex plasma-surface interactions described shortly), $w_s$ is the implantation source width, and $d_s$ is the implantation source depth. As mentioned in [!cite](Shimada2018), these parameters were obtained for 100 eV deuterium in tungsten by fitting output from the SRIM code. All parameters presented in this section are shown in [val-2i-diffusion-parameters].

### Trapping and Detrapping

!style halign=left
The model includes two trapping sites, matching the original TMAP4 model, to capture deuterium
retention effects observed in the TDS spectra. The concentration $C_{T,i}$ trapped in site $i$ evolves
according to:

\begin{equation}
\frac{\partial C_{T,i}}{\partial t} = \alpha_t \frac{C_{T,i}^{\text{empty}} C_M}{N} - \alpha_{r,i} C_{T,i},
\end{equation}

where $N$ is the lattice site density, and $C_{T,i}^{\text{empty}} = \chi_i N - C_{T,i}$ is the empty
trap concentration with $\chi_i$ being the trap site fraction. $N$ is assumed to be the atomic density
of tungsten.

For a robust coupled nonlinear solve, TMAP8 does not solve directly for $C_{T,i}$. Instead, following
the scaling approach described in [TrappingNodalKernel.md] and
[getting_started/tmap8_user_notes.md#scaling exact=True], the finite-element trapped-species degrees
of freedom that TMAP8 actually solves for, $\hat{C}_{T,i}$, are related to the physical trapped
concentrations by

\begin{equation}
C_{T,i} = f_{T/M,i} \hat{C}_{T,i},
\end{equation}

where $f_{T/M,i}$, following the notation of [theory_manual.md], is a scaling factor chosen so that
the numerical magnitude of $\hat{C}_{T,i}$ is comparable to that of the mobile concentration $C_M$.
Substituting this relation into the equation for $C_{T,i}$ above and dividing through by $f_{T/M,i}$
gives the equations that are actually solved for $\hat{C}_{T,i}$:

\begin{equation}
\frac{\partial \hat{C}_{T,i}}{\partial t} = \frac{\alpha_t}{f_{T/M,i}} \frac{\left(\chi_i N - f_{T/M,i} \hat{C}_{T,i}\right) C_M}{N} - \alpha_{r,i} \hat{C}_{T,i}.
\end{equation}

In the [!file](/val-2i_base.i) input file, $f_{T/M,i}$ is set through the `trap_per_free` parameter,
with a value of $1 \times 10^6$, and the same value is used for both trapping sites.

The trapping and release rate coefficients follow Arrhenius relationships:

\begin{equation}
\alpha_t = \alpha_{t0} \exp\left(-\frac{\epsilon_t}{k_B T}\right),
\end{equation}

\begin{equation}
\alpha_{r,i} = \alpha_{r0} \exp\left(-\frac{\epsilon_{r,i}}{k_B T}\right),
\end{equation}

where $\alpha_{t0}$ and $\alpha_{r0}$ are pre-factors of trapping and release rate coefficients and
$\epsilon_t$ and $\epsilon_{r,i}$ are the trapping energy and the release energy of site $i$. Both
trapping sites share the same trapping rate coefficient $\alpha_t$, and therefore the same
$\alpha_{t0}$ and $\epsilon_t$; they differ only in their release energy and trap site fraction. In
this model, $\alpha_{t0}$ is defined as

\begin{equation}
\alpha_{t0} = \frac{D_0}{\lambda_W^2},
\end{equation}

where $\lambda_W$ is the lattice constant for tungsten.

!alert note title=Typo in [!cite](Shimada2018), Section 3
There appears to be a typo for the definition of $\alpha_{t0}$ in [!cite](Shimada2018), where $\lambda_W$ is in the denominator instead of $\lambda_W^2$. This is inconsistent with the TMAP4 input file used in the original work and with the units of $\alpha_{t0}$, $D_0$, and $\lambda_W^2$. We have therefore corrected it in the documentation here and used the correct form for trapping coefficient in the TMAP8 input file.

For the first trapping site, the release energy is defined as

\begin{equation}
\epsilon_{r,1} = E_b + \epsilon_t,
\end{equation}

where $E_b$ is the binding energy of deuterium atoms in the first trapping site. For the second
trapping site, the release energy $\epsilon_{r,2}$ is taken directly from the TMAP4 input file rather
than being constructed from a binding energy. An initial uniform distribution of empty traps was
assumed at the beginning of the simulation. All trapping parameters presented in this section are
shown in [val-2i-trapping-parameters].

!alert note title=Contribution of the second trapping site
The second trapping site is retained for consistency with the original TMAP4 model, but its effect
is negligible: because its trap site fraction is 2,000 times smaller than that of the first site in
the 673 K case, and 200 times smaller in the 873 K and 973 K cases, including it shifts the peak
desorption temperature by less than 0.1 K and changes the integrated release by at most
approximately 0.01%. The TDS spectra in this case are therefore controlled almost entirely by the
first trapping site.

### Surface Reactions

!style halign=left
In addition to diffusion and trapping within the bulk material, hydrogen isotope transport also involves chemical reactions and physical interactions at the surface. It is assumed that the deuterium release from the tungsten surface is idealized and not rate limited by recombination, as suggested by [!cite](Causey2002), leading to a surface mobile deuterium concentration of zero. That is, for a one dimensionsal model, we apply

\begin{equation}
C_M(x = 0, t) = 0.
\end{equation}

As mentioned previously, the reflection coefficient $R_{ref}$ was adjusted as a fitting parameter to the model to account for plasma-surface interactions. To elaborate, at high deuterium flux with low diffusivity, the location concentration of deuterium within the implantation depth is high. Coupled with the very high equilibrium gas pressure, near-surface precipitation follows, as described by [!cite](Kolasinski2013). Interconnected gas bubbles within the tungsten gives pathways for these precipitated $D_2$ molecules to escape, leading to a smaller diffusion length for the release of deuterium from solution. Subsequently, the amount of deuterium available to diffuse further past the implantation region is reduced. Thus, a portion of the implanted deuterium is "reflected" and unavailable as a source to the diffusion model.

## Case and Model Parameters

!style halign=left
[val-2i-diffusion-parameters] summarizes the detail of sample and experimental conditions from [!cite](Shimada2018), as well as the model parameters from [!cite](frauenfelder1969solution), [!cite](Causey2002), and estimated from validation cases in TMAP8. Where there are different parameters for each case, these are listed in order by specimen: W53A, W55A, and W26A. [val-2i-trapping-parameters] includes the trapping parameters from Karmonik et al. [!citep](karmonik1995proton) and estimated based on existing validation cases in TMAP8.

!table id=val-2i-diffusion-parameters caption=Experimental set up and diffusion parameters from Shimada et al. [!citep](Shimada2018) for deuterium transport in neutron-irradiated single-crystal tungsten. Multiple parameter values correspond to \[W53A, W55A, W26A\].
| Parameter | Description | Value | Units | Reference |
| --------- | ----------- | ----- | ----- | --------- |
| $T_{\text{TPE}}$ | Initial / plasma exposure temperature in TPE | \[673, 873, 973\] | K | [!cite](Shimada2018) |
| $T_{\text{TDS}}$ | Desorption final temperature | 1173 | K | [!cite](Shimada2018) |
| $\beta$ | Heating rate | 10 | K/min | [!cite](Shimada2018) |
| $l$ | Sample thickness | 0.5 | mm | [!cite](Shimada2018) |
| $D_0$ | Diffusivity pre-exponential factor | $4.1 \times 10^{-7} / \sqrt{2}$ | m$^2$/s | [!cite](frauenfelder1969solution) and corrected for deuterium by [!cite](Causey2002) |
| $E_a$ | Activation energy of deuterium diffusion | 0.39 | eV | [!cite](frauenfelder1969solution) |
| $C_{M,0}$ | Initial concentration of mobile species | 0 | at. / m$^{3}$ | [!cite](Shimada2018) |

!table id=val-2i-trapping-parameters caption=Trapping parameters for deuterium transport in single-crystal tungsten used in this case. Multiple parameter values correspond to \[W53A, W55A, W26A\].
| Parameter | Description | Value | Units | Reference |
| --------- | ----------- | ----- | ----- | --------- |
| $N$ | Lattice site density | $6.323 \times 10^{28}$ | at. / m$^{-3}$ | [!cite](Shimada2018) |
| $\lambda_W$ | Lattice constant for tungsten | $3.16 \times 10^{-10}$ | m | [!cite](Shimada2018) |
| $\epsilon_{t}$ | Trapping energy | 0.39 | eV | [!cite](frauenfelder1969solution) |
| $\alpha_{r0}$ | Release rate coefficient | $1 \times 10^{13}$ | 1/s | [!cite](Shimada2018) |
| $E_b$ | Binding energy of deuterium in trapping site 1 | \[1.41, 1.91, 2.21\] | eV | [!cite](Shimada2018) |
| $\epsilon_{r,1}$ | Release energy of trapping site 1, $E_b + \epsilon_t$ | \[1.80, 2.30, 2.60\] | eV | [!cite](Shimada2018) |
| $\chi_1$ | Trapping site 1 atom fraction | \[0.002, 0.0002, 0.0002\] | - | [!cite](Shimada2018) |
| $\epsilon_{r,2}$ | Release energy of trapping site 2 | 1.40 | eV | TMAP4 input file |
| $\chi_2$ | Trapping site 2 atom fraction | $1 \times 10^{-6}$ | - | TMAP4 input file |

!alert note title=Typo in [!cite](Shimada2018), Section 3
There appears to be a typo for the definition of $\alpha_{r0}$ in [!cite](Shimada2018), where it is stated to be $10^{-13} \text{s}^{-1}$. This is inconsistent with the TMAP4 input file used in the original work, so we have corrected it in the documentation here and used the correct form for release rate coefficient in the TMAP8 input file.

!table id=val-2i-implantation-parameters caption=Implantation parameters for deuterium transport in single-crystal tungsten used in this case. Multiple parameter values correspond to \[W53A, W55A, W26A\].
| Parameter | Description | Value | Units | Reference |
| --------- | ----------- | ----- | ----- | --------- |
| $S_s(t=0)$ | Initial plasma exposure flux | 0 | at. / m$^{2}$ / s | [!cite](Shimada2018) |
| $S_s(t)$ | Plasma exposure flux | \[$7.1 \times 10^{21}$, $8.2 \times 10^{21}$, $8.4 \times 10^{21}$\] | at. / m$^{2}$ / s | [!cite](Shimada2018) |
| $t_{\text{TPE}}$ | Plasma exposure duration | \[7,200, 6,300, 6,000\] | s | TMAP4 input files |
| $R_{\text{ref}}$ | Reflection coefficient | \[0.90, 0.99, 0.99\] | - | [!cite](Shimada2018) |
| $w_s$ | Implantation source width | $1.79 \times 10^{-9}$ | m | [!cite](Shimada2018) |
| $d_s$ | Implantation source depth | $2.64 \times 10^{-9}$ | m | [!cite](Shimada2018) |

!style halign=left
The plasma exposure durations are not stated explicitly in [!cite](Shimada2018), which reports only
that a "slightly different plasma exposure time was used to obtain the similar D ion fluence of
$5.0 \times 10^{25}$ m$^{-2}$ with the different ion flux densities in W53A, W55A, and W26A". The
values used here are therefore taken from the original TMAP4 input files, but they can be
cross-checked against the published exposure conditions: dividing the per-specimen fluences of
[val-2i-experimental-conditions] by their corresponding fluxes gives 7,183, 6,341, and 5,952 s,
which agree with the TMAP4 durations to within 0.8%.

## Results

!style halign=left
Using the model described here and in [!cite](Shimada2018), the output from TMAP8 is compared to that
of TMAP4 as well as the experimental data, shown in [val-2i-comparison]. The model captures the
delayed release of deuterium during the TDS heating process and produces peak shapes that are
consistent with both the TMAP4 model results and the experimental data. The root mean square
percentage error (RMSPE) against the experimental data is 11.21%, 28.15%, and 26.88% for the 673 K,
873 K, and 973 K cases, respectively, compared to 9.08%, 28.46%, and 29.35% for TMAP4. The integrated
deuterium release over the TDS window agrees with TMAP4 to within 1.6%, 2.2%, and 0.5% for the three
cases.

!media comparison_val-2i.py
    image_name=val-2i_comparison.png
    style=width:75%;margin-bottom:2%;margin-left:auto;margin-right:auto
    id=val-2i-comparison
    caption=Comparison of TMAP8 calculations (with trapping) with TMAP4 results and experimental data during TDS process. Root mean square percentage error (RMSPE) values comparing TMAP4 and TMAP8 to the experimental data are shown on the plot.

## Input files

!style halign=left
The model for this validation case as described above is defined in [!file](/val-2i_base.i), which
holds everything except the time stepper. It shows the parameters specific to the 673 K (W53A) case.
The other cases are run in testing using command line arguments to adjust the trapping site fraction,
the plasma exposure temperature, the binding energy, the reflection coefficient, the plasma exposure
flux, and the plasma exposure duration on-the-fly.

Two input files include that base and add their own time stepper: [!file](/val-2i.i), which uses an
adaptive time stepper for the full simulation, and [!file](/val-2i_light.i), which prescribes the time
step size directly (0.25 s through the first second, then 2 s) to give reproducible time stepping for
testing purposes. The light input is run over only the first 20 s of the plasma exposure to keep the
regression test inexpensive.

More information about these tests can be found in the test specification file for this case, namely
[!file](/val-2i/tests).

!bibtex bibliography
