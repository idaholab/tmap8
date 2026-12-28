# Deuterium Retention in Neutron-irradiated Tungsten


## Case Description

This validation case is based on the thermal desorption spectroscopy (TDS) experiments and TMAP7 simulations reported by [!cite](Shimada2011). The experiments compared deuterium release from unirradiated tungsten (0 dpa) and neutron-irradiated tungsten (0.025 dpa) after high-flux deuterium-plasma exposure.

!alert note title=Scope of the current validation
The present implementation addresses only the unirradiated sample and compares the TMAP8 result against TMAP7 fit A in Figure 3 of [!cite](Shimada2011). It does not yet validate the neutron-irradiated case. A future extension will enhance the model to capture the behavior of the irradiated sample.

For the unirradiated sample, [!cite](Shimada2011) reported a narrow release spectrum between approximately 450 K and 700 K. Their TMAP7 Fit A assumes a uniform concentration of 4 at.% 1.35 eV traps to a depth of 0.7 $\mu$m.

Two TMAP8 models of the unirradiated sample are presented:

- the +single-trap model+, which reproduces the single 1.35 eV trap of TMAP7 Fit A as described in [!cite](Shimada2011);
- the +Fit A extension+, a multi-trap model that keeps the trap 1 parameters of the single-trap model and adds a second, initially empty, 1.07 eV trap, following an archived TMAP7 Fit A input file.

The objectives of this first stage of `val-2l` are to:

1. Validate TMAP8 predictions against the experimental TDS data for the unirradiated sample;
2. Compare the TMAP8 results with the TMAP7 Fit A model;
3. Verify that the deuterium inventory and integrated surface release satisfy mass conservation;
4. Demonstrate that the model can include several trap populations, as needed for the neutron-irradiated sample;
5. Establish a model that can later be extended to the neutron-irradiated sample.

## Experimental Description

The tungsten specimens were 6 mm-diameter, 0.2 mm-thick discs made from 99.99 at.% polycrystalline tungsten. Both the unirradiated and irradiated specimens were exposed to 100 eV deuterons at a nominal flux of $5\times10^{21}$ m$^{-2}$ s$^{-1}$ and a fluence of $4\times10^{25}$ m$^{-2}$ while the specimen temperature was maintained at 473 K [!citep](Shimada2011). After exposure, deuterium release was measured using TDS.

The TMAP8 model prescribes the idealized temperature ramp used in the TMAP7 simulations rather than the measured temperature history. The temperature increases linearly from 293 K to 1173 K over 5400 s (approximately 9.8 K/min) and is then held at 1173 K until the end of the 2 h simulation. The measured sample temperature of the unirradiated specimen is not an input to the model: it is only compared with the prescribed ramp in [val-2l_temperature_history], which reports the root-mean-squared-percentage error (RMSPE) of the prescribed temperature at the experimental times.

!media comparison_val-2l.py
    image_name=val-2l_temperature_history.png
    id=val-2l_temperature_history
    style=width:50%;margin-bottom:2%;margin-left:auto;margin-right:auto
    caption=Idealized temperature ramp prescribed during the TDS simulation compared with the measured sample temperature of the unirradiated specimen reported in [!cite](Shimada2011). The inset highlights the early-time deviations of the measured temperature from the ramp.

## Model Description

### Geometry and mesh

We model the tungsten disc as a one-dimensional domain through its full 0.2 mm thickness. The two ends of the domain represent the two exposed circular surfaces of the disc. The mesh is segmented and refined near the upstream surface so that the 0.7 micrometer Fit A trap boundary lies on a mesh node. The remaining thickness is progressively coarsened away from the trapped region.

### Governing equations

The physical mobile-species balance is

!equation id=val-2l_mobile_balance
\frac{\partial C_M}{\partial t} - \nabla \cdot \left(D(T) \nabla C_M\right) + \sum_{i=1}^{N_{trap}}f_{T/M_i}\frac{\partial C_{T_i}}{\partial t} = 0,

where $C_M$ and $C_{T_i}$ are the concentration of the mobile and trapped species, respectively, $t$ is the time, $D(T)$ is the temperature-dependent diffusivity of deuterium in tungsten, $N_{trap}$ is the number of traps, and $f_{T/M_i}$ is a user-defined numerical scaling factor for better numerical convergence. The deuterium diffusivity follows the Frauenfelder [!citep](frauenfelder1969solution) relation corrected for deuterium, as reported by [!cite](Causey2002):

!equation id=val-2l_diffusivity
D(T)=D_0\exp\left(-\frac{E_D}{k_B T}\right).

The trapped-species balance is governed by trapping and release:

!equation id=val-2l_trap_balance
\frac{\partial C_{T_i}}{\partial t} = \alpha_t^i \frac{C_{T_i}^{\text{empty}} C_M}{(N f_{T/M,i})} - \alpha_r^i C_{T_i},

where the terms in the right-hand side represent trapping and release, respectively. $\alpha_r^i$ and $\alpha_t^i$ are the release and trapping rate coefficients for trap $i$, $N$ is the density of tungsten, and $C_{T_i}^{empty}$ is the concentration of empty trapping sites of type $i$, defined as

!equation id=val-2l_trapping_empty
C_{T_i}^{empty} = C_{{T_i}0} N - f_{T/M,i} C_{T_i},

where $C_{T_{i,0}}$ is the fraction of host sites of type $i$ that can contribute to trapping.
The single-trap model accounts for a single trapping population, which is consistent with the TMAP7 fit A model as described in [!cite](Shimada2011), so $N_{trap}=1$.
The Fit A extension accounts for two trapping populations, so $N_{trap}=2$. Trap 2 shares the trapping and release prefactors, the trapping energy, and the trap depth of trap 1.
It differs from trap 1 in its detrapping energy, its trap fraction, its initial occupancy, and its scaling factor $f_{T/M,2}$, as listed in [val-2l_parameters].

### Initial and boundary conditions

The initial conditions are:

!equation id=val-2l_initial_condition
C_M(x,0) = 0, \quad C_{T_1}(x,0) = \begin{cases}
\frac{C_{T_1,0} N}{f_{T/M}} & \text{if } x \leq 0.7~\mu\text{m} \\
0 & \text{if } x > 0.7~\mu\text{m}
\end{cases}

The mobile concentration is initially zero. Further, we assume that the single trap population is initially saturated, meaning that the trapped concentration equals the trap site density divided by the scaling factor, corresponding to zero empty trap sites ($C_{T_1}^{\text{empty}} = 0$) in the trapped region. No traps are present beyond 0.7 μm depth.

In the Fit A extension, trap 1 has the same initial condition as in the single-trap model, and trap 2 is initially empty everywhere:

!equation id=val-2l_initial_condition_multi_trap
C_{T_2}(x,0) = 0.

In the Fit A extension, a small trap fraction of $1\times10^{-5}$ is also defined for both traps beyond 0.7 $\mu$m depth, consistent with the TMAP7 Fit A input file. These sites are initially empty and can trap deuterium during the TDS ramp.

Dirichlet boundary conditions with zero mobile concentration are applied at both the upstream and downstream surfaces:

!equation id=val-2l_dirichlet
C_M = 0 \quad \text{at } x = 0 \text{ and } x = L,

which assumes that every deuterium atom reaching a surface is immediately desorbed.

Finite recombination boundary conditions are also implemented in the input file for comparison, but are inactive in the current case. When activated, they replace the Dirichlet conditions at both surfaces:

!equation id=val-2l_recombination
-D \nabla C_M \cdot \mathbf{n} = 2 K_r C_M^2,

where $K_r$ is the temperature-dependent recombination rate coefficient following [!citep](anderl1992deuterium):

!equation id=val-2l_recombination_rate
K_r(T) = K_{r,0} \exp\left(-\frac{E_r}{k_B T}\right).

The simulation begins at 293 K, the first temperature of the prescribed ramp, and runs for 2 h. The plasma-exposure stage is not simulated; its effect is represented by the prescribed initial trapped-deuterium profile.

## Case and Model Parameters

The physical parameters are summarized in [val-2l_parameters].

!table id=val-2l_parameters caption=Experimental and physical model parameters for the current unirradiated validation case. The parameters above the Fit A extension header apply to both models. The Fit A extension adds trap 2, which shares the trapping and release prefactors, the trapping energy, and the trap depth of trap 1.
| Parameter | Description | Value | Units | Reference |
| :- | :- | -: | :- | :- |
| $L$ | Tungsten thickness | 0.2 | mm | [!cite](Shimada2011) |
| $d$ | Disc diameter | 6 | mm | [!cite](Shimada2011) |
| $T_{\mathrm{exposure}}$ | Plasma-exposure temperature | 473 | K | [!cite](Shimada2011) |
| $D_0$ | Deuterium diffusivity prefactor | $2.9\times10^{-7}$ | m$^2$/s | [!cite](frauenfelder1969solution,Causey2002) |
| $E_D$ | Deuterium diffusion activation energy | 0.39 | eV | [!cite](frauenfelder1969solution,Causey2002) |
| $f_t$ | TMAP7 Fit A trap atomic fraction | 0.04 | - | [!cite](Shimada2011) |
| $x_t$ | TMAP7 Fit A trap depth | 0.7 | $\mu$m | [!cite](Shimada2011) |
| $E_{\mathrm{detrap}}$ | Detrapping energy | 1.35 | eV | [!cite](Shimada2011) |
| $N$ | Tungsten atomic density | $6.25\times10^{28}$ | atom/m$^3$ | [!cite](ambrosek2008verification) |
| $\alpha_{t,0}$ | Trapping prefactor | $2.927\times10^{12}$ | s$^{-1}$ | [!cite](Shimada2011) |
| $E_{\mathrm{trap}}$ | Trapping energy | 0.39 | eV | [!cite](ambrosek2008verification) |
| $\alpha_{r,0}$ | Release prefactor | $1\times10^{13}$ | s$^{-1}$ | [J-Dark-PhD](https://zenodo.org/records/11085134) |
| $f_{T/M}$ | Trapped-to-mobile numerical scaling factor | $1\times10^{4}$ | - | User-specified scaling factor |
| $T_{\mathrm{initial}}$ | TDS ramp initial temperature | 293 | K | TMAP7 ramp in [!cite](Shimada2011) |
| $T_{\mathrm{final}}$ | TDS ramp final temperature, reached at 5400 s | 1173 | K | TMAP7 ramp in [!cite](Shimada2011) |
| $K_{r,0}$ | Recombination prefactor | $3.2\times10^{-15}$ | m$^4$ at$^{-1}$ s$^{-1}$ | [!cite](anderl1992deuterium) |
| $E_r$ | Recombination activation energy | 1.16 | eV | [!cite](anderl1992deuterium) |
| +Fit A extension (multi-trap model): additional parameters+ | | | | |
| $f_{t,2}$ | Trap 2 atomic fraction | 0.08 | - | TMAP7 input file |
| $E_{\mathrm{detrap},2}$ | Trap 2 detrapping energy | 1.07 | eV | [!cite](poon2008) |
| $f_{t,\mathrm{background}}$ | Atomic fraction of both traps beyond 0.7 $\mu$m | $1\times10^{-5}$ | - | TMAP7 input file |
| $f_{T/M,2}$ | Trap 2 numerical scaling factor | $1\times10^{3}$ | - | User-specified scaling factor |

!alert note title=Detrapping energy selection
[!cite](Shimada2011) considered detrapping energies in the range of 1.30 to 1.50 eV for the various TMAP7 fits. The value of 1.35 eV was selected for the TMAP8 implementation to exactly match the TMAP7 fit A parameters, as the objective of this validation case is to benchmark TMAP8 against TMAP7 fit A.

!alert warning title=Clamped trapping is now the default
The trapping nodal kernels now clamp the trapping term by default, see [TrappingNodalKernel.md#clamped-trapping].
The results in this page use the clamped term.
Earlier versions of this case used the unclamped term (`clamped = false`).
The clamped term does not change the TMAP8 RMSPE against the experimental data or the peak desorption flux.
This also holds for the Fit A extension with two traps.

!alert warning title=Mass lumping is now used in this case
The input files now lump the mass matrix of the mobile species equation.
They use [MassLumpedTimeDerivative.md] for the time derivative of the mobile species and [ScaledCoupledTimeDerivative.md] with lumping for the time derivatives of the trapped species, see [ScaledCoupledTimeDerivative.md#mass-lumping].
The earlier input files used the consistent mass matrix.
Lumping reduces unphysical negative mobile concentrations.
The TMAP8 RMSPE against the experimental data changes only slightly on all the cases.

## Results

### Unirradiated desorption validation

Define the TDS flux root-mean-squared-percentage error (RMSPE) for both TMAP8 and TMAP7 Fit A against the experimental data as:

!equation id=val-2l_error_metric
\mathrm{RMSPE} = \frac{\sqrt{\sum_{i=1}^{n}\left(J_{\mathrm{TMAP},i}-J_{\mathrm{exp},i}\right)^2/n}}{\sum_{i=1}^{n}J_{\mathrm{exp}}/n}\times100.

#### Single-trap model

[val-2l_comparison_flux_vs_time] compares the TMAP8 desorption flux with the unirradiated experimental data and TMAP7 Fit A from Figure 3 of [!cite](Shimada2011) as a function of time, with the TMAP8 temperature history on the secondary axis. The TMAP7 Fit A times are reconstructed from the TMAP7 input temperature ramp (10 s sampling), because the published data are given as a function of temperature. The TMAP8 and TMAP7 Fit A RMSPE values against the experiment are evaluated at the experimental times, and the TMAP8 against TMAP7 Fit A (benchmark) RMSPE is evaluated at the TMAP7 times.

!media comparison_val-2l.py
    image_name=val-2l_comparison_flux_vs_time.png
    id=val-2l_comparison_flux_vs_time
    style=width:50%;margin-bottom:2%;margin-left:auto;margin-right:auto
    caption=Comparison of the TMAP8 prediction with the unirradiated experimental TDS data and TMAP7 Fit A reported by [!cite](Shimada2011). The difference between the TMAP7 and TMAP8 results is primarily caused by uncertainty in previous model inputs and boundary conditions. The RMSPE could be further reduced through various optimization methods.

#### Fit A extension (multi-trap model)

[val-2l_multi_trap_comparison_flux_vs_time] compares the desorption flux of the Fit A extension with the unirradiated experimental data and TMAP7 Fit A, using the same RMSPE definition and evaluation points as [val-2l_comparison_flux_vs_time].
The fit between TMAP7 fit A and the TMAP8 model using the Fit A extension model is almost perfect, much more than the single trap model.
This leads us to believe that the TMAP7 modeling results published in [!cite](Shimada2011) actually uses the Fit A extension model with two traps instead of the single trap model.

!media comparison_val-2l.py
    image_name=val-2l_multi_trap_comparison_flux_vs_time.png
    id=val-2l_multi_trap_comparison_flux_vs_time
    style=width:50%;margin-bottom:2%;margin-left:auto;margin-right:auto
    caption=Comparison of the Fit A extension prediction with the unirradiated experimental TDS data and TMAP7 Fit A reported by [!cite](Shimada2011). Note that the addition of the second trap benchmarks the TMAP7 fit A well.

### Deuterium inventory and mass conservation

#### Single-trap model

[val-2l_inventory] shows the simulated mobile and trapped inventories of deuterium over the duration of the TDS experiment along with the temperature profile.

!media comparison_val-2l.py
    image_name=val-2l_inventory.png
    id=val-2l_inventory
    style=width:50%;margin-bottom:2%;margin-left:auto;margin-right:auto
    caption=Mobile, trapped, and total deuterium inventories during the unirradiated TDS calculation.

The mass-balance residual verifies conservation of mass by comparing two independent estimates of the deuterium inventory change. The residual is computed as:

\begin{equation}
  \text{Residual} = \left[ M(t) - M(0) \right] + \int_0^t \left( J_{\text{upstream}} + J_{\text{downstream}} \right) \, dt,
\end{equation}

where $M(t)$ is the total deuterium inventory at time $t$ (mobile + trapped contributions), $M(0)$ is the initial inventory, and $J_{\text{upstream}}$ and $J_{\text{downstream}}$ are the diffusive fluxes through the upstream and downstream boundaries, respectively. Perfect mass conservation requires the residual to be identically zero, as the change in inventory must equal the negative of the net release. [val-2l_mass_conservation] shows this residual normalized by the initial inventory $M(0)$; values close to zero confirm that the numerical solution conserves mass.

!media comparison_val-2l.py
    image_name=val-2l_mass_conservation.png
    id=val-2l_mass_conservation
    style=width:50%;margin-bottom:2%;margin-left:auto;margin-right:auto
    caption=Deuterium mass-balance residual normalized by the initial deuterium inventory.

#### Fit A extension (multi-trap model)

[val-2l_multi_trap_inventory] shows the mobile deuterium inventory and the inventory of each trap over the duration of the TDS experiment along with the temperature profile.

!media comparison_val-2l.py
    image_name=val-2l_multi_trap_inventory.png
    id=val-2l_multi_trap_inventory
    style=width:50%;margin-bottom:2%;margin-left:auto;margin-right:auto
    caption=Mobile, trapped, and total deuterium inventories during the unirradiated TDS calculation of the Fit A extension.

[val-2l_multi_trap_mass_conservation] shows the mass-balance residual of the Fit A extension, normalized by the initial inventory $M(0)$, with the trapped contribution to $M(t)$ summed over both traps.

!media comparison_val-2l.py
    image_name=val-2l_multi_trap_mass_conservation.png
    id=val-2l_multi_trap_mass_conservation
    style=width:50%;margin-bottom:2%;margin-left:auto;margin-right:auto
    caption=Deuterium mass-balance residual of the Fit A extension normalized by the initial deuterium inventory, which is comparable to the single-trap case in [val-2l_mass_conservation].

### Evolution of mobile and trapped deuterium profiles

#### Single-trap model

[val-2l_profile_animation] shows the evolution of the mobile and trapped
deuterium concentration profiles during the prescribed TDS temperature
history. The marker in the upper panel identifies the temperature associated
with the current time of the simulation. The lower panels show the mobile concentration over
the full 200 $\mu$m specimen thickness and within 1 $\mu$m of the upstream
surface, together with the trapped concentration over the first 7 $\mu$m and
within the first 1 $\mu$m. The dotted vertical line marks the 0.7 $\mu$m
boundary of the Fit A trap region.

!media trapped_profile_animation_val-2l.py
    image_name=val-2l_profile_animation.gif
    id=val-2l_profile_animation
    style=width:75%;margin-bottom:2%;margin-left:auto;margin-right:auto
    caption=Evolution of the mobile and trapped deuterium concentration profiles in the TDS simulation. The animation covers the primary TDS peak, up to 3000 s.

#### Fit A extension (multi-trap model)

[val-2l_multi_trap_profile_animation] shows the evolution of the mobile concentration and of the trapped concentration of each trap, in the same layout as [val-2l_profile_animation] with one row of panels added for trap 2.

!media trapped_profile_animation_val-2l.py
    image_name=val-2l_multi_trap_profile_animation.gif
    id=val-2l_multi_trap_profile_animation
    style=width:75%;margin-bottom:2%;margin-left:auto;margin-right:auto
    caption=Evolution of the mobile and trapped deuterium concentration profiles of the Fit A extension in the TDS simulation. The animation covers the primary TDS peak, up to 3000 s.

## Discussion and Limitations

This stage of `val-2l` validates TMAP8 against the unirradiated experimental TDS data. It exercises temperature-dependent diffusion, trapping and release, an idealized temperature ramp, and inventory accounting in TMAP8. The Fit A extension additionally exercises two simultaneous trap populations with different detrapping energies and initial occupancies, which is the capability needed for the neutron-irradiated case. The comparison does not establish that the chosen trap distribution is physically unique or represents the correct underlying physical mechanism. In [!cite](Shimada2011), TMAP7 Fit A was calibrated to the TDS spectrum alone and did not reproduce the measured NRA depth profile. The TMAP8 fit improves upon these results, but can be further improved through optimization methods.

### Planned extension to the neutron-irradiated case

The neutron-irradiated specimen (0.025 dpa) exhibited a much broader desorption spectrum than the unirradiated specimen and required multiple trap populations in the TMAP7 analysis [!citep](Shimada2011). A later extension of `val-2l` will:

1. add the irradiated experimental TDS and temperature-history data;
2. introduce multiple trap populations to capture multiple sharp spectra;
3. document the irradiation history and the assumptions required, exploring modeling techniques to represent damage to tungsten;
4. perform mass conservation and validation checks incrementally;
5. optimize material properties for chosen trap distributions and types.

## Input Files

The files used in the current unirradiated validation case are:

- [!file](/val-2l.params), which contains the physical and numerical parameters;
- [!file](/val-2l_base.i), which defines the parts of the model shared by both cases: the one-dimensional mesh, mobile deuterium transport, surface boundary conditions, temperature history, and the trap-independent postprocessors and solver settings;
- [!file](/val-2l.i), which includes [!file](/val-2l_base.i) and adds the trapping and release of the single-trap model;
- [!file](/val-2l_multi_trap.params), which includes [!file](/val-2l.params) and adds the parameters of trap 2;
- [!file](/val-2l_multi_trap.i), which includes [!file](/val-2l_base.i) and adds the traps of the Fit A extension with two traps.

To limit the computational costs of the test cases, the light tests run versions of the files with a coarser mesh and larger time steps, which use `cli_args` to modify [!file](/val-2l.i) and [!file](/val-2l_multi_trap.i). The results and figures in this page, including the mass-conservation residual and the profile animations, are generated from the fine mesh and small time steps defined in [!file](/val-2l.params). More information about the changes can be found in the test specification file for this case, namely [!file](/val-2l/tests).

!bibtex bibliography
