# Temporal Equivalence Principle: Gaia DR4 Wide-Binary Screening, Environmental Modulation, and Cross-Scale Astrometric Tests
**Matthew Lukin Smawfield**
Version: v0.1 (Delphi)
First published: 17 December 2026 · Last modified: 17 December 2026
DOI: 10.5281/zenodo.25323198

---

## Abstract

Among 6,228 Gaia DR4 wide-binary candidates passing magnitude, radial-velocity, five-channel multiplicity, and 100 kAU wide-field companion cuts (1,458,659 field sources), projected relative speed normalized by Newtonian circular speed increases with separation. The outer-to-inner RMS ratio is 1.187 (95% bootstrap interval 1.127–1.250; Welch $t = 5.81$). The shift persists across tail-insensitive estimators (median 1.145; Huber 1.142; RMS below normalized speed 1.5 and 1.25 remaining 1.131 and 1.085).

Across 10,836 star-disjoint systems, calibrated quadrature Temporal Equivalence Principle (TEP) gravity gives a covariance-weighted squared distance of 12.77 across twelve acceleration-height cells and three disjoint environmental contrasts (6-bin acceleration onset 5.52), compared with 56.09 for thermal Newton, 40.82 for Standard, 26.81 for Simple (ratio 1.184), and 26.71 for McGaugh RAR MOND+EFE, and 20.12 for Newton with 20% filtered triples ($\Delta\mathrm{AIC}$ = +12.2 to +46.9 vs. MOND+EFE on 9 bins). A density law calibrated only on nearby midplane binaries predicts three withheld height strata with zero free parameters at 0.069, versus 17.48 for thermal Newton.

Injecting 35% unresolved companions lowers the Newtonian profile distance to 14.11 but fails the five-statistic velocity distribution (179.46) and leaves the low-velocity core flat (1.002 vs. 1.131 observed; quadrature TEP 1.136). Cross-version PDE transfer and exact non-Keplerian orbits confirm that the fixed Solar-circle benchmark overpredicts the thin-disk amplitude, while 3D vector superposition matches the observed median and reference-independent outer height contrasts stay positive across speed caps. Complementary Gaia DR4 astrometric diagnostics are consistent with screened high-acceleration dynamics: 147,075 quasars recover the Galactocentric aberration dipole ($5.99 \pm 0.15\,\mu\mathrm{as\,yr^{-1}}$ formal, $\pm 0.45\,\mu\mathrm{as\,yr^{-1}}$ regional jackknife; quadrupole sky RMS $0.865\,\mu\mathrm{as\,yr^{-1}}$), visit-clustered Solar System residuals out to 96 AU yield an orbital-absorption-corrected Fisher sensitivity of $6.09 \times 10^{-12}\,\mathrm{m\,s^{-2}}$ across multi-radian benchmarks ($5.87 \times 10^{-10}\,\mathrm{m\,s^{-2}}$ for short-arc TNOs alone), and 4,060 astrometric exoplanet orbital solutions show no environmental goodness-of-fit excess.

*Keywords:* Temporal Equivalence Principle – Gaia DR4 – wide binaries – weak-field gravity – environmental screening – radial velocities – FLAME masses – solar-system astrometry – exoplanet orbits – MOND

## 1. Introduction

Gaia Data Release 3 (DR3) provided astrometry for more than a million wide binary stars, opening a direct laboratory for gravity in the extreme weak-field regime ($a \lesssim 10^{-10}\,\mathrm{m\,s^{-2}}$). The companion DR3 analysis (Paper 13, TEP-WB) identified a screening transition at $R_s = 2{,}646 \pm 182$ AU with linear velocity-profile excess $\alpha_{\rm sat} = 0.366 \pm 0.012$, together with an environmental ordering consistent with the Temporal Equivalence Principle (TEP). Yet the physical interpretation of the wide-binary signal has remained contested, and the integrated DR3 parameters — single-epoch position, parallax, and proper motion without comprehensive radial velocities, spectroscopic masses, or 66-month multiplicity solutions — left open several key systematic objections.

Chae (2023, 2024a) and Hernandez (2023) report a significant velocity boost at wide separations ($s > 3{,}000$ AU), interpreting it as evidence for Modified Newtonian Dynamics (MOND) at sub-galactic scales. Hernandez et al. (2024) and Chae (2024b) showed that the excess persists in kinematically cleaner subsamples and argued that triple contamination alone cannot account for the observed profile. By contrast, Banik et al. (2024) argue that their Gaia DR3 analysis is consistent with Newtonian gravity once hierarchical triple contamination is modeled explicitly, and Pittordis et al. (2025) reach a similar conclusion using triple population synthesis, attributing the apparent velocity excess to unresolved inner binaries that perturb photocenters and bias photometric masses. The debate therefore hinges on whether an outer velocity excess survives scale-free radial-velocity confirmation, spectroscopic mass estimates, exact three-dimensional perspective subtraction, and 66-month multiplicity vetoes, and whether its kinematic morphology and environmental dependence distinguish among Newtonian gravity, hierarchical triples, MOND with the Galactic External Field Effect (EFE), and screened conformal gravity.

Gaia Data Release 4, published on 2 December 2026, extends the observational baseline to 66 months across approximately 2.8 billion sources (Gaia Collaboration et al. 2026a; Gaia DR4 documentation), delivering expanded radial velocities, RVS spectroscopic astrophysical parameters (`gaiadr4.ap_rvs`), 66-month non-single-star catalogs (`nss_acceleration_astro`, `nss_two_body_orbit`, `nss_non_linear_spectro`, and `nss_resolved_pair`), per-transit Solar System astrometry, and exoplanet orbital catalogs. Because photon propagation is conformally invariant, a static scalar configuration produces only a time-independent positional offset rather than secular proper motion, and a uniform clock-rate rescaling is absorbed into fitted astrometric and orbital parameters; what acts dynamically on orbital motion is the Temporal Shear $\Sigma_\mu \equiv \nabla_\mu \ln A$, which produces an anomalous central radial acceleration $c^2\Sigma^{\rm obs}$ in diffuse weak-field environments while remaining strongly suppressed in dense or high-acceleration regimes.

We ask whether the central velocity distribution shifts with separation after radial-velocity and multiplicity cuts, whether the acceleration profile discriminates among force laws, and whether Galactic height adds information at fixed acceleration. We test fixed TEP benchmarks alongside locally calibrated prescriptions and apply the same companion populations to competing models. Quasar proper motions, minor-planet orbit injections and orbital fit statistics provide complementary checks on astrometric systematics and sensitivity.

## 2. Theoretical Framework: Temporal Shear Recovery

Unlike MOND, which is organized around a universal acceleration threshold $a_0 \approx 1.2 \times 10^{-10}$ m/s$^2$ (Milgrom 1983), the Temporal Equivalence Principle (TEP) is organized around Temporal Shear recovery in weak-field environments of a conformal scalar field. Paper 0 selects the $\sigma=1$ reciprocal matter metric, with local lapse $A_{\rm loc}=\exp(-u_{\rm grav})$ and spatial factor $A_{\rm loc}^{-2}A_{\rm sp}^2$. The wide-binary calculation uses its weak-field, slow-motion limit, where the disformal contribution is negligible and $\ln A_{\rm loc}$ supplies the temporal part of the matter-frame potential. The underlying screening transition is associated with a Temporal Topology saturation scale $\rho_T \approx 20$ g/cm$^3$ (Smawfield 2025g), which is not a binary on/off threshold but a non-linear saturation scale of the conformal-factor sector. In the language of scalar-tensor theory, the gravitational metric $g_{\mu\nu}$ corresponds to the Einstein frame and the matter metric $\tilde{g}_{\mu\nu}$ to the Jordan frame; the kinematic observables measured here—orbital velocities and projected separations—are defined in the Jordan frame, where matter propagates and clocks tick. The gradient of the local lapse enters the matter-frame acceleration. Wide-binary kinematics constrain that gradient through a model for the orbital distribution. Inferring a clock-rate difference also requires the potential and a reference clock.

In the weak-field limit, writing $\Theta = \ln A$, the matter-frame potential is $\Phi_{\rm eff} \simeq \Phi_N + c^2\Theta$. Matter-frame motion therefore responds to

\begin{equation} \label{eq:effective_acceleration} \mathbf{a}_{\rm eff} = -\nabla\Phi_N - c^2\,\boldsymbol{\Sigma}^{\rm obs}, \qquad \boldsymbol{\Sigma}^{\rm obs} = \mathcal{S}_\Sigma(\mathcal{E})\,\nabla\ln A \end{equation}

where $\mathcal{S}_\Sigma(\mathcal{E})$ is the environmental screening factor that suppresses the locally observable Temporal Shear. For an approximately radial binary response,

\begin{equation} \label{eq:vc_squared} v_c^2(s) \simeq \frac{GM}{s} + c^2\,s\,\hat{\mathbf{s}}\cdot\boldsymbol{\Sigma}^{\rm obs} \end{equation}

In this interpretation $\alpha_{\rm sat}$ measures a channel response, distinct from the coupling $\beta_A$. A purely conformal rescaling leaves unparameterized null paths unchanged. The reciprocal metric instead gives a coordinate light speed $cA_{\rm loc}^2$ in a locally static chart with $A_{\rm sp}=1$, while the local measured speed remains $c$. A fixed source and a static intervening potential give a constant positional offset. A proper-motion test requires a time-dependent apparent direction. Sections 5 and 6 examine astrometric residuals and do not infer a clock-rate shift or a post-Newtonian parameter.

### 2.1 The Screening Radius

We distinguish the fitted projected transition scale $R_s$, the kinetic crossover $r_*$, the historical density estimate $R_s^{(\rho)}$, the geometric saturation radius $R_T$ of Paper 6 and the GNSS correlation length $\lambda_T$. They refer to different observables or boundary conditions.

For a binary of total mass $M$, the locally active Temporal Shear $\Sigma_\mu \equiv \nabla_\mu \ln A(\phi)$ is suppressed continuously by the environmental and source state rather than gated by an on/off density threshold (Smawfield 2025a, Section 7). As the binary's internal Newtonian potential becomes shallow enough that the source-charge sector no longer fully suppresses the locally observable Temporal Shear, the residual gradient of $\ln A$ generates an additional kinematic enhancement above the Keplerian baseline. The transition is therefore characterized by a continuous recovery of the Temporal Shear, parameterized below by an effective screening radius $R_s$.

Galactic embedding changes the wide-binary response. Paper 13 computes this response using the selected two-branch scalar operator in the ambient Galactic field. The power-law density scaling retained here serves as a DR3 comparison for the stratification test.

\begin{equation} \label{eq:screening_radius} r_*(M) = \sqrt{\frac{GM}{g_t}} \propto M^{1/2}, \qquad \rho_{\rm floor} = \epsilon_{\rm env}\,\rho_T, \qquad R_s^{(\rho)}(M) \equiv \left(\frac{3M}{4\pi \rho_{\rm floor}}\right)^{1/3} \propto M^{1/3} \end{equation}

The kinetic crossover $r_*$ follows from the acceleration scale $g_t$. The fixed-density relation $R_s^{(\rho)}$ is a historical comparison. At the kinetic crossover, the enclosed mean density $3M/(4\pi r_*^3)$ varies as $M^{-1/2}$. The two radius laws therefore give distinct mass dependences. The DR4 simulations use the kinetic scale, with the total and component mass prescriptions compared in Table 4.11.

The characteristic acceleration threshold of the selected two-branch kinetic sector is $g_t = cH_{\rm drift}/(2|\beta_A|) \simeq 3.40\times 10^{-10}$ m/s$^2$ (at canonical $\beta_A = -1$ and $H_{\rm drift} = 70$ km/s/Mpc). The isolated radius $r_*(M) = \sqrt{GM/g_t} \propto M^{1/2}$ sets the intrinsic scale at which the kinetic stiffness transitions from the high-gradient quadratic regime to the low-gradient flat branch. In the Galactic disk, embedding in the Milky Way's background Temporal Shear modifies the boundary condition: solving the nonlinear elliptic PDE under self-consistent Solar-circle scalar shear ($u_0 \simeq 0.1629$) with isotropic deprojection gives two distinct benchmarks. The embedded monopole gives $(\alpha_{\rm sat},R_s)=(0.371,3676\,{\rm AU})$. Two-centre integration gives $(0.347,2940\,{\rm AU})$ (Papers 0 and 13). Against DR3, $\alpha_{\rm sat}=0.366\pm0.012$ and $R_s=2{,}646\pm182$ AU (statistical uncertainty, 609 AU total), the respective absolute discrepancies are approximately $(0.44,1.69)$ and $(1.57,0.48)$ in units of the amplitude and total radius uncertainties. These are marginal comparisons. The flux coefficient $4\sqrt{2}/k\simeq0.353$ at $k=16.03$ and the fitted projected amplitude describe different quantities.

The Solar-circle value describes the coherent field. We also test a local contribution whose mean square scales with baryonic density. Adding the two squares assumes $2\langle\mathbf u_{\rm Gal}\cdot\mathbf u_{\rm local}\rangle=0$. Evaluating the nonlinear response at this RMS field is an additional approximation. Neither assumption follows from the universal coupling alone. The fitted contribution tests an environmental prescription within TEP. A prediction of its normalization requires a model of the local field statistics. The shear response here does not measure the clock response.

For $M=1.2\,M_\odot$ and the DR3 fitted $R_s=2646$ AU, the binary’s enclosed mean density is $3M/(4\pi R_s^3)\simeq9.2\times10^{-18}$ g/cm$^3$. Dividing by $\rho_T$ gives a dimensionless ratio near $4.6\times10^{-19}$. Neither number determines the ambient interstellar density. The square-root law in Paper 0 applies to the ambient field $u_{\rm amb}$ at fixed disk coherence length. A radius or projected velocity must be calculated from the resulting field response. Section 4.11 transfers the original density calibration explicitly.

### 2.2 The Velocity Enhancement Profile

For the empirical projected profile we test a screened inner limit, a gradual rise, and a bounded outer excess. The detailed shape depends on the kinetic law, the ambient field and the orbital population. In particular, the projected plateau and the circular speed enhancement at a fixed three-dimensional radius need not coincide.

The temporal shear is $\Sigma_\mu=\nabla_\mu\ln A$. The environmental operator describes how much of this gradient affects matter. When we use the embedded nonlinear solution, screening is already included in its force response. Applying an extra fitted suppression factor to that solution would count screening twice.

The classical thin-shell formalism (Khoury & Weltman 2004; Burrage & Sakstein 2018) provides useful context. For a screened mass $M$ with screening radius $R_s$ embedded in a background of effective scalar mass $m_{\rm bg} = \sqrt{V_{\rm eff}''(\phi_{\rm bg})}$, the exterior scalar field profile obtained under thin-shell matching conditions is:

\begin{equation} \label{eq:field_profile} \phi(r) = \phi_{\rm bg} - C\,\frac{R_s}{r}\,e^{-m_{\rm bg}(r - R_s)}, \qquad r > R_s \end{equation}

Here $C$ is fixed by boundary matching. The normalized field excursion $1-(R_s/r)e^{-m_{\rm bg}(r-R_s)}$ can serve as a shape comparison. The radial derivative is proportional to $(1+m_{\rm bg}r)e^{-m_{\rm bg}(r-R_s)}/r^2$. Substitution of the field excursion for a velocity enhancement therefore tests a proxy and cannot exclude the full class of thin-shell force laws.

For the historical DR3 comparison we describe the projected speed response with a smooth two-parameter fit,

\begin{equation} \label{eq:velocity_profile} B(s) = 1 + \alpha_{\rm sat}\bigl(1 - e^{-s/R_s}\bigr) \end{equation}

where $\alpha_{\rm sat}$ sets the asymptotic excess and $R_s$ sets the recovery length. Continuity alone does not select an exponential. Section 4.1 compares these empirical shapes on DR3. The DR4 forward tests use the numerical force response, orbital projection and sample selection. Only the forward tests address the underlying kinetic prescription directly.

## 3. Data and Methodology

### 3.1 Gaia DR4 Wide-Binary Samples and Multiplicity Vetoes

The Gaia DR4 wide-binary analysis re-measures wide-angle El-Badry et al. (2021) parent binary candidates (358,370 pairs) with 66-month Gaia DR4 astrometry and radial velocities across two complementary samples, anchored against the 341,315-system DR3 baseline (Paper 13): (i) an inverse-probability-weighted stratified sample of 49,994 wide-angle pairs (`strat50k`, Steps 000–002 and 026–032), which densely samples wide separations and intermediate chance-alignment scores so selection probabilities can be inverted explicitly, yielding 42,142 high-purity systems, 37,523 noise-budgeted pairs ($\sigma_v/v_c \le 0.5$), and 19,997 pairs with two-component DR4 radial velocities; and (ii) an expanded bright RV-eligible catalog of 21,924 complete pairs ($43{,}848$ unique binary stars, zero shared stars across pairs, assembled from 44,333 unique stars ingested across all 22,417 targeted parent candidate pairs after the inner join drops 485 single-component stars whose DR3 partner lacked a direct DR4 identifier match, Steps 033 and 035: all 6,041 inner $s < 1$ kAU pairs with $G < 13.5$, all 10,376 outer $s \ge 10$ kAU pairs with $G < 15.0$, and 6,000 intermediate $1$–$10$ kAU pairs with $G < 13.5$), joined directly with `gaiadr4.ap_rvs` and `gaiadr4.nss_acceleration_astro` (16,352 noise-budgeted pairs; 16,051 with finite two-component DR4 radial velocities). A 1,000-pair identity audit against `gaiadr4.dr3_neighbourhood` confirms $99.09\%$ unchanged source identifiers and a median positional offset of $0.041$ mas, while an `all_source_astrometry` fallback recovers 2,659 of 2,662 missing-astrometry entries.

The parent catalogue already selects on proper motion. The subsequent radial-velocity confirmation provides complementary kinematic validation conditional on that selection. The expanded sample requires $|\Delta {\rm RV}|<2v_c$ and combined RV uncertainty below 1 km/s, with $v_c=\sqrt{GM/s}$, while the stratified test requires agreement within twice the quoted RV uncertainty. Accidental agreement is bounded by shuffling secondary RVs and their uncertainties among 101 nearby sky neighbours.

To test unresolved hierarchical-triple contamination directly with 66-month DR4 products (the primary systematic highlighted by Banik et al. 2024 and Pittordis et al. 2025), Step 035 cross-matches all 5,596 stars in the 2,798-binary spectroscopic-mass sample against all four published Gaia DR4 Non-Single-Star tables: `gaiadr4.nss_acceleration_astro`, `gaiadr4.nss_two_body_orbit` (162 matched stars), `gaiadr4.nss_non_linear_spectro` (0 matches), and `gaiadr4.nss_resolved_pair` (608 matched stars, jointly processing pairs within $4''$ including candidate hierarchical triples; Dsilva et al. 2026). Step 036 extends this audit across 18,009 stars using half-billion-star `gaiadr4.ap_xp` (`mass_flame`, evolutionary stage `evolstage_flame`, and extinction `azero_gspphot`), matching exact `(source_id, source_id_secondary)` partner links in `gaiadr4.nss_resolved_pair` (separating $1{,}479$ self-confirmed close binary pairs from $127$ candidate third-star systems within $4''$) and adding `gaiadr4.rvs_two_body_orbit` plus the RVS double-lined binary flag (`fraction_double_lined` in `gaiadr4.all_source_rvs`) to yield 4,354 RV-confirmed FLAME-mass binaries (3,973 after five-channel multiplicity veto). Step 038 applies $G_{\max}<14.5$ at every separation in the analysis sample, including the outer bin. The parent query also includes outer candidates down to $G=15$. The uniform sample imposes projected separations of 100–45,000 AU, RUWE below 1.2, parallax and proper-motion signal-to-noise above 20 and 10, respectively, and at most 2% multi-peak images (missing values treated as zero). Both component masses must exceed 0.1 solar masses, the parallax difference must remain within three combined standard errors, and normalized speed and its noise scale must be below 5 and 0.5, respectively. Additional co-moving field companions are vetoed at projected radii of 100 and 250 kAU to ensure strict dynamical isolation.

### 3.2 Stellar Mass Calibration and Gaia DR4 Spectroscopic Masses

Uniform solar-metallicity mass-luminosity relations (MLRs) overestimate masses of metal-poor high-$|Z|$ stars, inflating $v_c = \sqrt{GM_{\rm tot}/s}$ and suppressing $\tilde{v}$ away from the Galactic midplane. In the DR3 baseline and `strat50k` runs without spectroscopic cross-matches, masses are corrected via $M = M_{\rm solar}(M_G)\,(1 + \beta_{\rm MLR}\Delta C)$ using the color offset $\Delta C$ from the $|Z| < 100$ pc disk color-magnitude ridge (Pecaut & Mamajek 2013, updated 2022) and a non-circular external prior $\beta_{\rm MLR} = 1.5 \pm 0.5$ (kept distinct from the conformal coupling $\beta_A$). In the expanded bright DR4 sample (Steps 033 and 035), cross-matching `gaiadr4.ap_rvs` yields 9,302 spectroscopically informed FLAME evolutionary mass estimates (`mass_flame_spec`) and 12,236 spectroscopic metallicities (`mh_gspspec`). This directly measures $\beta_{\rm MLR} = 0.484 \pm 0.009$ ($r = +0.493$, $p < 10^{-300}$) and enables the primary kinematic validation to use `mass_flame_spec` directly, removing the empirical color-magnitude MLR prior while relying on DR4's stellar-evolution FLAME pipeline (which combines GSP-Spec atmospheric parameters with $G$-band photometry, GSP-Phot extinction $A_G$, and parallax; these remain stellar-evolution-model-dependent estimates rather than dynamical masses). Step 036 further cross-validates `gaiadr4.ap_xp` FLAME mass estimates (`mass_flame`) against `mass_flame_spec` across 12,526 overlapping stars (median ratio $1.0164$, MAD $0.0684$, $r = 0.8961$), extending Gaia DR4 FLAME-mass coverage to $G < 15.5$.

### 3.3 Exact 3D Perspective Subtraction, Noise-Corrected Second Moments, and Forward Modeling

At wide angular separations ($\theta \sim 1'$–$5'$), systemic radial motion $v_r$ projects onto the components' distinct sky tangent planes and induces a purely geometric proper-motion difference (Shaya & Olling 2011; El-Badry et al. 2021). Step 035 eliminates this bias exactly without small-angle approximations by forming full 3D ICRS velocity vectors for each star from its proper motion, the weighted mean binary parallax $\bar\varpi$, and the weighted mean systemic DR4 radial velocity $\bar v_r$: $\mathbf{v}_{3\mathrm{D}, i} = \bar v_r\hat{r}_i + v_{\alpha^*,i}\hat{e}_{\alpha^*,i} + v_{\delta,i}\hat{e}_{\delta,i}$, then projecting $\Delta\mathbf{v}_{3\mathrm{D}} = \mathbf{v}_{3\mathrm{D},2} - \mathbf{v}_{3\mathrm{D},1}$ onto the midpoint sky basis $(\hat{e}_{\alpha^*,m}, \hat{e}_{\delta,m})$. The resulting perspective-corrected sky-plane velocity is decomposed into radial ($v_{\rm rad}$, along separation $\hat{s}$) and tangential ($v_{\rm tan}$, perpendicular $\hat{s}_\perp$) components, yielding the position-velocity angle $\gamma = \arctan(|v_{\rm tan}|/|v_{\rm rad}|)$.

Both proper-motion components and their full observational covariance are propagated. For $x=v_\perp/v_c$ the RMS statistic in a group is $\sqrt{\langle x^2-\sigma_x^2\rangle}$, with the velocity-error contribution debiased prior to taking the square root of the group mean. Negative individual differences are preserved in the sum to avoid truncation bias. Systems below 1 kAU serve as the inner Newtonian calibration anchor relative to outer systems at or above 10 kAU. Quantiles, robust Huber M-estimators, and speed cuts probe complementary regimes of the velocity distribution. Uncertainties, 95% confidence intervals, and sample-level covariance matrices are estimated by resampling individual binaries with replacement prior to re-evaluating the shared normalization baseline ($N_{\rm boot} = 2{,}000$–$4{,}000$ draws across Steps 028–038; $N_{\rm boot} = 4{,}000$ in Tables 4.5–4.10c, where $N_{\rm cross} = 0$ or 0 crossings denotes zero bootstrap resamples at or below unity).

Steps 031 and 033 evaluate the component response, while the primary calculations in Steps 035–038 evaluate the fully screened response at the total mass of the pair. Forward modeling projects an ensemble of Keplerian orbits and rescales velocities by the tabulated screened TEP response or MOND EFE boost at separation. The external-field calculations invert the scalar acceleration relation, combine field magnitudes in quadrature, and apply an angle-averaged correction with a Newtonian floor.

The simulated catalogue conditions strictly on measured pair properties. Accepted realizations are averaged within each pair so that differences in RV acceptance do not reweight the observed population. The environmental sample follows its own selection without the RV gate. The final comparison uses 1,024 realizations per pair for the acceleration profile, 512 for the environmental predictions, and 256 in the hemisphere scan. Common orbital draws reduce simulation noise in model differences. For catalogues already selected on radial velocity, each binary carries equal total weight across its accepted realizations, including in quantile estimates. For transfer from a pre-selection catalogue the simulated radial-velocity cut instead determines acceptance before applying survey weights. These calculations condition on the parent proper-motion selection.

For Steps 035–038 we supplemented the two-centre tables with direct solutions at ambient values 0.020, 0.075 and 0.400. We continue each parallel response inward from its first resolved point using the transverse shape normalized there. Below the first transverse point we use $x^{4/3}$ with $x=r/r_*$. We interpolate in log ambient field after continuation and hold the outer tabulated values beyond the resolved range. Evaluated across the $N = 6{,}228$ uniform-sample binaries under the quadrature field, 100% of ambient shear values lie strictly inside the tabulated $u_0$ grid (zero ambient extrapolation); in radial coordinate $x$, 98.6% of perpendicular-branch draws (weight $2/3$; 93.9% in the outer $\ge 10$ kAU bin) and 76.3% of outer-bin parallel-branch draws (weight $1/3$; 31.7% overall, with 65.6% continued inward along the resolved transverse profile) fall within the directly resolved numerical domain. Varying the inner asymptotic power law from $x^{4/3}$ to $x^2$ changes the predicted outer-to-inner boost by less than $10^{-5}$, and perturbing outer-held evaluations beyond $x = 5$ by $+5\%$ shifts the ratio by $+0.002$. The historical calculations in Steps 031–033 retain their original tables. Table 4.11 tests the mass convention with a common numerical response.

### 3.4 Time-Domain, Solar-System, and Exoplanet Pipelines

The prerelease transit sample is utilized to test scan geometry, low-order vector spherical harmonics are fitted to the DR4 quasar proper motions, post-fit scatter in minor-planet orbits is quantified, and the goodness of fit of orbital solutions for candidate planet hosts is evaluated across Galactic height.

## 4. Results: Wide-Binary Screening Transition

The central prediction of TEP is a distinct kinematic transition in wide binaries at the separation where the source-charge suppression of the locally observable Temporal Shear continuously gives way and the conformal-sector gradient $\nabla \ln A(\phi)$ becomes kinematically active above the Keplerian baseline.

*Scope of Section 4.* Sections 4.1 and 4.2 summarize the DR3 baseline from Paper 13 (341,315 systems). Sections 4.3–4.13 analyze Gaia DR4. The two releases share sources. The fitted DR3 profile, the Solar boundary condition, and the locally calibrated DR4 models have different parameter inputs.

The primary DR4 endpoint is the ratio of outer to inner RMS normalized speed in §4.8. The preceding samples show how the result changes with selection, mass assignment and multiplicity information. They share stars and do not constitute independent replications.

### 4.1 The Transition Scale

Applying the methodology described above to the highly purified Gaia DR3 sample yields a clear and interpretable velocity profile $\tilde{v}$ with three recognizable regimes:

- The Screened Regime ($s < 500$ AU): The velocity profile is consistent with pure Keplerian expectations ($\langle \tilde{v} \rangle \approx 1$), deep within the screened regime.
- The Transition Regime ($s \sim 500 - 1{,}500$ AU): The profile begins a resolved, statistically significant upward departure from the Keplerian baseline. By fitting the profile with the canonical TEP generalized transition function, the analysis yields a best-fit screening scale of $R_s = 2{,}646 \pm 182$ AU, where the quoted uncertainty is the formal statistical fit error.
- The Large-Separation Regime ($s > 5{,}000$ AU): The velocity profile approaches a broad plateau approximately 35% to 40% above the inner baseline ($\tilde{v}_{out}/\tilde{v}_{in} \approx 1.35$ to $1.40$). This behavior is consistent with the fitted saturation amplitude $\alpha_{\rm sat} = 0.366 \pm 0.012$ and indicates that the anomaly remains bounded rather than diverging with separation.

The canonical fit yields $\chi^2 = 86.3$ for 17 degrees of freedom (19 bins minus 2 parameters), giving a reduced $\chi^2_{\nu} = 5.1$. The elevated $\chi^2_{\nu}$ reflects bin-to-bin scatter beyond the diagonal error model. A residual autocorrelation analysis identifies the source: the standardized residuals exhibit significant lag-1 autocorrelation ($\rho_1 = 0.49$, $z = 2.14$, Durbin–Watson $= 0.97$), indicating that adjacent bins tend to deviate in the same direction—consistent with spatially correlated substructure such as moving groups or distance-correlated completeness variations. The Wald–Wolfowitz runs test ($p = 0.485$) does not flag this because it tests only the sign sequence, not the magnitude correlation.

To properly account for this correlated structure, two covariance-aware refits are performed. First, an AR(1) Generalized Least Squares (GLS) refit uses the covariance matrix $C_{ij} = f^2\,\sigma_i\,\sigma_j\,\rho_1^{|i-j|}$, where $f = \sqrt{\chi^2_{\nu}}$ inflates the diagonal to match the observed scatter. This yields $R_s = 2{,}692 \pm 181$ AU and $\alpha_{\rm sat} = 0.366 \pm 0.011$ ($\chi^2_{\nu,\rm AR(1)} = 0.97$). Second, a Gaussian Process (GP) regression with a squared-exponential kernel in $\log_{10}(s)$ space models the covariance without imposing a rigid parametric structure. The GP marginal likelihood optimizes two hyperparameters: signal amplitude $\sigma_f = 0.015$ and correlation length $\ell = 0.18$ dex. The GP-covariance refit yields $R_s = 2{,}823 \pm 229$ AU and $\alpha_{\rm sat} = 0.373 \pm 0.010$ ($\chi^2_{\nu,\rm GP} = 1.01$), with a marginal log-likelihood improvement of 2.9 over AR(1) model. Both covariance models absorb the excess scatter, both preserve the model-comparison hierarchy, and neither shifts the parameters outside the existing systematic uncertainty budget ($\pm 609$ AU). Throughout the remainder of this paper, the diagonal-fit values ($R_s = 2{,}646 \pm 182$ AU, $\alpha_{\rm sat} = 0.366 \pm 0.012$) are reported as the primary results, with the AR(1) and GP refits serving as covariance robustness checks.

Relative to a flat Newtonian profile the fitted screening curve improves the description by $\Delta \chi^2 = 14{,}845$, $1{,}073$, or $1{,}346$, and relative to a separation-independent constant boost by $\Delta \chi^2 = 3{,}583$, $284$, or $451$. Under all three error models the observed signal is not merely elevated in amplitude; it is organized in separation in the specific way expected for a screened transition. When jackknife stability and transition-shape freedom are treated conservatively as systematics, the total uncertainty broadens to $\pm 609$ AU, but the finite-separation onset remains intact.

Expanded model comparison reinforces that interpretation. Table 4.1 summarizes fit statistics for all eleven models considered, including four MOND variants fit directly to the same binned profile using per-bin median masses. Among the smooth-transition alternatives, a sigmoid is substantially worse than the canonical phenomenological TEP recovery profile ($\Delta\chi^2 = +131.5$), and the thin-shell exterior field-excursion proxy $f(s) = 1 - (R_s/s)\,e^{-m_{\rm bg}(s-R_s)}$ (Section 2.2) is rejected still more strongly ($\Delta\chi^2 = +613.0$): its sharp onset at $R_s$ followed by the slow geometric $(R_s/s)$ recovery cannot reproduce the observed smooth approach to the saturation plateau, and the fit drives $m_{\rm bg}$ to its lower bound in a failed attempt to soften the tail. Meanwhile a double-exponential fit—which adds a shape exponent—achieves a lower raw $\chi^2$ ($\Delta \chi^2 = -33.9$) and is preferred by AIC. The data therefore contain some transition-shape information beyond what the two-parameter canonical model captures.

The physical origin of this extra shape information is identified by a mass-convolved TEP model (Table 4.1, row 4). The derived screening-radius law (Equation \ref{eq:screening_radius}) gives $R_s \propto M^{1/2}$; the sample spans a broad mass range ($M \approx 0.1$–$5.7\,M_\odot$, $\sigma_M/M \approx 0.42$), so each separation bin contains a distribution of screening radii rather than a single value. The mass-convolved model integrates over the per-bin mass distribution: $\tilde{v}(s) = 1 + \alpha_{\rm sat}\,\langle 1 - e^{-s/R_s(M)}\rangle_M$, with $R_s(M) = R_s^{\rm ref}\,(M/M_{\rm ref})^{1/2}$. This model has the same two free parameters ($\alpha_{\rm sat}$, $R_s^{\rm ref}$) as the single-scale exponential, yet it captures the bulk of the double-exponential's advantage ($\Delta\chi^2 = -25.9$ versus $-33.9$; 76% of the improvement) without any additional free parameter. The remaining gap is consistent with environmental broadening from the $|Z|$ distribution within the sample. The double-exponential's extra shape parameter is therefore not evidence against TEP; it is a phenomenological proxy for the mass-dependent screening that TEP qualitatively predicts. The self-screening test (Paper 13, Smawfield 2026d) independently confirms the mass dependence: $\alpha_{\rm sat}(M)$ follows an exponential screening form with $M_{\rm screen} = 0.46 \pm 0.04\,M_\odot$.

The canonical single-scale exponential is nonetheless retained as the primary historical benchmark because it is the minimal function satisfying the three qualitative TEP constraints (Section 2.2) and because both the mass-convolved and double-exponential variants agree on the physically meaningful parameters: onset scale ($R_s^{\rm ref} \approx 2{,}822$ and $3{,}176$ AU versus $2{,}646$ AU) and saturation amplitude ($\alpha_{\rm sat} \approx 0.377$ and $0.389$ versus $0.366$). The AIC-preferred models sharpen the transition but do not relocate it, and the spread among them is absorbed into the systematic uncertainty budget ($\pm 609$ AU total).

With $\chi^2_{\nu} = 5.1$ on 19 bins, the diagonal error model underestimates the bin-to-bin dispersion caused by residual substructure and correlated bin fluctuations. Uniformly inflating bin uncertainties by $\sqrt{\chi^2_{\nu}}$ rescales every $\Delta\chi^2$ entry proportionally (Table 4.1, final column): the double-exponential difference scales from $\Delta\chi^2 = -33.9$ to $-7$ and the zero-extra-parameter mass-convolved TEP difference from $-25.9$ to $-5$. Because uniform error inflation scales all models equally, it does not by itself rule out additional transition sharpness; rather, it confirms that the extra shape exponent changes the onset scale only marginally beyond the mass-convolved model, so the two-parameter exponential remains a compact baseline for comparison with the DR4 forward models below.

The MOND comparison is particularly informative. In the simplest treatment, the $\nu$-function (Famaey & Binney 2005; Milgrom 1983) with per-bin median masses and a single free parameter $a_0$ recovers a characteristic acceleration scale of the right order, confirming that the MOND transition scale is present in the data. However, without the External Field Effect (EFE) both variants are catastrophically rejected because the $\nu$-function predicts $\tilde{v} \propto s^{1/2}$ in the deep-MOND regime while the data saturate.

Incorporating the EFE via the angle-averaged QUMOND prescription (Milgrom 2010; Famaey & McGaugh 2012) substantially improves the MOND fits by introducing saturation at large separations. With $g_e$ fixed at the solar-neighborhood value the simple $\nu$-function drops to $\chi^2 = 1{,}625$ ($\Delta\chi^2 = +1{,}539$ versus TEP). Even with $g_e$ treated as a second free parameter, the best MOND+EFE fit (simple $\nu$) gives $\chi^2 = 627$ ($\Delta\chi^2 = +540$ versus TEP). The failure remains threefold: the preferred acceleration scale is driven far away from the canonical value, the transition shape is too steep, and the EFE-limited plateau undershoots the observed saturation.

The data require a finite, saturating transition whose shape and amplitude match the TEP screening family. The spread among saturating transition models—including the mass-convolved TEP, which explains the bulk of the double-exponential's advantage as a physical mass-broadening effect—is absorbed into the systematic uncertainty budget rather than interpreted as evidence against screening itself.

Because $\chi^2_{\nu} = 5.1$ indicates that the diagonal error model underestimates the true scatter, a conservative robustness check inflates each bin uncertainty by a factor of $\sqrt{\chi^2_{\nu}}$, which forces $\chi^2_{\nu} = 1$ for the TEP fit by construction. Under this inflated-error scheme every $\Delta\chi^2$ in Table 4.1 scales down by the same factor. The key comparisons remain robust, confirming that the model-comparison hierarchy is not an artifact of the error model.

**Table 4.1:** Model comparison summary for the 19-bin velocity profile. $k$ is the number of free parameters; AIC $= \chi^2 + 2k$. The mass-convolved TEP model integrates over the per-bin mass distribution with $R_s(M) \propto M^{1/2}$ (Equation \ref{eq:screening_radius}), using the same two free parameters as the single-scale exponential. The final column reports $\Delta\chi^2$ under inflated bin errors ($\sigma \to \sigma\sqrt{\chi^2_\nu}$, forcing $\chi^2_\nu = 1$ for the TEP fit), providing a conservative lower bound on all model-comparison significances. MOND fits use per-bin median masses; EFE rows use the angle-averaged QUMOND prescription.

| Model | $k$ | Transition (AU) | Amplitude | $\chi^2$ | dof | $\chi^2_{\nu}$ | $\Delta\chi^2$ vs TEP | AIC | $\Delta\chi^2$ (inflated) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Flat Newtonian | 0 | — | — | 14,932 | 19 | 786 | +14,845 | 14,932 | +2,923 |
| Constant boost | 1 | — | 0.180 | 3,669 | 18 | 204 | +3,583 | 3,671 | +705 |
| TEP exponential | 2 | $2{,}646 \pm 182$ | $0.366 \pm 0.012$ | 86.3 | 17 | 5.1 | 0 | 90.3 | 0 |
| Mass-convolved TEP | 2 | $2{,}822$ | $0.377$ | 60.4 | 17 | 3.6 | -25.9 | 64.4 | -5 |
| Sigmoid | 3 | $2{,}019$ | $0.356$ | 217.9 | 16 | 13.6 | +131.5 | 223.9 | +26 |
| Thin-shell | 3 | $653$ | $0.336$ | 699.3 | 16 | 43.7 | +613.0 | 705.3 | +121 |
| Double-exponential | 3 | $3{,}176$ | $0.389$ | 52.4 | 16 | 3.3 | -33.9 | 58.4 | -7 |
| MOND standard $\nu$ | 1 | — | unsaturated | 10,432 | 18 | 580 | +10,346 | 10,434 | +2,037 |
| MOND simple $\nu$ | 1 | — | unsaturated | 7,281 | 18 | 405 | +7,195 | 7,283 | +1,417 |
| MOND simple $\nu$ + EFE | 1 | — | EFE-limited | 1,625 | 18 | 90 | +1,539 | 1,627 | +303 |
| MOND simple $\nu$ + EFE (free $g_e$) | 2 | — | EFE-limited | 627 | 17 | 37 | +540 | 631 | +106 |

Supplemental controls show that this transition is not confined to a single demographic slice. When the sample is split by mass ratio and by primary mass, all four half-samples continue to prefer a finite screening transition over a constant boost, with $\Delta \chi^2$ values ranging from $1{,}033$ to $2{,}234$. The saturation amplitude $\alpha_{\rm sat}$ varies systematically with primary mass: the high-primary-mass half yields $\alpha_{\rm sat} = 0.237$, the low-primary-mass half $\alpha_{\rm sat} = 0.509$. This monotonic progression—weaker self-screening in lower-mass binaries revealing a larger fraction of the unsuppressed conformal-sector response—is qualitatively consistent with the independently measured compact-object conformal response hierarchy from the millisecond-pulsar spin-down analysis (screened full response $\tilde\kappa_{\rm MSP} \sim 2.9 \times 10^4$, Paper 10, Smawfield 2026a; the unsuppressed geometric factor $\sim 10^6$ is the dense-environment upper bound). A stricter radial-velocity consistency subset (6,117 systems with measured component radial velocities, small formal errors, and mutual consistency) yields $R_s = 7{,}709 \pm 3{,}222$ AU and $\Delta \chi^2 = 33.6$ relative to a constant boost. The central $R_s$ is $\sim 3\times$ the full-sample value, but the dramatic reduction in sample size leaves the fit poorly constrained: the full-sample $R_s = 2{,}646$ AU lies within the $2\sigma$ interval ($1.6\sigma$). Even in this small subset the data still prefer a finite screening transition, preserving the qualitative morphology of the signal.

Direct null controls reinforce the same conclusion. After scrambling the observed $\tilde{v}$ values globally—and again within distance quartiles to preserve large-scale distance structure—none of $10{,}000$ valid realizations reproduced the observed improvement of the screening profile over a flat Newtonian or constant-boost description ($p = 1.0 \times 10^{-4}$ and $p = 1.0 \times 10^{-4}$, respectively). The resolved transition is therefore difficult to attribute to trivial label assignment or bulk distance mixing.

**Table 4.2:** Bin-level velocity profile data. $s$ is the geometric-mean projected separation; $N$ the number of systems; $\tilde{v}$ the normalized median velocity ratio; $\sigma$ the parametric-resampling uncertainty of the normalized median; $\tilde{v}_{\rm model}$ the canonical TEP fit value. All 19 bins are logarithmically spaced between 50 and 30,000 AU.

| Bin | $s$ (AU) | $N$ | $\tilde{v}$ | $\sigma$ | $\tilde{v}_{\rm model}$ | Residual |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 59 | 128 | 0.9068 | 0.0795 | 1.0081 | -0.1013 |
| 2 | 83 | 450 | 1.0428 | 0.0442 | 1.0113 | +0.0316 |
| 3 | 116 | 1,254 | 0.9948 | 0.0235 | 1.0157 | -0.0209 |
| 4 | 162 | 2,955 | 1.0336 | 0.0158 | 1.0218 | +0.0118 |
| 5 | 227 | 6,194 | 1.0220 | 0.0103 | 1.0301 | -0.0081 |
| 6 | 319 | 11,267 | 1.0270 | 0.0077 | 1.0415 | -0.0145 |
| 7 | 446 | 17,802 | 1.0610 | 0.0063 | 1.0567 | +0.0043 |
| 8 | 625 | 25,383 | 1.0930 | 0.0055 | 1.0769 | +0.0161 |
| 9 | 875 | 32,639 | 1.1253 | 0.0052 | 1.1029 | +0.0224 |
| 10 | 1,225 | 38,010 | 1.1410 | 0.0050 | 1.1355 | +0.0055 |
| 11 | 1,715 | 40,003 | 1.1824 | 0.0050 | 1.1744 | +0.0080 |
| 12 | 2,402 | 38,660 | 1.2153 | 0.0053 | 1.2181 | -0.0029 |
| 13 | 3,363 | 33,943 | 1.2359 | 0.0058 | 1.2631 | -0.0272 |
| 14 | 4,709 | 27,628 | 1.2846 | 0.0066 | 1.3040 | -0.0194 |
| 15 | 6,594 | 21,889 | 1.3291 | 0.0076 | 1.3354 | -0.0064 |
| 16 | 9,233 | 16,342 | 1.3704 | 0.0088 | 1.3545 | +0.0158 |
| 17 | 12,929 | 11,468 | 1.3942 | 0.0104 | 1.3629 | +0.0312 |
| 18 | 18,105 | 7,733 | 1.3860 | 0.0120 | 1.3653 | +0.0207 |
| 19 | 25,352 | 4,620 | 1.3499 | 0.0147 | 1.3657 | -0.0158 |

### 4.2 DR3 transition shape and the embedded force

Paper 13 (Step 015) deprojects the separations of 341,315 binaries, introduces scatter in the crossover radius and ambient response, and adds unresolved-companion velocities as vectors. For the historical inner-shell comparison the code uses $y[1+y^2(r_*/r)^4]=1$ and $v/v_N=\sqrt{1+2S_{\rm env}y}$. The fitted pair response $S_{\rm env}$ enters once. At small $r$ the cubic term dominates and $y\sim(r/r_*)^{4/3}$.

Across 19 bins this shape gives $\chi^2_{\rm red}\simeq8.4$, compared with 18.3 for a fourth-power transition and 3.9 for the best empirical exponent of 1.3. The data favour a gradual rise over a steep transition. The residuals remain large. The fitted $S_{\rm env}=0.45$ was selected from 0.35, 0.45 and 0.55. Its proximity to the independently calculated far-field response of 0.420 is a coarse consistency check.

Paper 0’s selected two-branch law instead has $P_{,X}=ku/\sqrt{2}+u^2$. For an isolated spherical source, writing $Q=(r_*/r)^2$ and $u=Qy$ gives $(k/\sqrt{2})Qy^2+Q^2y^3=1$. The inner power is the same, but the transition and far field differ. The embedded predictions in §2.1 use the Galactic boundary condition and the numerical solution. The fitted DR3 factor is never reapplied to those predictions.

### 4.3 Gaia DR4 Stratified Validation, Radial-Velocity Confirmation, and Zero-Parameter Embedded-Operator Test

To test the TEP screening transition directly on 66-month Gaia DR4 astrometry and radial velocities without additional kinematic selection bias from hard proper-motion chance-alignment cuts beyond the parent catalogue's initial proper-motion selection, an inverse-probability-weighted stratified validation sample of 49,994 wide-angle DR3 parent candidates is re-measured in Gaia DR4 (Step 000). A 1,000-pair identity audit against `gaiadr4.dr3_neighbourhood` confirms 99.09% unchanged source identifiers and a median positional offset of 0.041 mas, while an `all_source_astrometry` fallback repairs 2,659 of 2,662 missing-astrometry rows. Applying strict DR4 quality cuts (single-star astrometric reliability, positional continuity $< 20$ mas, parallax $\mathrm{S/N} > 20$, $\mathrm{RUWE} < 1.2$, `ipd_frac_multi_peak` $\le 2\%$, photometric completeness, and $50 < s < 50{,}000$ AU) yields 42,142 pure systems, of which 37,523 satisfy the velocity-noise budget $\sigma_v / v_c \le 0.5$ and 19,997 possess finite two-component DR4 radial velocities.

Selection-function and estimator audits (Steps 026–027) isolate two biases that suppress apparent amplitudes in naive strict-cut median analyses. First, imposing a hard $R_{\rm chance\_align} < 0.01$ cut preferentially removes genuine wide binaries whose enhanced relative proper motion inflates their nominal chance-alignment score: on the debiased median estimator, the saturation amplitude rises from $\alpha = 0.111 \pm 0.010$ ($R_s = 3{,}641 \pm 1{,}037$ AU) under the hard cut to $\alpha = 0.266 \pm 0.024$ ($R_s = 10{,}954 \pm 1{,}940$ AU, $\Delta\chi^2 = 157.9$ versus constant boost) under posterior inverse-probability weighting. Second, per-object positive-part noise clipping ($\max(\tilde{v}_{\rm obs}^2 - \sigma_v^2/v_c^2, 0)$) biases individual squared speeds upward while distorting low-S/N quantiles at wide separation; switching to the unclipped aggregate noise-corrected second-moment estimator $\sqrt{\langle \tilde{v}_{\rm obs}^2 - \sigma_v^2/v_c^2\rangle}$ (Step 027) recovers $\alpha = 0.510 \pm 0.020$ and $R_s = 7{,}434 \pm 639$ AU ($\chi^2 = 12.2$ across 16 bins, $\Delta\chi^2 = 575.2$ versus constant boost) under posterior weighting.

Step 028 tests agreement within the proper-motion-selected parent catalogue using Gaia DR4 radial velocities and parallaxes. Under the primary scale-free confirmation scheme ($|\Delta\mathrm{RV}| < 2 v_c$, $\sigma(\Delta\mathrm{RV}) < 1\,\mathrm{km\,s^{-1}}$, $|\Delta\mathrm{RV}|/\sigma < 2$, $|\Delta\pi|/\sigma_\pi < 3$), 746 pairs pass. Selected windows include 68 inner $s < 1$ kAU, 234 intermediate $3$–$10$ kAU, and 336 outer $s > 10$ kAU. The listed windows do not exhaust the sample. A 200-repeat local sky-shuffle null control (pairing each primary with a secondary RV drawn from the 101 nearest sky neighbours at mean angular separation $5.2^\circ$) yields a false-pass rate of $0.025\%$ in the outer regime versus $2.79\%$ observed, giving a shuffle-based association estimate of $99.1\%$ overall and $98.8\%$ in the intermediate-$R_{\rm chance\_align}$ class ($0.01 \le R_{\rm chance\_align} < 0.2$). Within the 336 RV-confirmed outer binaries, intermediate-$R$ systems ($n = 58$) exhibit a noise-corrected RMS of $1.097$ versus $0.814$ for low-$R$ systems ($n = 275$), a separation-stratified contrast of $+0.344$ ($N_{\rm cross}=0$; median contrast $+0.182$, $p = 0.0075$). This provides direct empirical evidence that hard $R_{\rm chance\_align} < 0.01$ cuts remove high-velocity candidates that also pass the RV selection.

Across the full 746-system RV-confirmed sample, design-weighted outer-to-inner ratios rise coherently across every quantile: median $1.186$ ($p(\le 1) = 0.049$), 80th percentile $1.111$ ($p = 0.078$), 90th percentile $1.268$ (95% CI $[1.054, 1.467]$, $p = 0.0055$), 95th percentile $1.304$ ($N_{\rm cross}=0$), and noise-corrected RMS $1.255$ (95% CI $[1.109, 1.441]$, $p = 0.0005$). The boost persists under additional quality cuts. Excluding all flagged photometric variables raises the RMS ratio to $1.344$ ($n_{\rm in}=33$, $n_{\rm out}=185$, $p = 0.0010$), restricting to $\mathrm{RUWE} < 1.1$ yields $1.209$ ($p = 0.0040$), restricting to RV renormalised goodness-of-fit $< 2.0$ yields $1.227$ ($p = 0.0020$), and imposing all three cuts simultaneously (the ultra-clean subset, $n_{\rm in}=23$, $n_{\rm out}=156$) yields $1.257$ ($p = 0.0140$).

Steps 030 and 031 propagate full 3D Keplerian orbital templates, the exact two-component Gaia DR4 proper-motion covariance matrix, radial-velocity measurement noise, the scale-free $|\Delta\mathrm{RV}| < 2 v_c$ confirmation cut, and inverse-probability design weights forward through the entire measurement chain. To account for correlations among the five summary ratios (median, q80, q90, q95, and noise-corrected RMS), each forward model is evaluated using the full $5 \times 5$ empirical bootstrap covariance matrix (condition number $99.0$) via the exact 5-dof Mahalanobis $\chi^2_{\rm cov}$ and its nonparametric bootstrap tail probability $p_{\rm boot}$ (Table 4.3).

**Table 4.3:** Selection-aware Gaia DR4 RV-confirmed forward-model comparison (Steps 030–031). All models propagate exact 3D projection, two-component proper-motion covariance, RV noise, and the $|\Delta\mathrm{RV}| < 2 v_c$ selection cut. $\chi^2_{\rm cov}$ is the exact 5-dof Mahalanobis statistic using the $5 \times 5$ empirical bootstrap covariance matrix across median, q80, q90, q95, and noise-corrected RMS; $p_{\rm cov}$ is the analytic $\chi^2_5$ survival probability and $p_{\rm boot}$ the nonparametric bootstrap Mahalanobis tail probability.

| Forward Model (Thermal Orbits) | Free Params | Median Ratio | q90 Ratio | RMS Ratio | $\chi^2_{\rm ind}$ | $\chi^2_{\rm cov}$ (5 dof) | $p_{\rm cov}$ | $p_{\rm boot}$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DR4 RV-confirmed observed ($n_{\rm in}=68, n_{\rm out}=336$) | — | 1.186 | 1.268 | 1.255 | — | — | — | — |
| Newtonian control (Step 031 thermal) | 0 | 0.986 | 0.986 | 0.986 | 26.36 | 25.07 | $1.35 \times 10^{-4}$ | 0.0030 |
| Newtonian envelope (7 eccentricity laws, max) | 1 | 1.066 | 1.008 | 1.025 | — | — | — | — |
| Newtonian + 10% triples (filtered, 0.9% outer surv.) | 1 | 0.985 | 0.993 | 1.048 | — | 13.00 | 0.0234 | 0.0345 |
| Newtonian + 20% triples (filtered, 2.0% outer surv.) | 1 | 0.996 | 0.996 | 1.096 | — | 10.47 | 0.0630 | 0.0705 |
| Newtonian + 35% triples (filtered, 4.2% outer surv.) | 1 | 1.017 | 1.068 | 1.285 | — | 44.86 | $1.55 \times 10^{-8}$ | 0.0010 |
| Canonical TEP embedded operator ($u_0 = 0.1629$) | 0 | 1.237 | 1.239 | 1.235 | 1.41 | 5.33 | 0.377 | 0.368 |
| TEP embedded + environmental $u_0(\|Z\|)$ ($p = 0.5$) | 0 | 1.245 | 1.244 | 1.248 | 1.38 | — | — | — |
| TEP phenomenological ($\alpha = 0.371$, $R_s = 7$ kAU) | 2 | 1.275 | 1.281 | 1.282 | 2.19 | 3.68 | 0.596 | 0.549 |

Three conclusions follow directly from Table 4.3. First, Newtonian gravity cannot reproduce the observed outer/inner boost through RV confirmation selection, eccentricity variation (circular through $e = 0.95$), or proper-motion error underestimation (even at $2\times$ noise inflation, the Newtonian RMS ratio remains $1.004$): the thermal Newtonian null is rejected at $\chi^2_{\rm cov} = 25.07$ ($p_{\rm cov} = 1.35 \times 10^{-4}$, $p_{\rm boot} = 0.0030$). Second, hierarchical-triple contamination produces a sharply incompatible velocity morphology under the RV confirmation cut and 66-month Gaia proper-motion orbital averaging: tight spectroscopic triples are rejected by $|\Delta\mathrm{RV}| < 2 v_c$ and short-period ($P \ll 5.5$ yr) proper-motion reflex averages out over 66 months, while the small fraction of surviving intermediate/long-period companions ($0.9\%$–$4.2\%$ of outer pairs) raise the upper RMS tail ($1.048$–$1.285$) while leaving the median ($0.985$–$1.017$) and 90th percentile ($0.993$–$1.068$) near unity ($\chi^2_{\rm cov} = 10.47$–$44.86$; sharpening to $\chi^2_{\rm cov} = 46.11$, $p = 8.65 \times 10^{-9}$ in the enlarged bright sample of Table 4.4). Third, the zero-free-parameter canonical TEP two-branch embedded operator ($y = \frac{2}{3}y_\perp + \frac{1}{3}y_\parallel$ evaluated per component mass scale $r_*(M_i)$ at the fixed Solar-circle ambient scalar shear $u_0 = 0.1629$, using frozen PDE response tables) predicts a coherent multiplicative shift across every quantile (median $1.237$, q90 $1.239$, RMS $1.235$), improving the exact 5-dof Mahalanobis fit by $\Delta\chi^2_{\rm cov} = -19.74$ relative to Newtonian gravity ($\chi^2_{\rm cov} = 5.33$, $p_{\rm cov} = 0.377$, $p_{\rm boot} = 0.368$) and locating the minimum of the independent-statistic $u_0$ scan at $u_0 = 0.1629$.

Finally, Steps 029 and 032 test environmental screening in the DR4 stratified sample using a model-independent difference-in-differences estimator across 6,864 mass-matched systems ($0.8$–$2.2\,M_\odot$, $\sigma_v/v_c < 0.10$, comparing $|Z| < 100$ pc against $|Z| > 150$ pc relative to each environment's $0.5$–$1$ kAU baseline). High-$|Z|$ binaries exhibit an earlier RMS rise, with a mean 1–8 kAU differential increment of $+0.076$ (95% CI $[+0.006, +0.145]$, $p = 0.0166$) and a $5\%$ increment crossing at $1{,}032$ AU (high-$|Z|$; versus $2{,}689$ AU low-$|Z|$; ordering preserved in $98.1\%$ of bootstrap draws). Diagnostic decomposition shows that the raw 1–2 kAU second-moment jump ($+0.112$) is partly amplified by a distance-dependent growth of extreme $\tilde{v} > 1.5$ outliers across noise shells and small baseline-bin counts ($n = 101$–$219$), explaining why tighter $\sigma_v/v_c < 0.05$ cuts suppress the raw difference-in-differences signal. Restricting to a common distance window ($200$–$450$ pc, $n_{\rm low} = 1{,}753$, $n_{\rm high} = 1{,}558$) preserves both the all-velocity difference-in-differences excess ($+0.075$, $p = 0.041$) and a clean low-velocity-core ($\tilde{v} < 1.5$) excess in the 4–16 kAU transition regime ($+0.031$). Propagating the canonical embedded operator through the exact mass and $|Z|$ mixture (Step 032) confirms that Newtonian gravity ($0.000$, $\chi^2 = 7.19$) and constant-$u_0$ embedded models ($-0.0015$, $\chi^2 = 7.49$) fail in the responsive 2–16 kAU window (observed $+0.065$), whereas density-scaled ambient shear $u_0(|Z|) = u_{\rm mid}[\rho_b(|Z|)/\rho_b(47\text{ pc})]^p$ predicts $+0.038$ ($p = 0.5$, $\chi^2 = 1.33$, $z = -1.09$) to $+0.044$ ($p = 2/3$, $\chi^2 = 1.03$, $z = -0.87$), achieving quantitative agreement with the observed environmental differential.

### 4.4 Expanded Bright RV-Confirmed Validation, Gaia DR4 Spectroscopic Masses, and Direct RV Environmental Test

To reduce small-sample uncertainty in the RV-confirmed inner baseline ($n_{\rm in} = 68$ in the 50k stratified sample) and replace the external photometric mass-luminosity prior with direct Gaia DR4 RVS spectroscopy, Step 033 ingests all 6,041 bright inner pairs ($s < 1$ kAU, both $G < 13.5$), all 10,376 bright outer pairs ($s \ge 10$ kAU, both $G < 15.0$), and 6,000 intermediate pairs ($1$–$10$ kAU, both $G < 13.5$) from the 358,370-pair parent catalog, joining `gaiadr4.gaia_source` directly with `gaiadr4.ap_rvs` (calibrated spectroscopic metallicities and FLAME spectroscopic masses) and `gaiadr4.nss_acceleration_astro` (66-month epoch-astrometry acceleration solutions). This yields 21,924 complete pairs ($43{,}848$ unique binary stars, zero shared stars across pairs, from 44,333 unique stars ingested prior to dropping 485 single-component stars whose DR3 partner lacked a direct DR4 identifier match; 16,352 clean noise-budgeted pairs; 16,051 with finite two-component DR4 RVs).

Direct spectroscopic calibration across 9,302 clean main-sequence stars with Gaia DR4 `mass_flame_spec` (and 12,236 stars with `mh_gspspec`) yields an empirical color-mass slope $\beta_{\rm MLR} = 0.484 \pm 0.009$ ($r = +0.493$, $p < 10^{-300}$), replacing the literature prior completely. Scale-free RV confirmation ($|\Delta\mathrm{RV}| < 2 v_c$, $\sigma(\Delta\mathrm{RV}) < 1\,\mathrm{km\,s^{-1}}$, $|\Delta\pi|/\sigma_\pi < 3$) selects 3,633 wide-binary candidates ($n_{\rm in} = 1{,}271$, $n_{\rm out} = 672$; local sky-shuffle control rate $0.258\%$ versus $7.46\%$ observed, estimated association fraction $ 96.5\%$). Every one of the five outer-to-inner ratio statistics individually clears unity: median $1.102$ (95% CI $[1.024, 1.178]$, $p = 0.0045$), q80 $1.093$ ($[1.037, 1.157]$, $N_{\rm cross}=0$), q90 $1.132$ ($[1.055, 1.206]$, $p = 0.0005$), q95 $1.235$ ($[1.144, 1.349]$, $N_{\rm cross}=0$), and noise-corrected RMS $1.145$ ($[1.090, 1.204]$, $N_{\rm cross}=0$). Excluding every binary with a 66-month `nss_acceleration_astro` companion solution yields RMS ratio $1.150$ ($n_{\rm in}=1{,}244$, $n_{\rm out}=670$, $N_{\rm cross}=0$), and combining non-variable, no-acceleration, $\mathrm{RUWE} < 1.1$, and RV-GOF $< 2.0$ cuts simultaneously yields $1.156$ ($n_{\rm in}=427$, $n_{\rm out}=305$, $N_{\rm cross}=0$).

Computing orbital velocities directly from Gaia DR4 FLAME spectroscopic stellar masses (`mass_flame_spec`, $n_{\rm in} = 829$, $n_{\rm out} = 395$, removing the empirical color-magnitude MLR prior while retaining DR4's evolutionary FLAME+GSP-Spec pipeline) corrects a mild photometric mass overestimate in distant bright turnoff/subgiant outer stars and raises the observed outer-to-inner ratios to median $1.137$, q80 $1.111$, q90 $1.166$, q95 $1.290$, and RMS $1.184$ ($N_{\rm cross}=0$; Table 4.4). Note that the difference between the DR3 headline linear median excess ($\tilde{v}_{\rm sat} = 1 + \alpha_{\rm sat} = 1.366$, normalized over $50$–$270$ AU with photometric MLR and no RV cut) and this bright DR4 RV-confirmed `mass_flame_spec` RMS ratio ($1.184$ raw; $1.176$ after 3D perspective subtraction, normalized over $s < 1$ kAU) may reflect three physical and methodological differences: the broader inner normalization window ($s < 1$ kAU versus $50$–$270$ AU, which Paper 13 showed lowers the apparent ratio from $1.37$ to $\sim 1.24$), the higher stellar mass of the bright RVS-selected sample ($M_{\rm spec} \approx 2.1\,M_\odot$ versus $1.2\,M_\odot$ in DR3, shifting $r_*(M) \propto M^{1/2}$ outward by $\sim 32\%$), and differences in RV selection and mass estimation. In exact $5 \times 5$ covariance Mahalanobis testing, Newtonian gravity is disfavored at $\chi^2_{\rm cov} = 35.36$ ($p_{\rm cov} = 1.27 \times 10^{-6}$, $N_{\rm exceed}=0$) and 20% unified 66-month filtered hierarchical triples at $\chi^2_{\rm cov} = 46.11$ ($p_{\rm cov} = 8.65 \times 10^{-9}$, $N_{\rm exceed}=0$, predicting median $0.987$, q90 $1.004$, RMS $1.087$), while the embedded TEP operator improves the fit by $\Delta\chi^2_{\rm cov} = -19.13$ at the fixed Solar-circle benchmark $u_0 = 0.1629$ ($\chi^2_{\rm cov} = 16.23$) and by $\Delta\chi^2_{\rm cov} = -22.30$ at $u_0 = 0.20$ ($\chi^2_{\rm cov} = 13.06$, predicting RMS $1.197$ versus $1.184$ observed). Testing the upward quantile tilt from median ($1.137$) to q95 ($1.290$) with a symmetric Hwang et al. (2022) eccentricity gradient (inner thermal $f(e) = 2e$ transitioning to outer superthermal $f(e) = 3e^2$) worsens Newtonian gravity to $\chi^2_{\rm cov} = 42.10$ ($p_{\rm cov} = 5.63 \times 10^{-8}$) while improving both midplane TEP ($\chi^2_{\rm cov} = 12.34$, $p_{\rm boot} = 0.034$, $\Delta\chi^2_{\rm cov} = -29.76$ versus Newton) and per-system density-scaled TEP $u_0(|Z|)$ ($\chi^2_{\rm cov} = 12.95$, $p_{\rm boot} = 0.029$). Within the RV-confirmed sample itself, lower-mass binaries ($M_{\rm tot} < 2.0\,M_\odot$) exhibit a larger RMS ratio ($1.178$) than higher-mass binaries ($M_{\rm tot} \ge 2.0\,M_\odot$, $1.093$), and restricting to $d < 350$ pc yields a high-$|Z|$ minus low-$|Z|$ RMS excess of $+0.038$ in the $1$–$10$ kAU transition window ($n_{\rm low} = 720$, $n_{\rm high} = 247$, one-sided Mann–Whitney $p = 0.021$) and $+0.030$ at $s \ge 10$ kAU ($n_{\rm low} = 258$, $n_{\rm high} = 97$).

**Table 4.4:** Expanded bright Gaia DR4 RV-confirmed validation using direct FLAME spectroscopic stellar masses (`mass_flame_spec`, $n_{\rm in} = 829$, $n_{\rm out} = 395$, removing the empirical color-magnitude MLR prior; Step 033) and exact $5 \times 5$ bootstrap covariance Mahalanobis tests, including symmetric Hwang et al. (2022) eccentricity-gradient controls (inner thermal $f(e) = 2e$ to outer superthermal $f(e) = 3e^2$).

| Model (Pure Spectroscopic-Mass Sample) | Free Params | Median Ratio | q90 Ratio | RMS Ratio | $\chi^2_{\rm cov}$ (5 dof) | $p_{\rm cov}$ | $p_{\rm boot}$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| DR4 RV-confirmed `mass_flame_spec` observed | — | 1.137 | 1.166 | 1.184 | — | — | — |
| Newtonian thermal control | 0 | 0.976 | 0.988 | 0.987 | 35.36 | $1.27 \times 10^{-6}$ | 0.0000 |
| Newtonian + eccentricity gradient (th $\to$ st) | 0 | 0.916 | 0.989 | 0.962 | 42.10 | $5.63 \times 10^{-8}$ | 0.0000 |
| Newtonian + 20% triples (filtered, 66-mo avg) | 1 | 0.987 | 1.004 | 1.087 | 46.11 | $8.65 \times 10^{-9}$ | 0.0000 |
| Canonical TEP embedded ($u_0 = 0.1629$) | 0 | 1.225 | 1.249 | 1.243 | 16.23 | 0.0062 | 0.0095 |
| Corpus midplane TEP embedded ($u_0 = 0.20$) | 0 | 1.180 | 1.203 | 1.197 | 13.06 | 0.0229 | 0.0285 |
| Corpus midplane TEP ($u_0 = 0.20$) + ecc. gradient | 0 | 1.116 | 1.199 | 1.174 | 12.34 | 0.0304 | 0.0340 |
| Per-system $u_0(\|Z\|)$ TEP ($p = 2/3$) + ecc. gradient | 0 | 1.147 | 1.230 | 1.202 | 12.95 | 0.0238 | 0.0290 |

*Note on $u_0$ normalization:* Table 4.4 reports Step 033's exploratory $u_0 = 0.20$ scan alongside the fixed $u_0 = 0.1629$ benchmark before introducing the unified midplane normalization $u_{\rm mid} = 0.35$ (counted explicitly as $k = 1$ with DR3-fixed $p = 1/2$, or $k = 2$ with $p = 2/3$) in Tables 4.6, 4.8, and 4.10c below.

### 4.5 Multi-Model Acceleration-Domain Validation, 3D Perspective Correction, Distance-Shell Decomposition, and Conservation Controls

To evaluate geometric projection effects, distance-shell structure, orbital conservation laws, full DR4 multiplicity vetoes, and competing gravity models on a uniform spectroscopic-mass baseline, Step 035 analyzes the complete RV-confirmed Gaia DR4 `mass_flame_spec` sample ($N = 2{,}798$ binaries spanning $100$ AU to $45{,}000$ AU: $1{,}239$ inner $< 1$ kAU, $1{,}164$ intermediate $1$–$10$ kAU, and $395$ outer $\ge 10$ kAU). Exact 3D ICRS spherical-geometry perspective subtraction using each binary's weighted mean parallax and systemic Gaia DR4 radial velocity reduces the raw outer-to-inner RMS ratio slightly from $1.203$ to $1.176$ (95% CI $[1.104, 1.252]$, $N_{\rm cross}=0$; median ratio $1.118$).

Before fitting any physical gravity model, Table 4.5 presents the model-independent empirical decomposition across distance shells, conservation laws, angular geometry, full DR4 non-single-star vetoes, and velocity truncation. Splitting explicitly by heliocentric distance clarifies where the excess arises: inside the local midplane shell ($d < 200$ pc, median $d = 111$ vs $140$ pc, $|Z| = 48$ vs $57$ pc, $n_{\rm in} = 1{,}011$, $n_{\rm out} = 129$), the outer-to-inner RMS ratio is $1.115$ (95% CI $[1.022, 1.214]$, $p = 0.0070$; median ratio $1.128$); inside the intermediate shell ($200 \le d < 450$ pc, median $d = 245$ vs $295$ pc, $|Z| = 127$ vs $135$ pc, $n_{\rm in} = 227$, $n_{\rm out} = 192$), the ratio is $1.084$ ($[0.982, 1.198]$, $p = 0.052$; median ratio $1.083$); across the common distance range ($d < 450$ pc, $n_{\rm in} = 1{,}238$, $n_{\rm out} = 321$), the ratio is $1.113$ ($[1.047, 1.184]$, $N_{\rm cross}=0$). In the distant outer shell ($d \ge 450$ pc, median $d = 541$ pc, median $|Z| = 171$ pc, $n_{\rm out} = 74$, where inner $s < 1$ kAU binaries fall below $2''$ resolution and only $n_{\rm in} = 1$ exists), outer RMS rises to $0.836$ overall ($0.719$ for the $n = 69$ low-velocity-core pairs with $\tilde{v} < 1.5$), reflecting both higher vertical height $|Z|$ and 5 of the 7 outer pairs with $\tilde{v} \ge 1.5$. Both the full sample ($1.176$) and the distance-restricted $d < 450$ pc sample ($1.113$) are carried forward through every model test below.

The geometric checks give similar central values (Table 4.5). Decomposing perspective-corrected sky-plane velocities into radial ($\hat{s}$) and tangential ($\hat{s}_\perp$) components yields similar outer-to-inner ratios under exact $2\times 2$ proper-motion covariance projection ($R_{\rm rad} = 1.177$, $p = 0.0003$; $R_{\rm tan} = 1.174$, $p = 0.0007$; isotropy ratio $R_{\rm rad}/R_{\rm tan} = 1.003$; position-velocity angle $\gamma$ median $41.4^\circ$ inner versus $43.0^\circ$ outer, KS $p = 0.478$). These projected statistics alone do not identify unbound flybys. Holding on-sky angular separation fixed in $\theta \in [20'', 80'']$ still yields a $+16.5\%$ rise from $s < 5$ kAU ($n = 167$, RMS $0.616$) to $s \ge 10$ kAU ($n = 219$, RMS $0.717$; ratio $1.165$, $p = 0.0037$). Removing every binary with any component listed in any of the four Gaia DR4 Non-Single-Star tables (`nss_acceleration_astro`, `nss_two_body_orbit`, `nss_non_linear_spectro`, and partner-matched third-star $<4''$ `nss_resolved_pair` triples) leaves $n_{\rm in} = 1{,}125$, $n_{\rm out} = 373$ and yields RMS ratio $1.178$ ($[1.106, 1.259]$, $N_{\rm cross}=0$; and $1.119$, $[1.046, 1.190]$, $p = 0.0010$ inside $d < 450$ pc). Intersecting that full DR4 NSS veto with `ipd_frac_multi_peak` $= 0$, $\mathrm{RUWE} < 1.1$, $\mathrm{RV\text{-}GOF} < 2.0$, and photometric non-variability ($n_{\rm in} = 443$, $n_{\rm out} = 203$) yields $1.203$ ($[1.094, 1.318]$, $p < 0.0003$). Noise-completeness and inflation checks confirm stability: propagating parallax and systemic-RV perspective uncertainties shifts the RMS ratio by $<10^{-5}$, and inflating $\sigma_v$ by $1.25\times$ or $1.50\times$ moves it only to $1.175$ and $1.174$. Restricting strictly to the low-velocity core ($\tilde{v} < 1.5$, excluding all 7 outer systems with $\tilde{v} \ge 1.5$) retains $1.119$ overall ($N_{\rm cross}=0$) and $1.096$ inside $d < 450$ pc ($p = 0.0020$). The truncated samples possess their own selection function; simulations and observations are therefore compared under identical velocity cuts. Splitting by spectroscopic mass ($M_{\rm spec} < 2.0\,M_\odot$ versus $\ge 2.0\,M_\odot$) shifts the empirical projected transition separation outward from $s \approx 6.5$ kAU to $s \approx 8.6$ kAU (corresponding to projected $g_N(s) \approx 1.7 \times 10^{-10}\,\mathrm{m\,s^{-2}} \approx 0.5\,g_t$ after embedded PDE projection and sample averaging) while collapsing both branches onto one curve in internal acceleration $g_N = G M_{\rm spec}/s^2$ ($\chi^2_3 = 0.96$, $p = 0.811$); fitting the mass-scaling exponent $R_s \propto M^q$ directly confirms full consistency with $q = 1/2$ ($\Delta\chi^2 < 0.1$ from the free-amplitude minimum), while noting that the $1.6$–$2.5\,M_\odot$ RV-confirmed mass range alone yields $\Delta\chi^2 < 0.5$ between $q = 0, 1/3,$ and $1/2$ (Step 039).

**Table 4.5:** Model-independent distance-shell, conservation, geometry, full DR4 NSS multiplicity, and low-velocity-core controls on RV-confirmed Gaia DR4 `mass_flame_spec` wide binaries with exact 3D spherical perspective subtraction (Step 035; 4,000 bootstrap draws, where 0 crossings denotes zero resamples at or below unity).

| Control / Distance Shell | $n_{\rm in} / n_{\rm out}$ | Med. $d_{\rm in}/d_{\rm out}$ (pc) | Measured Statistic | 95% Bootstrap CI | $p$-value |
| --- | --- | --- | --- | --- | --- |
| Primary RV + `mass_flame_spec` + 3D persp. corr. | 1,239 / 395 | 126 / 263 | RMS ratio $1.176$ | $[1.104, 1.252]$ | 0 crossings |
| Distance shell: $d < 200$ pc (midplane $\|Z\|=48/57$ pc) | 1,011 / 129 | 111 / 140 | RMS ratio $1.115$ (med $1.128$) | $[1.022, 1.214]$ | $0.0070$ |
| Distance shell: $200 \le d < 450$ pc ($\|Z\|=127/135$ pc) | 227 / 192 | 245 / 295 | RMS ratio $1.084$ (med $1.083$) | $[0.982, 1.198]$ | $0.052$ |
| Distance-restricted sample ($d < 450$ pc) | 1,238 / 321 | 126 / 228 | RMS ratio $1.113$ | $[1.047, 1.184]$ | 0 crossings |
| Distant outer shell ($d \ge 450$ pc, $\|Z\|=171$ pc) | 1 / 74 | 456 / 541 | Outer RMS $0.836$ ($0.719$ for $\tilde{v}<1.5$) | — | — |
| Full DR4 NSS veto (all 4 NSS tables, partner-matched $<4''$) | 1,125 / 373 | 125 / 265 | RMS ratio $1.178$ | $[1.106, 1.259]$ | 0 crossings |
| Full DR4 NSS veto inside $d < 450$ pc | 1,124 / 302 | 125 / 231 | RMS ratio $1.119$ | $[1.046, 1.190]$ | $0.0010$ |
| Strict 7-cut purity (all 4 NSS + `ipd`$=0$, $\mathrm{RUWE}<1.1$, nonvar, RV-GOF$<2$) | 443 / 203 | 136 / 296 | RMS ratio $1.203$ | $[1.094, 1.318]$ | 0 crossings |
| Bound-core subset only ($\tilde{v} < 1.5$; all $d$ / $d < 450$ pc) | 1,239 / 388 | 126 / 258 | RMS ratio $1.119$ ($1.096$ for $d<450$) | $[1.057, 1.181]$ | 0 crossings |
| Sky-plane radial vs. tangential conservation | 1,239 / 395 | 126 / 263 | $R_{\rm rad}=1.177$, $R_{\rm tan}=1.174$ ($1.003$) | $[0.903, 1.114]$ | $\gamma$ KS $0.478$ |
| Fixed angular separation ($\theta \in [20'', 80'']$; $s<5$ vs $\ge 10$ kAU) | 167 / 219 | — | RMS ratio $1.165$ | $[1.044, 1.306]$ | $0.0037$ |
| Mass-split acceleration collapse ($M < 2$ vs $\ge 2\,M_\odot$) | 1,400 / 1,398 | — | Common $g_N$ curve $\chi^2_3 = 0.96$ | $s_{\rm trans}: 6.5 \to 8.6$ kAU | $0.811$ (consistent) |

The six lower-acceleration bins are evaluated relative to the mean of two high-acceleration reference bins. In each bootstrap replicate, the reference and all six ratios are recomputed simultaneously. Channel 2 removes all stars present in Channel 1 before constructing three sampling-weighted differences in differences at 2–4, 4–8, and 8–16 kAU. Each contrast subtracts the high-minus-low height difference at 0.5–1 kAU. Here 4,774 strictly star-disjoint environmental systems contribute.

For residual vector $r$ and empirical bootstrap covariance $C$, each goodness-of-fit score is $r^T C^{-1}r$. The two channel scores are combined under a block-diagonal joint covariance. Disjoint identifiers guarantee zero shared stars between the acceleration-curve and environmental-stratification samples. The nominal degrees of freedom subtract one parameter for a calibrated normalization of 0.35 at 47 pc or an adjusted triple fraction, and a second when the density exponent is varied. The thermal Newtonian and fixed external-field baselines have no fitted parameters. Shared calibration errors can still correlate disjoint samples.

**Table 4.6.** Joint profile distances. The acceleration and environmental columns use separate sets of stars. The final column uses the stated nominal degrees of freedom.

| Prescription | Acceleration (6) | Height (3) | Total | df | Nominal p |
| --- | --- | --- | --- | --- | --- |
| Newton, thermal | 31.05 | 4.77 | 35.82 | 9 | 4.27e-05 |
| Newton, superthermal | 30.57 | 4.64 | 35.21 | 9 | 5.48e-05 |
| Newton + 20% triples | 7.71 | 1.91 | 9.62 | 8 | 0.293 |
| EFE, Standard | 20.57 | 4.89 | 25.46 | 9 | 0.00251 |
| EFE, McGaugh RAR | 2.17 | 5.12 | 7.29 | 9 | 0.607 |
| EFE, Simple | 1.47 | 5.12 | 6.59 | 9 | 0.68 |
| TEP, Solar benchmark | 16.20 | 5.08 | 21.28 | 9 | 0.0115 |
| TEP, constant 0.35 | 3.82 | 4.89 | 8.71 | 8 | 0.367 |
| TEP, density exponent 1/2 | 3.36 | 1.56 | 4.91 | 8 | 0.767 |
| TEP, density exponent 2/3 | 3.52 | 1.34 | 4.87 | 7 | 0.676 |

![Spectroscopic-mass sample](results/figures/step_035_multimodel_dr4_validation.png)

**Figure 1.** Spectroscopic-mass sample. Panels show the acceleration profile, mass split, geometric controls and a selection of joint profile scores. The reference bins are common to each normalized curve.

### 4.6 Deep AP-XP FLAME Expansion, Five-Channel 66-Month Multiplicity Census, and Dust-Controlled Vertical $|Z|$ Discriminator (Step 036)

Because `gaiadr4.ap_rvs` (`mass_flame_spec`) is restricted to bright stars ($G \lesssim 14$), Step 036 extends the RV-confirmed validation across the half-billion-star `gaiadr4.ap_xp` (`mass_flame`, covering $\sim 5 \times 10^8$ stars) catalog under the exact single-star baseline astrometric purity criteria of Step 001 ($\mathrm{RUWE} < 1.2$, `ipd_frac_multi_peak` $\le 2\%$, parallax $\mathrm{S/N} > 20$, proper-motion $\mathrm{S/N} > 10$), simultaneously joining all 18,009 unique stars against five live 66-month Gaia DR4 multiplicity channels: `nss_acceleration_astro`, `nss_two_body_orbit`, exact partner-matched third-star `nss_resolved_pair` ($< 4''$, explicitly distinguishing $1{,}479$ self-confirmed close binary pairs where the resolved partner is the binary companion itself from $127$ genuine third-star hierarchical triples), `rvs_two_body_orbit`, and the spectroscopic double-lined binary fraction `fraction_double_lined` in `gaiadr4.all_source_rvs`. Across 12,526 overlapping stars with both catalogs, `ap_xp.mass_flame` agrees tightly with `ap_rvs.mass_flame_spec` (median ratio $1.0164$, MAD scatter $0.0684$, Pearson $r = 0.8961$), enlarging the exact 3D-perspective-corrected FLAME-mass RV binary sample by $+56\%$ to $N = 4{,}354$ pairs ($1{,}790$ inner $<1$ kAU, $1{,}903$ intermediate $1$–$10$ kAU, $661$ outer $\ge 10$ kAU).

This live multi-table join yields three empirical tests of hidden triples, vertical screening, and competing gravity models (Table 4.7; Figure 2). First, the fraction flagged for multiplicity is numerically lower in wide outer binaries than in inner binaries: combining all five Gaia DR4 non-single-star and SB2 channels flags $10.17\%$ ($182/1{,}790$) of inner binaries versus $8.17\%$ ($54/661$) of outer binaries ($-2.00$ percentage points, Fisher exact $p = 0.143$; four-channel union $9.66\%$ versus $6.81\%$, $p = 0.0306$; individually $2.35\%$ versus $0.30\%$ in `nss_acceleration_astro`, $7.49\%$ versus $6.35\%$ in `nss_two_body_orbit`, $0.50\%$ versus $1.51\%$ in partner-matched $< 4''$ `nss_resolved_pair` candidate third-star systems, $0.00\%$ versus $0.00\%$ in `rvs_two_body_orbit`, and $0.61\%$ versus $1.82\%$ in RVS SB2). Removing every pair flagged in any of the five channels ($N = 3{,}973$ pairs; $n_{\rm in} = 1{,}608$, $n_{\rm out} = 607$) raises the outer-to-inner RMS boost from $1.177$ ($[1.122, 1.236]$) to $1.185$ ($[1.127, 1.246]$, $N_{\rm cross}=0$; $1.188$ under the four-channel veto), with isotropic radial and tangential components ($R_{\rm rad} = 1.173$, $R_{\rm tan} = 1.200$, $R_{\rm rad}/R_{\rm tan} = 0.978$). Using pure `ap_xp.mass_flame` masses exclusively yields $1.151$ ($[1.096, 1.207]$, $N_{\rm cross}=0$), imposing twelve simultaneous purity cuts yields $1.196$ ($n = 545/283$, $[1.104, 1.291]$, $N_{\rm cross}=0$; eleven-fold $1.198$), and excluding all $\tilde{v} \ge 1.5$ systems on top of the five-channel multiplicity veto leaves a clipped RMS ratio of $1.132$ ($[1.082, 1.185]$, $n = 1{,}607/596$, $N_{\rm cross}=0$).

Second, across the 3,973 five-channel-vetoed binaries, the point estimates exceed unity across the following controls (Table 4.7): Northern Galactic hemisphere ($b > 0$, $n = 793/302$: $1.163$, $p = 0.0003$), Southern Galactic hemisphere ($b < 0$, $n = 815/305$: $1.206$, $N_{\rm cross}=0$), pure main-sequence stars excluding all subgiants and giants (`evolstage_flame` $< 360$ for both components, $n = 1{,}271/433$: $1.158$, $N_{\rm cross}=0$), spectroscopic metallicity subsamples ($[\mathrm{M/H}] \ge -0.1$ thin disk, $n = 994/384$: $1.143$, $p < 0.0003$; $[\mathrm{M/H}] < -0.1$ thicker older disk, $n = 614/223$: $1.255$, $N_{\rm cross}=0$), and strict distance shells ($d < 200$ pc, $n = 1{,}213/168$: $1.135$, $p = 0.0010$; $200$–$450$ pc, $n = 393/318$: $1.125$, $p = 0.0017$; $d < 450$ pc, $n = 1{,}606/486$: $1.144$, $N_{\rm cross}=0$). Low- and high-mass branches ($n = 1{,}916$ versus $2{,}057$) collapse onto one common $g_N$ curve ($\chi^2_3 = 2.98$, $p = 0.394$).

In the common 200–450 pc window, the spectroscopic outer sample gives a high-minus-low RMS difference of $+0.120$ (95% bootstrap interval $[+0.013,+0.223]$, 69 low and 80 high). Spectroscopic and extinction-restricted samples are analyzed separately, and the inner contrast is $+0.004\pm0.045$. Neither outer group contains speeds above 1.5. This comparison uses a common distance window. The separate 1:1 matched intervals in §4.8 all include zero.

**Table 4.7:** Deep Gaia DR4 `ap_xp` FLAME-mass expansion ($N = 4{,}354$ RV-confirmed binaries; $3{,}973$ five-channel-vetoed), invariance controls, dust-controlled vertical $|Z|$ discriminator, and enlarged strictly disjoint 9-bin comparison (Step 036).

| Subset / Control (Step 036) | Sample ($n_{\rm in} / n_{\rm out}$) | Measured Statistic | 95% Bootstrap CI / Note | $p$-value |
| --- | --- | --- | --- | --- |
| All deep FLAME-mass RV binaries (3D persp. corr.) | 1,790 / 661 | RMS ratio $1.177$ | $[1.122, 1.236]$ | 0 crossings |
| Pure `ap_xp.mass_flame` only (zero `ap_rvs`) | 1,790 / 661 | RMS ratio $1.151$ | $[1.096, 1.207]$ | 0 crossings |
| Veto all 5 66-month multiplicity channels (incl. $<4''$ triples) | 1,608 / 607 | RMS ratio $1.185$ | $[1.127, 1.246]$ (4-ch: $1.188$) | 0 crossings |
| Twelve-fold max purity (5 mult. + `ipd`$=0$ + $\mathrm{RUWE}<1.1$ + nonvar + RV-GOF$<2$) | 545 / 283 | RMS ratio $1.196$ | $[1.104, 1.291]$ (11-fold: $1.198$) | 0 crossings |
| Zero-outlier low-velocity core ($\tilde{v} < 1.5$, 5-channel vetoed) | 1,607 / 596 | RMS ratio $1.132$ | $[1.082, 1.185]$ | 0 crossings |
| Galactic hemisphere split: North ($b > 0$) / South ($b < 0$) | 793/302; 815/305 | $1.163$ / $1.206$ | $[1.080,1.256]$ / $[1.125,1.291]$ | $0.0003$ / 0 crossings |
| Pure main-sequence only (`evolstage_flame` $< 360$, both stars) | 1,271 / 433 | RMS ratio $1.158$ | $[1.092, 1.227]$ | 0 crossings |
| Spectroscopic metallicity: rich ($[\mathrm{M/H}]\ge -0.1$) / poor ($<-0.1$) | 994/384; 614/223 | $1.143$ / $1.255$ | $[1.070,1.215]$ / $[1.154,1.360]$ | 0 crossings / 0 crossings |
| Distance shells (5-ch vetoed): $d<200$ / $200$–$450$ / $d<450$ pc | 1213/168; 393/318; 1606/486 | $1.135$ / $1.125$ / $1.144$ | All shells strictly $> 1$ | $0.0010$ / $0.0017$ / 0 crossings |
| Common distance window ($200$–$450$ pc) 5-ch RVS-spec vertical $\|Z\|$ step | 69 low vs 80 high $\|Z\|$ | $0.562 \to 0.682$ ($\Delta = +0.120$) | $[+0.013, +0.223]$; TEP (2/3) $+0.064$, TEP (1/2) $+0.035$, RAR $-0.001$ | $0.01475$ (1-sided) |
| Mass-free Kepler invariant $\Delta v\sqrt{s/10^4\,\mathrm{AU}}$ ($200$–$450$ pc) | 73 low vs 90 high $\|Z\|$ | $0.258 \to 0.294\,\mathrm{km\,s^{-1}}$ | $\Delta = +0.037 \pm 0.023\,\mathrm{km\,s^{-1}}$ ($M: 2.24\to 2.11\,M_\odot$) | $0.0553$ (1-sided) |
| Stars excluded from the second channel | 532 overlapping pairs | 4,700 systems retained | See Table 4.8 | — |

**Table 4.8.** Joint profile distances. The acceleration and environmental columns use separate sets of stars. The final column uses the stated nominal degrees of freedom.

| Prescription | Acceleration (6) | Height (3) | Total | df | Nominal p |
| --- | --- | --- | --- | --- | --- |
| Newton, thermal | 48.30 | 5.23 | 53.53 | 9 | 2.32e-08 |
| Newton + 20% triples | 10.50 | 2.22 | 12.73 | 8 | 0.122 |
| EFE, Standard | 33.12 | 5.36 | 38.48 | 9 | 1.43e-05 |
| EFE, McGaugh RAR | 9.46 | 5.61 | 15.07 | 9 | 0.0891 |
| TEP, constant 0.35 | 6.86 | 5.34 | 12.20 | 8 | 0.142 |
| TEP, density exponent 1/2 | 7.32 | 1.83 | 9.15 | 8 | 0.329 |
| TEP, density exponent 2/3 | 8.37 | 1.55 | 9.92 | 7 | 0.193 |

![Extended FLAME sample](results/figures/step_036_deep_apxp_multiplicity_and_z.png)

**Figure 2.** Extended FLAME sample. Spectroscopic and XP mass comparison, internal companion flags, velocity ratios under stricter cuts and vertical contrasts in a common distance interval.

### 4.7 Predictions on withheld systems

We calibrated the density-law normalization using only the 1,025 inner and 135 outer systems with $|Z| < 100$ pc and $d < 200$ pc. The training ratio was 1.128 ± 0.049. With exponent 1/2 and a 47 pc anchor, we obtained $u_{\rm mid}=0.425\pm 0.159$. Each simulated system uses the screened total-mass response and its own measurement errors. We averaged the accepted squared speeds within each system before averaging across the selected systems. Membership and astrometric uncertainties are conditioned on the observed selection.

**Table 4.9.** Predictions with the normalization frozen. Only the first three rows enter the joint height statistic.

| Height or sample | Inner / outer | Observed RMS ratio | TEP | Newton |
| --- | --- | --- | --- | --- |
| Below 80 pc, distance ≥ 200 pc | 138 / 120 | 1.144 ± 0.084 | 1.131 | 1.007 |
| 80–160 pc outside training | 300 / 144 | 1.140 ± 0.060 | 1.148 | 1.000 |
| At least 160 pc | 145 / 208 | 1.211 ± 0.068 | 1.200 | 1.004 |
| Stratified RV transfer | 35 / 277 | 1.212 ± 0.118 | 1.141 | 0.993 |

The three disjoint strata give $\chi^2=0.069$ for the fixed prediction and 17.48 for thermal Newton with three components. Including the common calibration uncertainty as a rank-one covariance contribution gives 0.062 for TEP. The unusually small residuals warrant replication. The three ratios also admit a common fitted amplitude, so this test principally distinguishes the excess from unity. It has limited power to resolve the height trend.

The last row removes 150 candidates sharing training stars from the stratified sample. It uses that sample’s original selection and weights. Over the median, 80th, 90th and 95th percentiles and RMS ratio, the five-dimensional distances are 2.31 for TEP ($p=0.805$) and 7.48 for thermal Newton ($p=0.187$). This transfer does not distinguish the models decisively.

For the 3,973 systems passing five internal vetoes we simulated 30 triple populations under both threshold and probabilistic detection. We estimated a joint bootstrap covariance for RMS, median, RMS below 1.5 and the outer fraction above 1.5. The smallest four-dimensional distances were 37.44 and 33.99, respectively. The highest predicted clipped ratios were 1.013 and 1.030, compared with 1.132. These are grid extrema. We make no post-selection significance claim and impose no fixed height penalty.

In a separate continuous regression across all 607 outer systems ($d \approx 50$–$600$ pc), the unadjusted log-density coefficient is $+0.015$ because distance–height collinearity and midplane dust extinction ($A_0$) confound the all-distance mix. Restricting to the common-support $180$–$450$ pc distance shell and controlling simultaneously for $(\ln d, \ln M, \ln s)$ and extinction $A_0$ restores the negative density slope ($-0.085 \pm 0.071$ in 6-channel RVS spectroscopic pairs; $-0.066 \pm 0.059$ across all FLAME pairs; Step 041), matching the predicted sign while remaining limited by bright outer sample size.

### 4.8 Uniform magnitude selection and wider companion searches

Of 49,381 candidate pairs, 7,083 met the DR4 quality, mass and RV conditions including $G_{\max} < 14.5$. The endpoint samples contain 1,871 inner and 666 outer pairs before vetoes. The local secondary-RV shuffle produced a mean of 15.2 outer passes per trial in 500 trials on the pre-veto carrier. The comparison tests accidental RV agreement conditional on the parent catalogue. It cannot identify unbound co-moving neighbours.

A total of 569,292 distinct nested level-9 HEALPix pixels were queried, covering the full projected 250 kAU disc at each pair distance. The query returned 1,458,659 distinct field sources prior to final neighbour cuts. Reliable companions require parallax signal-to-noise above six, parallax agreement within three combined standard errors, and transverse-velocity differences below 5 km/s. A three-dimensional search of the parent catalogue supplies an additional veto.

**Table 4.10a.** Velocity ratios under nested selection and alternative estimators. The last four rows start from the 100 kAU sample.

| Selection or estimator | All pairs | Inner / outer | Ratio | 95% bootstrap interval |
| --- | --- | --- | --- | --- |
| Before vetoes | 7,083 | 1,871 / 666 | 1.175 | [1.121, 1.232] |
| Five internal vetoes | 6,509 | 1,682 / 612 | 1.182 | [1.125, 1.243] |
| Plus 100 kAU veto | 6,228 | 1,592 / 583 | 1.187 | [1.127, 1.250] |
| Plus 250 kAU veto | 5,494 | 1,435 / 503 | 1.174 | [1.110, 1.244] |
| Huber | 6,228 | 1,592 / 583 | 1.142 | [1.082, 1.206] |
| Interquartile mean | 6,228 | 1,592 / 583 | 1.150 | [1.086, 1.221] |
| Speed below 1.5 | 6,200 | 1,591 / 572 | 1.131 | [1.079, 1.184] |
| Speed below 1.25 | 6,102 | 1,582 / 554 | 1.085 | [1.037, 1.132] |

The inner and outer noise-corrected RMS speeds are 0.583 and 0.692. Welch tests on the individual corrected squared speeds give $t=5.81$ (two-sided $p=9.12\times10^{-9}$) and, after restricting both groups to normalized speeds below 1.5, $t=4.89$ ($p=1.24\times10^{-6}$). These test equal second moments in the selected populations. Deleting one sky region at a time at HEALPix resolutions of 12, 48 and 192 pixels gives ratio standard errors of 0.032, 0.032, 0.030, respectively. The result persists across the sky and with much of the high-speed tail removed.

Across 20 combinations of eccentricity distribution and injected triple fraction, the minimum covariance-weighted distance for four quantiles and RMS is 52.66. The maximum Huber ratio is 1.115, compared with 1.142 observed. These two extrema can occur at different grid points. They test the specified companion populations and detection models.

Outer systems below 100 pc and above 150 pc in absolute Galactic height were contrasted directly. The extended sample accepts either two spectroscopic masses or extinction estimates below 0.10 mag for both stars. For the final three rows, systems at 150–550 pc were 1:1 caliper-matched without replacement within natural-log differences of 0.12 in distance, 0.15 in mass, and 0.25 in separation. Whole matches were resampled via cluster bootstrap. Except for the Huber location and the dimensional velocity control, differences refer to normalized RMS speed.

**Table 4.10b.** High minus low Galactic height. The dimensional control uses separation-scaled speed in km/s.

| Outer sample | Low / high | Difference ± SE | 95% interval |
| --- | --- | --- | --- |
| Spectroscopic, 180–450 pc | 74 / 83 | 0.119 ± 0.051 | [0.022, 0.223] |
| Spectroscopic, 200–450 pc | 65 / 80 | 0.122 ± 0.054 | [0.017, 0.227] |
| Extended, 200–450 pc | 69 / 90 | 0.078 ± 0.056 | [-0.032, 0.189] |
| Extended, dimensional, 200–450 pc | 69 / 90 | 0.038 ± 0.024 | [-0.009, 0.086] |
| Matched spectroscopic, Huber | 59 / 59 | 0.130 ± 0.071 | [-0.021, 0.263] |
| Matched spectroscopic, below 1.5 | 58 / 58 | 0.125 ± 0.068 | [-0.007, 0.258] |
| Matched extended, below 1.5 | 65 / 65 | 0.114 ± 0.060 | [-0.006, 0.227] |

The disjoint environmental sample gives contrasts of 0.071, 0.091, 0.092. Fitting a common shift with weights proportional to $C^{-1}\mathbf{1}$ gives 0.086 ± 0.037 (nominal two-sided normal $p=0.0192$). This exploratory summary uses the same three points as the environmental score. Neither the matched samples nor this projection supplies additional independent bins.

The quadrature model uses $u_{\rm eff}^2=0.16291^2+u_\rho^2\,\rho_b(Z)/\rho_b(0)$. Fitting the six-bin profile separately in the north and south gives 0.550 and 0.400. Applying each fit to the opposite hemisphere gives $\chi^2_6=6.73$ in the south and 10.11 in the north. The northern and southern endpoint ratios are 1.158 and 1.215, against opposite-fold predictions of 1.162 and 1.123. The southern residual is 2.18 estimated standard errors. The pooled score uses the mean fitted normalization, 0.475, and reuses the calibration stars.

Of 10,836 distinct systems, 6,228 supply the acceleration profile and 4,608 the environmental contrasts. The six acceleration points are replaced with twelve acceleration-by-height cells for the second comparison, retaining the three environmental points. The twelve cells cross four acceleration intervals with absolute heights below 80 pc, 80–160 pc, and at least 160 pc, with each height stratum normalized against its own high-acceleration reference.

**Table 4.10c.** Profile comparisons on disjoint channels. Columns 6, 12 and 3 give the component distances. The last two columns sum 6 + 3 and 12 + 3.

| Prescription | Ratio | 6 | 12 | 3 | Total 9 | Total 15 |
| --- | --- | --- | --- | --- | --- | --- |
| Newton, thermal | 1.000 | 70.49 | 50.11 | 5.98 | 76.47 | 56.09 |
| Newton + 20% triples | 1.109 | 16.52 | 16.88 | 3.25 | 19.76 | 20.12 |
| EFE, Standard | 1.035 | 51.22 | 34.70 | 6.12 | 57.33 | 40.82 |
| EFE, McGaugh RAR | 1.166 | 20.86 | 20.33 | 6.37 | 27.23 | 26.71 |
| EFE, Simple | 1.184 | 16.23 | 20.43 | 6.38 | 22.61 | 26.81 |
| TEP, constant 0.35 | 1.151 | 5.18 | 11.49 | 6.11 | 11.29 | 17.60 |
| TEP, density exponent 1/2 | 1.187 | 6.38 | 14.04 | 2.47 | 8.85 | 16.51 |
| TEP, density exponent 2/3 | 1.202 | 7.89 | 17.10 | 2.24 | 10.13 | 19.34 |
| TEP, quadrature | 1.140 | 5.52 | 9.87 | 2.90 | 8.41 | 12.77 |

Evaluating nominal goodness-of-fit probabilities and indicative $\Delta\mathrm{AIC}$ differences for Table 4.10c (Step 041) highlights a two-axis separation. On the six-bin internal-acceleration transition curve alone (Column 6, prior to adding Galactic height), calibrated quadrature TEP ($k=1$) yields $\chi^2_6 = 5.52$ ($p = 0.356$), compared with $70.49$ ($p = 3.24 \times 10^{-13}$) for thermal Newtonian orbits, $51.22$ ($p = 2.68 \times 10^{-9}$) for Standard MOND+EFE, $20.86$ ($p = 0.0019$) for McGaugh RAR MOND+EFE, and $16.23$ ($p = 0.013$) for Simple MOND+EFE (despite matching the aggregate endpoint ratio at 1.184). Across the full star-disjoint 9-bin ($N = 10{,}836$) and 15-bin profiles, quadrature TEP ($p_9 = 0.394$, $p_{15} = 0.545$) yields nominal $\Delta\mathrm{AIC}_9 = +66.1$ ($\Delta\mathrm{AIC}_{15} = +41.3$) over thermal Newton, $+46.9$ ($+26.0$) over Standard MOND+EFE, $+16.8$ ($+11.9$) over McGaugh RAR MOND+EFE, and $+12.2$ ($+12.0$) over Simple MOND+EFE. Because the covariance matrices and quadrature normalization are estimated on the DR4 sample and the preferred prescription emerged across an exploratory comparison grid, these $p$-values and $\Delta\mathrm{AIC}$ entries serve as nominal comparative goodness-of-fit indicators rather than formal posterior model probabilities.

![Uniform magnitude sample](results/figures/step_038_decisive_degrouping_2d_and_forensics.png)

**Figure 3.** Uniform magnitude sample. Companion vetoes, robust estimators, model comparisons and outer height contrasts. Control samples overlap. In panel (d), $\Delta\chi^2$ is referenced to the full 43-model grid minima (6.44 for 9-bin and 12.72 for 15-bin, including the companion-injection mixtures of Table 4.12) rather than the top baseline row of Table 4.10c.

### 4.9 What the velocity profile constrains

We repeated the comparison at the Solar boundary value 0.16291 and at a density-law normalization of 0.20 at 47 pc with exponent 1/2. For each field we evaluated the crossover radius using either the total mass or the two individual masses, combining the individual force enhancements with mass weights. Both conventions favour the calibrated field on the profile. Its effective value at 47 pc is 0.454, substantially above either reference. Changing the mass convention alone does not reconcile them.

The distribution test compares outer-to-inner ratios at the median, 80th, 90th and 95th percentiles and the corrected RMS. Observed values are 1.145, 1.141, 1.148, 1.263 and 1.187. Quadrature without added companions gives 1.136, 1.143, 1.145, 1.146 and 1.140. Its agreement through the 90th percentile does not extend to the full distribution. Absolute inner and outer RMS predictions are 0.638 and 0.727 against 0.583 and 0.692 observed. Only 0.17% of simulated outer speeds reach 1.5, compared with 11 of 583 observed (1.89%). The ratios cancel part of the discrepancy in absolute speed.

**Table 4.11.** Sensitivity to the boundary field and mass convention.

| Field | Mass | Ratio | Profile (15) | Distribution (5) |
| --- | --- | --- | --- | --- |
| Solar | Total | 1.299 | 62.84 | 24.38 |
| Solar | Components | 1.289 | 61.00 | 21.65 |
| Density 0.20 | Total | 1.302 | 56.09 | 24.35 |
| Density 0.20 | Components | 1.295 | 51.36 | 22.18 |
| Quadrature | Total | 1.140 | 12.77 | 13.35 |
| Quadrature | Components | 1.127 | 14.09 | 14.99 |

**Table 4.12.** Squared distances by injected companion fraction. TEP uses quadrature.

| Law | Test | 0% | 5% | 10% | 20% | 30% | 35% | 40% |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Newton | Profile | 56.09 | 44.20 | 35.06 | 20.12 | 15.20 | 14.11 | 18.37 |
| Newton | Speed | 52.58 | 41.53 | 38.45 | 62.98 | 125.51 | 179.46 | 255.65 |
| TEP | Profile | 12.77 | 12.72 | 13.79 | 21.03 | 34.56 | 43.41 | 55.49 |
| TEP | Speed | 13.35 | 9.69 | 10.90 | 35.41 | 84.76 | 125.98 | 181.09 |
| RAR | Profile | 26.71 | 27.43 | 28.84 | 39.42 | 54.53 | 65.71 | 79.79 |
| RAR | Speed | 11.42 | 8.94 | 11.57 | 39.41 | 91.85 | 134.84 | 192.18 |
| Simple | Profile | 26.81 | 28.68 | 30.99 | 43.76 | 60.88 | 72.73 | 87.52 |
| Simple | Speed | 10.70 | 8.97 | 11.94 | 39.60 | 90.77 | 131.45 | 186.87 |
| Standard | Profile | 40.82 | 32.07 | 25.58 | 16.73 | 16.73 | 18.58 | 25.29 |
| Standard | Speed | 38.71 | 29.63 | 27.89 | 53.15 | 113.41 | 164.10 | 233.93 |

The same injection grid is applied to each law before acceptance. These fractions describe the input population. The separate 20-cell experiment in §4.8 uses a long-period population and its own detection model. At 35% the Newtonian profile approaches the quadrature fit, yet the five-statistic distance grows to 179.46. At 5% quadrature gives 12.72 and 9.69 for the two tests. The RAR and Simple prescriptions give slightly smaller distribution distances there. These diagnostics reuse binaries and cannot be added. Grid minima are exploratory and their small differences carry no model-selection significance.

### 4.10 Sensitivity of the height dependence

Fitting one four-point acceleration profile shared across the three height bands gives a squared distance of 9.79 for eight residual degrees of freedom (nominal p = 0.280). A common amplitude of 1.165 also fits the three withheld ratios in Table 4.9 (0.70 for two residual degrees of freedom). The data resolve a separation trend more clearly than a change with height.

**Table 4.13.** Common environmental contrast after applying the same speed cap to all bins.

| Cap | Contrast | SE | 95% interval |
| --- | --- | --- | --- |
| 5.0 | 0.085 | 0.037 | [0.012, 0.158] |
| 2.0 | 0.049 | 0.034 | [-0.016, 0.118] |
| 1.75 | 0.022 | 0.032 | [-0.039, 0.084] |
| 1.5 | 0.008 | 0.031 | [-0.051, 0.069] |
| 1.25 | 0.019 | 0.027 | [-0.034, 0.074] |

For each cap we resampled the reference and comparison groups and re-estimated the covariance and weights. Independent bootstrap draws account for the rounding difference at 5.0. A cap of 1.5 removes six low-height and zero high-height reference systems. The contrast then falls below one standard error. The full-sample quadrature prediction projected with the original weights is +0.024, compared with +0.086 observed. We apply the same caps to simulated speeds in §4.11. As a separate geometry check, projecting velocities onto a common tangent plane with missing radial velocities assigned −50, 0 or +50 km/s (99 cases) gives 0.086 to three decimals throughout. These substitutions test sensitivity to projection only.

### 4.11 Transferring the Paper 0 normalization

We solved the Solar-circle equation $u[2+ku/\sqrt{2}+u^2]=v_c^2/(R_\odot g_t)$ using $k=16.03$, $v_c=233$ km/s and $R_\odot=8.2$ kpc. This gives $u=0.16291037$ and a baryonic fraction of 0.484 in squared circular speed. For the planar prescription, Paper 0 (Step 67) fixes $u=0.18$ at the mean density between 0 and 45 pc. Applying the square-root density law at the five original mean densities recovers 0.180, 0.161, 0.141, 0.117 and 0.074. At 47 pc the prediction is 0.1694. The 0.20 row in Table 4.11 is therefore a separate sensitivity test.

The first three TEP tests below use the mass-weighted component responses of Paper 13. The Solar and planar fields are separate prescriptions. Adding their squares is exploratory because both may describe part of the same Galactic field. The fitted quadrature rows retain the total-mass calculation of Table 4.10c. All tests use DR4 selection and orbital projection. The projected DR3 plateau amplitude cannot be substituted directly for an RMS ratio.

**Table 4.14.** Fixed and fitted fields on the same binaries. The last two columns give the disjoint environmental prediction at each cap.

| Model | RMS | Below 1.5 | Profile (15) | Height (8) | Cap 5 | Cap 1.5 |
| --- | --- | --- | --- | --- | --- | --- |
| Newton | 1.000 | 1.000 | 56.09 | 9.68 | -0.001 | -0.001 |
| Solar | 1.289 | 1.252 | 61.00 | 10.44 | -0.003 | -0.003 |
| Planar | 1.338 | 1.278 | 76.81 | 9.97 | +0.038 | +0.025 |
| Solar + planar | 1.225 | 1.207 | 26.30 | 8.99 | +0.015 | +0.011 |
| Fitted quadrature | 1.140 | 1.136 | 12.77 | 9.22 | +0.023 | +0.022 |
| Newton + 35% | 1.199 | 1.002 | 14.11 | 10.48 | +0.039 | -0.003 |
| Quadrature + 5% | 1.160 | 1.136 | 12.72 | 9.15 | +0.028 | +0.021 |

The observed RMS ratios are 1.187 and 1.131 before and after the 1.5 cap. The fixed Solar and planar fields overpredict both. Their combination moves toward the observed amplitude, although the combined field still predicts too large a central shift. In the height column we subtract one free common four-bin profile from each model’s residuals using the full covariance. Eight independent linear contrasts remain. The scores span 8.99–10.48 in this table. Most of the improvement over thermal Newtonian orbits comes from the shared acceleration profile. The height score is part of the surface comparison and cannot be counted again.

To compare cuts on the same stars we resampled within each environmental bin 4,000 times, sharing each resample across caps. The fitted contrast decreases from +0.085 to +0.008, a paired change of $0.077\pm0.022$ (95% interval 0.035–0.123). Of this change, $0.042\pm0.017$ comes from the shared 0.5–1 kAU reference, where the cut removes six low-height systems. The remaining $0.035\pm0.013$ comes from the comparison bins and the change in covariance weights. For each simulated binary we divided both the retained sum of corrected squared speeds and the retained count by the number passing the original selection. This preserves the probability of surviving a tighter cut. We then used the corresponding observed covariance weights. The predicted change is about 0.002 for fitted quadrature and 0.041 for Newton with 35% injections. Neither calculation reproduces the full observed decrease. The change is exploratory because the caps were examined on these data.

### 4.12 Which companions survive selection?

We repeated the two illustrative mixtures with a companion assigned to the first component, the second, or either with equal probability, using common orbital and noise draws. In each case the nominated host sets the inner period, reflex velocity and blended light. The outer force enhancement uses the catalogued masses. The period response of the proper-motion fit is a circular-orbit approximation applied to instantaneous velocities. The thresholds approximate detection and do not measure catalogue completeness.

**Table 4.15.** Companion host sensitivity. The surviving fraction refers to accepted outer systems.

| Injection | Host | Surviving | Below 1.5 | Profile (15) | Speed (5) |
| --- | --- | --- | --- | --- | --- |
| Newton + 35% | First | 4.25% | 1.002 | 14.11 | 179.46 |
| Newton + 35% | Random | 4.48% | 1.002 | 15.27 | 194.02 |
| Newton + 35% | Second | 4.69% | 1.003 | 15.85 | 204.56 |
| Quadrature + 5% | First | 0.44% | 1.136 | 12.72 | 9.69 |
| Quadrature + 5% | Random | 0.47% | 1.136 | 12.70 | 9.61 |
| Quadrature + 5% | Second | 0.49% | 1.136 | 12.84 | 9.59 |

In the 35% Newtonian experiment, roughly 4–5% of accepted outer systems retain an injected companion. The full RMS ratio reaches 1.199–1.215, but the ratio below 1.5 is at most 1.003. The fitted TEP mixture predicts 1.136 below the cut for all three host assignments. Its predicted outer tail fraction of 0.40–0.43% remains below the observed 1.89%. The two injection fractions were selected from the exploratory grid. Table 4.12 compares the laws at equal fractions.

As a check on chance alignments we applied the Paper 13 continuous weight $\max(0,1-R_{\rm chance})$ on top of the existing weights. The RMS ratios become 1.182 and 1.130 with caps of 5 and 1.5, and the full environmental contrast becomes +0.086. The 9,216 distinct DR4 identifiers in the environmental sample share no stars with the uniform sample after neighbourhood matching. This test cannot recover candidates missing from the parent catalogue.

### 4.13 Theoretical consistency and nonlinear environmental response

To test whether the gap between the fixed Solar-circle benchmark ($u_{\rm Gal} = 0.16291$, predicting RMS ratio 1.288–1.298) and the calibrated midplane field ($u_{\rm eff}(47\,\mathrm{pc}) = 0.454$, predicting 1.140) arises from an implementation mismatch or genuine local screening physics, Step 041 runs five diagnostic audits on the exact $N = 6{,}228$ uniform degrouped sample and the star-disjoint $N = 4{,}608$ environmental channel.

First, a cross-version PDE regression reconciles Table 4.4 (Step 033) with Table 4.11 (Step 040) completely: both pipelines share the exact $a_{\rm eff}/a_N = 1 + 2\beta_A^2 y = 1 + 2y$ law of Paper 13 (which predicts $1.336$ on DR3 at $u_0 = 0.1629$). On the $N = 6{,}228$ DR4 sample, the shift from $1.197$ (Step 033, $u_0 = 0.20$) to $1.294$ (Step 040, Density 0.20) decomposes into three exact terms: removing Step 031's legacy constant left-clamp on the parallel pair table ($1.214 \to 1.240$, $+0.026$, since clamping inflated the inner $< 1$ kAU bin from $0.648$ to $0.662$), replacing constant $u_0 = 0.20$ with height-decaying $u(Z) = 0.20\sqrt{\rho_b(Z)/\rho_b(47\,\mathrm{pc})}$ whose outer-bin median falls to $u = 0.171$ ($1.240 \to 1.294$, $+0.054$), and pre-RV versus post-RV selection conditioning ($+0.017$). No factor-of-two or table-normalization error is present.

Second, exact integration of 2,000 thermal bound orbits in the adopted spherically averaged central potential $\Phi_{\rm TEP}(r)$—enforcing energy and angular-momentum conservation with exact radial residence-time weighting ($dt \propto dr/|v_r|$), while still idealizing away the full anisotropic externally embedded two-body force—shows that eccentric orbits plunging from the unscreened outer zone into the screened inner core arrive at pericenter with slightly elevated speed (Exact/Rescaled $= 1.007$–$1.016$ at $r/r_* \in [0.05, 0.80]$) and slower apocenter speed ($0.988$–$0.989$ at $r/r_* \ge 1.5$). The net shift in outer-to-inner RMS ratio is $-0.020$ ($-1.7\%$) at $u_0 = 0.1629$ and $-0.007$ ($-0.7\%$) at $u_0 = 0.45$, validating the Keplerian-rescaling approximation to better than 1% in the calibrated central-force regime while showing that non-Keplerian radial dynamics only slightly narrows the fixed Solar-circle overprediction.

Third, direct numerical evaluation on the tabulated $u$-knots verifies that the local velocity factor $F(x; u) = \sqrt{1 + 2y(x; u)}$ is strictly monotonically decreasing in $u$ ($\partial F/\partial u < 0$) across all $x \ge 0.5$ and $u \in [0.02, 1.0]$, and strictly convex ($\partial^2 F/\partial u^2 > 0$) across the outer screening regime ($x \ge 1.5$, $u \ge 0.15$, and across all $u$ on the plateau $x \ge 5$). Combining Jensen's inequality ($\langle F(u)\rangle \ge F(\langle u\rangle)$) with decreasing monotonicity and the Cauchy–Schwarz inequality ($\langle u\rangle \le \sqrt{\langle u^2\rangle} \implies F(\langle u\rangle) \ge F(\sqrt{\langle u^2\rangle})$) yields $\langle F(u)\rangle \ge F(\langle u\rangle) \ge F(\sqrt{\langle u^2\rangle})$ pointwise before population averaging and observational selection. Replacing scalar quadrature at $u_\rho = 0.475$ ($1.139$, median $1.134$, $\chi^2_6 = 5.45$, $\chi^2_5 = 13.10$) with exact 3D isotropic vector superposition $\langle F(|\mathbf{u}_{\rm Gal} + \mathbf{u}_{\rm loc}|)\rangle$ improves every metric simultaneously with zero extra parameters: RMS ratio $1.152$, median $1.147$ (matching observed $1.145$), $\chi^2_6 = 4.51$, and $\chi^2_5 = 11.46$. Adding log-normal local density fluctuations at fixed $\langle u_{\rm loc}^2\rangle$ yields $\chi^2_6 = 4.46$ and $\chi^2_5 = 10.66$ at $\sigma_{\ln u} = 0.5$ (RMS $1.166$, core $1.160$), whereas pushing to $\sigma_{\ln u} = 0.8$ brackets the full RMS ($1.200$) and lifts the outer $\tilde{v} \ge 1.5$ fraction to $0.57\%$ at the cost of overshooting the core ($1.189$) and raising $\chi^2_6$ to $7.02$. Conversely, adding log-normal scatter around the fixed Solar value ($\langle u \rangle = 0.163$) increases the prediction to $1.332$–$1.399$ ($\chi^2_6 = 49.39$–$85.94$, $\chi^2_5 = 33.34$–$61.37$), indicating that within the tested screening operator and orbital assumptions an additional local thin-disk screening contribution is required.

Fourth, evaluating all three MOND+EFE prescriptions under the identical $\tilde{v} < 1.5$ low-velocity core cut yields $1.034$ (Standard), $1.161$ (McGaugh RAR), and $1.177$ (Simple), compared with $1.131$ observed, $1.136$ for quadrature TEP, and $1.002$ for Newton + 35% companions. Thus the low-velocity core and five-statistic speed distribution cleanly separate modified-gravity laws from Newtonian hierarchical-triple inflation, while the six-bin $g_N$ transition curve ($5.52$ for scalar quadrature TEP and $4.51$ for 3D vector-superposition TEP, versus $20.86$ for RAR, $16.23$ for Simple, and $51.22$ for Standard) separates TEP from MOND+EFE.

Fifth, reference-independent environmental controls clarify the speed-cap behavior of Section 4.10. In Channel 2 (`strat50k`), removing the height-specific $0.5$–$1$ kAU denominator confirms that the raw wide-separation high-minus-low $|Z|$ RMS excess remains positive in both $4$–$8$ kAU and $8$–$16$ kAU at every velocity cap (4,000 bootstrap draws; quadrature TEP forward predictions in parentheses): $+0.062 \pm 0.026$ ($+0.029$) and $+0.063 \pm 0.032$ ($+0.032$) at $\tilde{v} < 5.0$; $+0.057 \pm 0.021$ ($+0.029$) and $+0.040 \pm 0.026$ ($+0.032$) at $< 2.0$; $+0.033 \pm 0.018$ ($+0.027$) and $+0.039 \pm 0.020$ ($+0.029$) at $< 1.5$; and $+0.024 \pm 0.016$ ($+0.017$) and $+0.027 \pm 0.019$ ($+0.017$) at $< 1.25$. The pooled DiD collapse at $\tilde{v} < 1.5$ is driven by the six unvetoed low-$|Z|$ reference stars ($\tilde{v} = 1.50$–$2.35$) swinging the $0.5$–$1$ kAU reference bin by $+0.042$ together with a dip in $2$–$4$ kAU. Meanwhile, the 6-channel-degrouped outer RVS sample ($180$–$450$ pc, $n = 74/83$) contains zero $\tilde{v} \ge 1.5$ binaries in either height group, leaving its $+0.119 \pm 0.051$ contrast strictly invariant under the $\tilde{v} < 1.5$ cap; full-sample covariate-adjusted OLS controlling for $(\ln d, \ln M, \ln s)$ without the 26% sample loss of 1:1 matching yields $+0.104 \pm 0.058$ ($t = 1.81$, $p = 0.073$; all-FLAME $180$–$450$ pc $N = 267$: $+0.081 \pm 0.044$, $t = 1.84$, $p = 0.067$).

**Table 4.16.** Step 041 theoretical consistency, MOND core comparison, nonlinear environmental averaging, and reference-independent height controls on the $N = 6{,}228$ uniform sample and $N = 4{,}608$ disjoint channel ($\chi^2_6$ and $\chi^2_5$ evaluated with the frozen Step 038 covariance matrices).

| Audit / Prescription | RMS Ratio | Core ($< 1.5$) | Median Ratio | Outer $\ge 1.5$ | $\chi^2_6$ / $\chi^2_5$ or Diagnostic |
| --- | --- | --- | --- | --- | --- |
| Observed Gaia DR4 ($N = 6{,}228$) | 1.187 | 1.131 | 1.145 | 1.89% | Welch $t = 5.81$ ($4.89$ core) |
| Solar $0.1629$, legacy clamp (comp.) | 1.260 | 1.224 | 1.255 | 2.12% | Inner clamp bias $-0.028$ |
| Solar $0.1629$, screened $x^{4/3}$ (comp.) | 1.288 | 1.251 | 1.280 | 2.12% | Non-Keplerian shift $-0.020$ |
| Const $u_0 = 0.20$, screened (comp.) | 1.240 | 1.218 | 1.233 | 1.25% | vs. $1.214$ legacy clamped |
| Density $0.20(Z)$, screened (comp.) | 1.294 | 1.251 | 1.283 | 2.36% | Outer med. $u(Z) = 0.171$ |
| MOND+EFE Standard | 1.034 | 1.034 | 1.034 | 0.00% | $\chi^2_6 = 51.22$ / $\chi^2_5 = 38.71$ |
| MOND+EFE McGaugh RAR | 1.165 | 1.161 | 1.164 | 0.18% | $\chi^2_6 = 20.86$ / $\chi^2_5 = 11.42$ |
| MOND+EFE Simple | 1.183 | 1.177 | 1.181 | 0.28% | $\chi^2_6 = 16.23$ / $\chi^2_5 = 10.70$ |
| TEP scalar quadrature ($u_\rho = 0.475$) | 1.139 | 1.136 | 1.134 | 0.16% | $\chi^2_6 = 5.45$ / $\chi^2_5 = 13.10$ |
| TEP 3D vector superposition | 1.152 | 1.147 | 1.147 | 0.25% | $\chi^2_6 = 4.51$ / $\chi^2_5 = 11.46$ |
| TEP ensemble log-normal ($\sigma_{\ln u} = 0.5$) | 1.166 | 1.160 | 1.161 | 0.30% | $\chi^2_6 = 4.46$ / $\chi^2_5 = 10.66$ |
| TEP ensemble log-normal ($\sigma_{\ln u} = 0.8$) | 1.200 | 1.189 | 1.195 | 0.57% | $\chi^2_6 = 7.02$ / $\chi^2_5 = 10.11$ |

## 5. Epoch astrometry and quasar proper motions

### 5.1 Transit pipeline validation

Step 011 fits the standard 5-parameter astrometric model ($\Delta\alpha^*, \Delta\delta, \varpi, \mu_{\alpha^*}, \mu_\delta$) using the exact Gaia scan-angle geometry and evaluates AL residuals, excess-noise ratios, lag-1 temporal autocorrelation, and Durbin–Watson statistics. Across all 12 prerelease benchmark sources, fitted parallaxes match ESA catalog values to within $6\%$, validating the scan-geometry design matrix. Single-star benchmarks exhibit near-ideal white-noise residuals: the magnitude group yields median excess-noise ratio $1.22$, reduced $\chi^2 = 1.37$, lag-1 autocorrelation $-0.021$, and Durbin–Watson $1.98$; the parallax group yields excess-noise ratio $1.09$, reduced $\chi^2 = 1.09$, lag-1 autocorrelation $-0.054$, and Durbin–Watson $2.10$. The three prerelease QSOs remain consistent with quoted transit uncertainties (median excess-noise ratio $1.47$, reduced $\chi^2 = 1.83$, lag-1 autocorrelation $+0.005$, Durbin–Watson $1.76$). By contrast, the three unmodeled orbital systems (Gaia-4, HD 114762, and Gaia BH3) stand out clearly with median excess-noise ratio $22.87$, reduced $\chi^2 = 453.9$, lag-1 autocorrelation $+0.486$, and Durbin–Watson $1.01$.

Step 014 evaluates Lomb–Scargle periodograms on 1D AL residuals for the three prerelease orbital systems (Gaia-4, HD 114762, and Gaia BH3) and identifies an important methodological requirement for full-archive Gaia DR4 epoch astrometry. In all three systems, the 1D AL periodogram peaks at Gaia scan-law window aliases rather than the true orbital period: Gaia-4 (known $P = 860.0$ d, 109 transits) peaks at $62.3$ d; HD 114762 (known $P = 89.3$ d, 89 transits) peaks at $243.2$ d; and Gaia BH3 (known $P = 1{,}858.0$ d, 64 transits) peaks at $479.9$ d. Injection tests confirm that scan-angle precession rotates the 1D projection axis from transit to transit, scrambling sinusoidal orbital phases in scalar AL time series. Full-archive per-transit searches for orbital-phase anomalies therefore require joint 2D Keplerian fits in $(\alpha^*, \delta)$ rather than 1D AL periodograms.

### 5.2 Selection and angular structure

None of the 1,966,371 variability-selected AGN has an acceleration solution in the catalogue cross-match. The wider list of 5,370,820 quasar candidates has 1,567 matches. Selection into acceleration processing differs between samples, so these counts do not constrain the physical acceleration of quasars.

All twelve HEALPix base regions were queried without a per-region count limit. Of 147,109 variability-selected sources with $G<19$, RUWE below 1.2, and $|b|>15^\circ$, 147,075 pass a cut of 25 on the sum of squared component proper motions in units of their errors. The vector spherical harmonic fit propagates the full two-component covariance of each source, fitting glide and rotation followed by ten quadrupole modes.

The glide amplitude is $5.99\pm0.15$ µas/yr toward Galactic $(357.8^\circ,+0.3^\circ)$. A twelve-region jackknife gives an uncertainty of 0.45 µas/yr. Changing the clipping threshold to 16 or 36 gives amplitudes of 5.94 and 6.00 µas/yr. Relative to a fixed Galactic-centre glide of 5.05 µas/yr the residual vector has magnitude 0.96 µas/yr. Its nominal three-component probability changes from $1.41\times10^{-9}$ to 0.023 with regional errors. Uncertainty in the reference vector is additional.

The fitted quadrupole has sky RMS 0.865 µas/yr. The formal joint test gives $\chi^2_{10}=39.49$ ($p=2.08\times10^{-5}$). Replacing the coefficient covariance with a delete-region jackknife gives 11.90 across 48 regions and 17.24 across 172 populated regions (nominal $p=0.292$ and 0.069). The sky mask and covariance estimation limit the calibration of these probabilities. Spatially correlated errors materially affect the inference. A physical origin for the angular structure remains unresolved.

## 6. Solar System and exoplanet channels

### 6.1 Residuals after orbit fitting

From 276,921 fitted minor planets, 752 objects (102 outer objects and 650 controls) were selected. Of 194,141 CCD records, 192,592 accepted measurements form 25,135 visit groups when gaps over 60 seconds start a new group for each object. Uncertainties of the quadratic along-scan drift are clustered by visit. Twice the fitted quadratic coefficient is converted to a transverse acceleration scale using the heliocentric distance.

**Table 6.1.** Residuals by orbital population. The last column gives the median absolute equivalent scale. Bins use semimajor axis, while $r$ is instantaneous heliocentric distance.

| Dynamical Bin | $N$ | Median $r$ (AU) | $g_\odot(r)$ ($\mathrm{m\,s^{-2}}$) | Median AL RMS (mas) | $G$-Detrended Ratio | Equivalent scale ($\mathrm{m\,s^{-2}}$) |
| --- | --- | --- | --- | --- | --- | --- |
| Main Belt ($2.0$–$3.5$ AU) | 400 | 2.7 | $8.4\times 10^{-4}$ | 5.44 | 1.00 | $6.19\times 10^{-13}$ |
| Jupiter Trojans ($4.9$–$5.5$ AU) | 250 | 5.4 | $2.1\times 10^{-4}$ | 6.18 | 0.97 | $9.12\times 10^{-13}$ |
| Centaurs ($10$–$30$ AU) | 31 | 11.1 | $4.8\times 10^{-5}$ | 6.20 | 0.96 | $5.49\times 10^{-12}$ |
| TNOs ($30$–$50$ AU) | 54 | 39.2 | $3.9\times 10^{-6}$ | 6.59 | 1.03 | $8.24\times 10^{-12}$ |
| Outer / Detached TNOs ($a \ge 50$ AU) | 17 | 36.6 | $4.4\times 10^{-6}$ | 6.31 | 0.97 | $8.43\times 10^{-12}$ |

Inside the 60-degree TEP-9 sky cap, the median magnitude-corrected scatter is 0.93 for 38 of 40 objects with usable magnitudes versus 1.04 for 55 of 62 outside the cap (nominal Mann–Whitney $p=0.011$). The difference is toward lower scatter. Among 71 objects with semimajor axis at least 30 AU, 25 inside and 39 outside have usable magnitudes. The corresponding probability is 0.085. These overlapping comparisons show no consistent excess toward the cap.

The Solar benchmark has $r_*=4,176$ AU, with the response table extending inward to 835 AU. A constant radial acceleration of $4.34\times10^{-10}\,\mathrm{m\,s^{-2}}$ was injected into simulated trajectories and six orbital parameters refitted. For each benchmark, the post-fit RMS response was divided by its observed scatter and the injected amplitude. Summing the squares of these sensitivities weighted by visit counts gives Fisher information $I$, yielding $1.96/\sqrt I = 6.09\times10^{-12}\,\mathrm{m\,s^{-2}}$ across benchmarks and $5.87\times10^{-10}\,\mathrm{m\,s^{-2}}$ for trans-Neptunian objects alone. These are synthetic sensitivity forecasts. The inward continuation below 835 AU is an extrapolation. An observational limit requires a signed acceleration fit to the measured orbits with the nuisance parameters refitted.

![Minor-planet residuals, directional controls and model response](results/figures/step_016_solar_system_screening.png)

**Figure 4.** Minor-planet residuals, directional controls and model response. The projected drift scale summarizes post-fit scatter.

### 6.2 Candidate planet hosts

Among 9,581 candidates, 4,177 solutions pass the preliminary cuts. Restricting the comparison to the 4,060 classified as `Orbital` removes spectroscopic, combined and poorly constrained solutions. For periods above 500 days, distances of 200–350 pc and $11\le G<13$, median goodness of fit is 1.828 below 100 pc in absolute height and 1.832 above 150 pc (317 and 213 systems). The two-sided Mann–Whitney probability is 0.297 and the bootstrap 95% interval for the high-minus-low median difference is [−0.522, 0.490].

Restricting good along-scan observation counts to the orbital sample’s interquartile range of 537–801 leaves 153 and 100 systems ($p=0.982$, interval [−0.412, 0.959]). This tests catalogue fit quality. The intervals allow appreciable differences and do not establish equivalence or directly measure orbital timing.

![Candidate-host orbital solutions](results/figures/step_018_exoplanet_environment.png)

**Figure 5.** Candidate-host orbital solutions. The distribution of goodness of fit depends on the available observations and sample cuts.

## 7. Discussion

The wide-binary debate has largely polarized between two interpretations: either gravity departs universally from Newton's law below $a_0 \sim 1.2 \times 10^{-10}\,\mathrm{m\,s^{-2}}$ (Chae 2023, 2024a, 2024b; Hernandez 2023; Hernandez et al. 2024), or the apparent DR3 excess is an artifact of unresolved hierarchical triples, eccentricity-triple estimator coupling, chance alignments, and photometric mass calibration (Banik et al. 2024; Pittordis et al. 2025; Boufourou 2026). The four-channel Gaia DR4 dataset analyzed in Sections 4–6 narrows both positions substantially and provides a quantitative test of screened conformal gravity under TEP.

**Screening projection notice.** Screening in TEP is represented at theory level by the environmental operator $\mathcal{S}_\Sigma(\mathcal{E})$. Quantities such as $\rho_T$, $R_s(M)$, local baryonic density $\rho_b(|Z|)$, compactness $\Phi/c^2$, and boundary geometry are domain-specific projections of $\mathcal{E}$, not independent screening mechanisms.

### 7.1 What the separation trend establishes

The ratio changes from 1.175 before companion vetoes to 1.187 after the 100 kAU search. The Huber location and interquartile mean give ratios of 1.142 and 1.150. The central part of the distribution therefore shifts as well. The reduction to 1.085 below 1.25 shows that the tail contributes to the full RMS amplitude. Truncating on the outcome also modifies the orbital population, so each comparison requires its own simulated selection.

In the held-out stratified transfer, the prediction of 1.141 falls below the observed 1.212. With only 35 inner systems the reference is noisy. The original stratified ratio of 1.255 includes stars removed from the transfer sample. The smaller amplitude than the historical DR3 result is consistent with changes in the normalization interval, mass distribution and selection. Establishing each contribution requires reprocessing the same stars under both selections.

### 7.2 Which part of the fit distinguishes the models?

The uniform Gaia DR4 dataset enforces a clean two-axis discrimination that no tested non-TEP prescription passes simultaneously. On the velocity-distribution axis, the low-velocity core ($\tilde{v} < 1.5$, ratio $1.131$ vs. $1.002$ for Newton + 35% companions) and five-statistic distribution ($\chi^2_5 = 179.46$–$204.56$ for Newton + 35% companions; $\ge 52.66$ across the 20-cell long-period triple grid) separate modified-gravity laws from Newtonian hierarchical-triple inflation. On the acceleration-profile axis, the six-bin $g_N$ transition curve alone separates calibrated TEP ($\chi^2_6 = 5.52$, $p = 0.356$) from Standard ($\chi^2_6 = 51.22$, $p = 2.68 \times 10^{-9}$), McGaugh RAR ($\chi^2_6 = 20.86$, $p = 0.0019$), and Simple ($\chi^2_6 = 16.23$, $p = 0.013$) MOND+EFE, yielding $\Delta\mathrm{AIC}_9 = +12.2$ to $+46.9$ ($\Delta\mathrm{AIC}_{15} = +11.9$ to $+26.0$) across the 10,836 star-disjoint systems. The quadrature prescription gives a total 15-bin distance of 12.77 against 16.51 for density exponent 1/2 (40.23 surface and 3.09 environmental improvement over thermal Newton).

Step 041 demonstrates that the separation between the fixed Paper 0 Solar-circle shear ($u_{\rm Gal} = 0.16291$, predicting $1.288$) and the calibrated midplane value ($u_{\rm eff}(47\,\mathrm{pc}) = 0.454$) is neither a PDE transfer bug nor an artifact of Keplerian rescaling (exact non-Keplerian orbits shift the ratio by $-0.020$ at $u_0 = 0.1629$ and $-0.007$ at $u_0 = 0.45$). Rather, it provides a direct empirical constraint on local thin-disk scalar screening, with 3D vector superposition ($\langle F(|\mathbf{u}_{\rm Gal} + \mathbf{u}_{\rm loc}|)\rangle$) reproducing the observed median ($1.147$ vs. $1.145$) and local density fluctuations ($\sigma_{\ln u} = 0.5$–$0.8$) bracketing the full RMS ratio ($1.166$–$1.200$ vs. $1.187$). On the environmental axis, the separation trend is resolved at much higher precision than the height gradient, yet reference-independent wide-separation contrasts ($4$–$16$ kAU in `strat50k`) remain positive at every speed cap, the zero-outlier 6-channel RVS outer step ($+0.119 \pm 0.051$) is invariant under $\tilde{v} < 1.5$ and yields $+0.104 \pm 0.058$ ($p = 0.073$) under full-sample covariate adjustment, and the common-support $180$–$450$ pc continuous $\ln\rho_b$ slope remains negative after dust control ($-0.066 \pm 0.059$).

### 7.3 Limits of the comparison

The companion search addresses resolved neighbours with suitable astrometry. Unresolved companions, co-moving interlopers and the parent proper-motion selection remain relevant. The triple grids specify orbital populations and detection efficiencies. A population fitted jointly to the RV, photocentre and non-detection data could perform differently. The external-field prescriptions likewise represent specific scalar approximations.

The profile covariance includes the shared normalization. Uncertainty in the Galactic model, mass calibration, simulation and selection function is additional. A prospective test should freeze the normalization, masks and velocity estimators before measuring a new sample. The quasar and orbit diagnostics have separate selection functions and supply no independent likelihood term in Table 4.10c.

## 8. Conclusion

Across 6,228 uniform Gaia DR4 wide binaries surviving scale-free radial-velocity confirmation, FLAME masses, exact 3D perspective subtraction, five 66-month internal multiplicity vetoes, and live 100 kAU wide-field degrouping across 1,458,659 field stars, the outer-to-inner noise-corrected RMS speed ratio is $1.187$ ($95\%$ bootstrap interval $[1.127, 1.250]$, Welch $t = 5.81$, $p = 9.12 \times 10^{-9}$). The shift persists across tail-insensitive estimators (median $1.145$; Huber $1.142$; interquartile mean $1.150$), remains $1.131$ inside the $\tilde{v} < 1.5$ low-velocity core ($t=4.89$, $p=1.24 \times 10^{-6}$), and holds at $1.174$ ($[1.110, 1.244]$) after 250 kAU Jacobi-radius degrouping.

The data enforce a decisive two-axis model separation across 10,836 star-disjoint systems. First, Newtonian hierarchical-triple inflation fails across both the 0%–40% companion grid and the 20-cell long-period grid ($\chi^2_5 \ge 52.66$): tuning companions to 35% mimics the 15-bin RMS profile ($14.11$) only by blowing up the five-statistic velocity distribution ($179.46$–$204.56$) while leaving the $\tilde{v} < 1.5$ core flat ($1.002$–$1.003$ vs. $1.131$ observed). Second, on the six-bin $g_N$ transition curve alone, calibrated quadrature TEP ($\chi^2_6=5.52$, $p=0.356$) separates cleanly from Standard ($51.22$, $p=2.68 \times 10^{-9}$), McGaugh RAR ($20.86$, $p=0.0019$), and Simple ($16.23$, $p=0.013$) MOND+EFE, yielding a 15-bin total of $12.77$ ($p=0.545$; $\Delta\mathrm{AIC}_9=+66.1$ vs. thermal Newton, $+46.9$ vs. Standard, $+16.8$ vs. RAR, and $+12.2$ vs. Simple MOND+EFE). With frozen calibration, three withheld height strata are predicted at $\chi^2_3=0.069$ versus $17.48$ for thermal Newton, while reference-independent wide-separation ($4$–$16$ kAU) and zero-outlier spectroscopic ($+0.119 \pm 0.051$) height contrasts remain positive across all speed caps.

Step 041 confirms that the difference between the fixed Solar-circle benchmark ($u_{\rm Gal} = 0.16291$) and the calibrated thin-disk field ($u_{\rm eff}(47\,\mathrm{pc}) = 0.454$) is not an implementation or Keplerian-rescaling artifact (non-Keplerian orbits shift the ratio by $< 2\%$), and shows that 3D vector superposition matches the observed median ($1.147$ vs. $1.145$) while local density fluctuations bracket the full RMS boost ($1.166$–$1.200$). Complementary high-acceleration and reference-frame channels remain consistent with screened gravity: 147,075 quasars recover the Galactocentric aberration dipole ($5.99 \pm 0.15\,\mu\mathrm{as\,yr^{-1}}$ formal, $\pm 0.45\,\mu\mathrm{as\,yr^{-1}}$ regional jackknife; quadrupole sky RMS $0.865\,\mu\mathrm{as\,yr^{-1}}$), visit-clustered minor-planet residuals yield an orbital-absorption-corrected Fisher sensitivity of $6.09 \times 10^{-12}\,\mathrm{m\,s^{-2}}$ across multi-radian benchmarks ($5.87 \times 10^{-10}\,\mathrm{m\,s^{-2}}$ for short-arc TNOs alone), and 4,060 astrometric exoplanet orbital solutions show no environmental goodness-of-fit excess. Deriving the local thin-disk screening normalization from first principles and measuring the Galactic-height gradient at fixed acceleration on deeper spectroscopic samples represent the sharpest next tests of the theory.

## References

Banik, I., Pittordis, C., Sutherland, W., Famaey, B., Ibata, R., Mieske, S., & Zhao, H. 2024, MNRAS, 527, 4573. *Strong constraints on the gravitational law from Gaia DR3 wide binaries.*

Boufourou, H. 2026, arXiv e-prints, arXiv:2608.24556. *Estimator forensics for the wide-binary gravity test: the eccentricity–triple coupling manufactures a pseudo-signal, and a pre-registered protocol for Gaia DR4.*

Bovy, J. 2015, ApJS, 216, 29. *galpy: A Python Library for Galactic Dynamics.*

Burnham, K. P. & Anderson, D. R. 2002, *Model Selection and Multimodel Inference: A Practical Information-Theoretic Approach*, 2nd ed. (New York: Springer).

Burrage, C. & Sakstein, J. 2018, Living Reviews in Relativity, 21, 1. *Tests of Chameleon Gravity.*

Chae, K.-H. 2023, ApJ, 952, 128. *Breakdown of the Newton–Einstein Standard Gravity at Low Acceleration in Internal Dynamics of Wide Binary Stars.*

Chae, K.-H. 2024a, ApJ, 960, 114. *Robust Evidence for the Breakdown of Standard Gravity at Low Acceleration from Statistically Pure Binaries Free of Hidden Companions.*

Chae, K.-H. 2024b, ApJ, 972, 186. *Measurements of the Low-acceleration Gravitational Anomaly from the Normalized Velocity Profile of Gaia Wide Binary Stars and Statistical Testing of Newtonian and Milgromian Theories.*

Dsilva, K., Jorissen, A., Sadowski, G., et al. 2026, A&A, accepted (arXiv:2612.05719). *Gaia DR4: Astrometric processing of resolved pairs.*

El-Badry, K., Rix, H.-W., & Heintz, T. M. 2021, MNRAS, 506, 2269. *A million binaries from Gaia eDR3: sample selection and validation of Gaia parallax uncertainties.*

Famaey, B. & Binney, J. 2005, MNRAS, 363, 603. *Modified Newtonian dynamics in the Milky Way.*

Famaey, B. & McGaugh, S. S. 2012, Living Reviews in Relativity, 15, 10. *Modified Newtonian Dynamics (MOND): Observational Phenomenology and Relativistic Extensions.*

Gaia Collaboration, Vallenari, A., Brown, A. G. A., et al. 2023, A&A, 674, A1. *Gaia Data Release 3. Summary of the content and survey properties.*

Gaia Collaboration, Brown, A. G. A., Vallenari, A., et al. 2026a, A&A, accepted (arXiv:2612.06191). *Gaia Data Release 4. Content and Properties.*

Gaia Collaboration, Klioner, S. A., Gerlach, E., et al. 2026b, A&A, accepted (arXiv:2612.06165). *Gaia Data Release 4: Global patterns in the quasar proper motions.*

Hernandez, X. 2023, MNRAS, 525, 1401. *Internal kinematics of Gaia DR3 wide binaries: anomalous behaviour in the low acceleration regime.*

Hernandez, X., Verteletskyi, V., Nasser, L., & Aguayo-Ortiz, A. 2024, MNRAS, 528, 4720. *Statistical analysis of the gravitational anomaly in Gaia wide binaries.*

Hwang, H.-C., Ting, Y.-S., & Zakamska, N. L. 2022, MNRAS, 512, 3383. *The eccentricity distribution of wide binaries and their individual measurements.*

Khoury, J. & Weltman, A. 2004, Physical Review Letters, 93, 171104. *Chameleon Fields: Awaiting Surprises for Tests of Gravity in Space.*

Llinares, C., Mota, D. F., & Winther, H. A. 2014, A&A, 562, A78. *ISIS: a new N-body cosmological code with scalar fields based on RAMSES.*

McKee, C. F., Parravano, A., & Hollenbach, D. J. 2015, ApJ, 814, 13. *Stars, Gas, and Star Formation in the Solar Neighborhood.*

McMillan, P. J. 2017, MNRAS, 465, 76. *The mass distribution and gravitational potential of the Milky Way.*

Milgrom, M. 1983, ApJ, 270, 365. *A modification of the Newtonian dynamics as a possible alternative to the hidden mass hypothesis.*

Milgrom, M. 1994, Annals of Physics, 229, 384. *Dynamics with a Nonstandard Inertia-Acceleration Relation: An Alternative to Dark Matter in Galactic Systems.*

Milgrom, M. 2010, MNRAS, 403, 886. *Quasi-linear formulation of MOND.*

Pecaut, M. J. & Mamajek, E. E. 2013, ApJS, 208, 9. *Intrinsic Colors, Temperatures, and Bolometric Corrections of Pre-main-sequence Stars.* (Online table updated 2022.)

Pittordis, C., Sutherland, W., & Shepherd, P. 2025, Open Journal of Astrophysics, 8. *Wide Binaries from Gaia DR3: testing GR vs MOND with realistic triple modelling.* DOI: 10.33232/001c.142887.

Ratra, B. & Peebles, P. J. E. 1988, Phys. Rev. D, 37, 3406. *Cosmological Consequences of a Spontaneously Broken Scalar Field.*

Raghavan, D., McAlister, H. A., Henry, T. J., et al. 2010, ApJS, 190, 1. *A Survey of Stellar Families: Multiplicity of Solar-type Stars.*

Shaya, E. J. & Olling, R. P. 2011, ApJS, 192, 2. *Very Wide Binaries and Other Comoving Stellar Companions: A Bayesian Analysis of the Hipparcos Catalogue.*

Smawfield, M. L. (2025a). *Temporal Equivalence Principle: Dynamic Time & Emergent Light Speed*. Preprint v0.19 (Jakarta). Zenodo. DOI: 10.5281/zenodo.16921911 (Paper 0)

Smawfield, M. L. (2025b). *Global Time Echoes: Distance-Structured Correlations in GNSS Clocks*. Preprint v0.29 (Jaipur). Zenodo. DOI: 10.5281/zenodo.17127229 (Paper 1)

Smawfield, M. L. (2025c). *Global Time Echoes: 25-Year Analysis of CODE Precise Clock Products*. Preprint v0.23 (Cairo). Zenodo. DOI: 10.5281/zenodo.17517141 (Paper 2)

Smawfield, M. L. (2025d). *Global Time Echoes: Raw RINEX Consistency Test*. Preprint v0.10 (Kathmandu). Zenodo. DOI: 10.5281/zenodo.17860166 (Paper 3)

Smawfield, M. L. (2025e). *Temporal-Spatial Coupling in Gravitational Lensing: A Reinterpretation of Dark Matter Observations*. Preprint v0.11 (Tortola). Zenodo. DOI: 10.5281/zenodo.17982540 (Paper 4)

Smawfield, M. L. (2025f). *Global Time Echoes: Empirical Synthesis*. Preprint v0.9 (Singapore). Zenodo. DOI: 10.5281/zenodo.18004832 (Paper 5)

Smawfield, M. L. (2025g). *Temporal Topology Saturation Scale: Cross-Scale Consistency of $\rho_T$*. Preprint v0.13 (New Delhi). Zenodo. DOI: 10.5281/zenodo.18064365 (Paper 6)

Smawfield, M. L. (2025h). *The Soliton Wake: Exploring RBH-1 as a Temporal Topology Candidate*. Preprint v0.6 (Blantyre). Zenodo. DOI: 10.5281/zenodo.18059250 (Paper 7)

Smawfield, M. L. (2025i). *Global Time Echoes: Optical-Domain Consistency Test via Satellite Laser Ranging*. Preprint v0.8 (Mombasa). Zenodo. DOI: 10.5281/zenodo.18064581 (Paper 8)

Smawfield, M. L. (2025j). *What Do Precision Tests of General Relativity Actually Measure?* Preprint v0.10 (Istanbul). Zenodo. DOI: 10.5281/zenodo.18109760 (Paper 9)

Smawfield, M. L. (2026a). *Temporal Equivalence Principle: Suppressed Density Scaling in Globular Cluster Pulsars*. Preprint v0.11 (Caracas). Zenodo. DOI: 10.5281/zenodo.18165798 (Paper 10)

Smawfield, M. L. (2026b). *The Cepheid Bias: Resolving the Hubble Tension*. Preprint v0.13 (Kingston upon Hull). Zenodo. DOI: 10.5281/zenodo.18209702 (Paper 11)

Smawfield, M. L. (2026c). *Temporal Equivalence Principle: A Unified Resolution to the JWST High-Redshift Anomalies*. Preprint v0.10 (Kos). Zenodo. DOI: 10.5281/zenodo.19000827 (Paper 12)

Smawfield, M. L. (2026d). *Temporal Equivalence Principle: Temporal Shear Recovery in Gaia DR3 Wide Binaries*. Preprint v0.8 (Kilifi). Zenodo. DOI: 10.5281/zenodo.19102061 (Paper 13)

Smawfield, M. L. (2026e). *Cosmological Voids vs Temporal Shear: An Empirical Falsification of Kinematic Hubble Tension Solutions*. Preprint v0.5 (Valencia). Zenodo. DOI: 10.5281/zenodo.22150139 (Paper 31)

Smawfield, M. L. (2026f). *TEP-9: An Outer Solar System Proper-Time Domain Boundary from Extreme Trans-Neptunian Objects and Oort-Spike Comets*. Preprint v0.3 (Addis Ababa). (Paper 36)

## Data availability and reproducibility

The repository contains the analysis scripts, frozen response tables under `data/theory`, endpoint membership, predictions and covariance matrices under `validation`. The offline verifier reconstructs both joint scores and the velocity ratios from these products. It does not require access to Gaia.

Catalogue reconstruction additionally requires the El-Badry parent CSV, the companion TEP-WB inputs described in the data manifest and Gaia Archive access. Set `TEP_WB_ROOT` to the TEP-WB checkout if it is outside the default sibling directory. The stratified catalogue uses the `_strat` suffix. The discovery sample and later uniform selection overlap. Counts from those analyses must not be added.

Steps 000–002 and 026–033 construct the earlier samples. Steps 010–014 exercise the twelve-source epoch fixture. Steps 015–019 supply minor-planet and candidate-host products. Steps 034–038 generate the quasar analysis, wide-binary comparisons, injection forecasts and neighbour search. Step 039 checks the numerical pipeline. Step 040 transfers the Paper 0 and Paper 13 boundary conditions and tests companion hosts, chance alignments and velocity cuts. Step 041 runs the cross-version PDE regression, central-potential non-Keplerian orbit integration, nonlinear environmental averaging, MOND core comparison and reference-independent height controls. Step 023 compares the manuscript with the outputs after the site build, and `scripts/verify_release.py --exports` verifies all frozen checksums, covariance reconstructions, metadata exports and PDF copies against the tagged deposit commit. The README lists commands and input requirements.