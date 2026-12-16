# Temporal Equivalence Principle: Gaia DR4 Wide-Binary Screening, Environmental Modulation, and Cross-Scale Astrometric Tests
**Matthew Lukin Smawfield**
Version: v0.1 (Delphi)
First published: 17 December 2026 · Last modified: 17 December 2026
DOI: pending

---

## Abstract

Gaia Data Release 4 (66 months of astrometry, expanded radial velocities, FLAME evolutionary masses, and five-channel multiplicity catalogs) enables direct weak-field gravity tests ($a \lesssim 10^{-10}\,\mathrm{m\,s^{-2}}$) free of the main selection and calibration ambiguities of Gaia DR3. We test the Temporal Equivalence Principle (TEP)—in which a universally coupled conformal scalar field generates an environmentally screened Temporal Shear—across four Gaia DR4 channels.

Confirming wide binaries solely via scale-free DR4 radial velocities and parallaxes ($\ge 96.5\%$–$99.1\%$ purity from sky-shuffle controls) removes proper-motion selection circularity. Across a magnitude-uniform $G_{\max} < 14.5$ all-separation expansion ($N = 7{,}083$ RV-confirmed FLAME binaries; $3{,}973$ in the five-channel census) with 3D spherical perspective subtraction, vetoing all five internal 66-month multiplicity channels plus live $<100$ kAU wide-field degrouping against 1,221,272 Gaia DR4 field stars (combined six-channel incidence $14.64\%$ inner vs. $12.16\%$ outer, $p = 0.119$) leaves $N = 6{,}240$ isolated binaries with an outer-to-inner ($s \ge 10$ vs. $<1$ kAU) RMS velocity ratio of $1.190$ ($p < 0.0003$; $1.174$ under $<250$ kAU Jacobi degrouping; $1.145$ Huber M-estimator; $1.153$ interquartile mean; $1.086$ for $\tilde{v} < 1.25$; and $1.185$ on the $N = 3{,}973$ subset, $1.196$ under twelve purity cuts, $1.132$ for $\tilde{v} < 1.5$). The excess is sky-plane isotropic ($R_{\rm rad}/R_{\rm tan} = 1.003$), persists at fixed angular separation ($1.165$, $p = 0.0037$) and narrow distance shells, collapses across masses onto internal acceleration $g_N = GM/s^2$ ($\chi^2_3 = 0.96$), and is excluded across both a 30-model hidden-triple completeness grid (max core ratio $1.018$; $\chi^2_5 \ge 34.20$, $p \le 2.2 \times 10^{-6}$) and a 20-model long-period ($6$–$1{,}000$ yr) triple $\times$ eccentricity-gradient evasion grid (max Huber ratio $1.059$; $\chi^2_{\rm cov} \ge 38.94$, $p < 2.5 \times 10^{-7}$).

Calibrating ambient shear solely on local midplane binaries ($|Z| < 100$ pc, $d < 200$ pc: $\hat u_{\rm mid} = 0.315$, DR3-fixed $p = 1/2$) predicts three disjoint held-out $|Z|$ strata with zero free parameters ($\chi^2_3 = 0.02$, $p = 0.999$ vs. Newton $\chi^2_3 = 18.15$) and matches the independent `strat50k` RV boost ($1.255$ predicted vs. $1.255$ observed). Across the enlarged strictly pair-disjoint dataset ($6{,}240 + 4{,}608 = 10{,}848$ systems; $|S_1 \cap S_2| = 0$ shared stars verified), 1-parameter coupled Milky Way quadrature TEP ($u_{\rm eff}(|Z|) = [u_{\rm kin}^2 + u_\rho^2\rho_b(|Z|)/\rho_b(0)]^{1/2}$ with fixed $u_{\rm kin} = 0.1629$ and split-hemisphere cross-validated $\hat{u}_\rho = 0.450$) achieves 9-bin $\chi^2 = 6.85$ ($p = 0.553$; $7.18$ for DR3 $p = 1/2$ TEP) and 15-bin 2D $(g_N \times |Z|)$ $\chi^2 = 12.11$ ($p = 0.597$), outperforming Newton ($\Delta\mathrm{AIC}_9 = +65.1$), Standard-$\nu$ MOND+EFE ($+49.4$), triples ($+12.6$ in 9-bin; $+20.2$ in 15-bin), and McGaugh RAR MOND+EFE ($\chi^2_9 = 27.01$, $p = 0.00140$, $\Delta\mathrm{AIC}_9 = +18.2$; $\Delta\mathrm{AIC}_{15} = +8.3$). At matched distance ($180$–$450$ pc) and under 1:1 $(\ln d, \ln M, \ln s)$ caliper matching, six-channel-degrouped outer binaries rise with $|Z|$ by $+0.119 \pm 0.051$ ($p_{\rm 1s} = 0.0083$; caliper Huber $+0.130 \pm 0.065$, $p_{\rm 1s} = 0.0227$; bound-core caliper $+0.114 \pm 0.056$, $p_{\rm 1s} = 0.0187$), matching TEP and opposing MOND+EFE.

Orthogonal DR4 controls confirm high-acceleration screening: 1,884 bright quasars show no Galactic-latitude proper-motion trend ($p = 0.703$; inferred acceleration sensitivity $3.30\,\mu\mathrm{as\,yr^{-2}}$); 194,141 Solar System transit residuals out to Eris ($r = 96.2$ AU) and Sedna ($r = 85.3$ AU) remain flat ($0.96$–$1.03$) with an absorption-corrected 95% upper limit $|a_{\rm anom}| < 2.12 \times 10^{-12}\,\mathrm{m\,s^{-2}}$ ($204\times$ below naive $n = 2$ extrapolation); and 4,177 exoplanet orbits ($0.2$–$3$ AU) show no detected matched-$|Z|$ excess ($p = 0.297$). The per-transit epoch-astrometry pipeline is validated on the 12-source prerelease fixture awaiting bulk DataLink stability.

*Keywords:* Temporal Equivalence Principle – Gaia DR4 – wide binaries – weak-field gravity – environmental screening – radial velocities – FLAME masses – solar-system astrometry – exoplanet orbits – MOND

## 1. Introduction

Gaia Data Release 3 (DR3) provided astrometry for more than a million wide binary stars, opening a direct laboratory for gravity in the extreme weak-field regime ($a \lesssim 10^{-10}\,\mathrm{m\,s^{-2}}$). The companion DR3 analysis (Paper 13, TEP-WB) identified a screening transition at $R_s = 2{,}646 \pm 182$ AU with linear velocity-profile excess $\alpha_{\rm sat} = 0.366 \pm 0.012$, together with an environmental ordering consistent with the Temporal Equivalence Principle (TEP). Yet the physical interpretation of the wide-binary signal has remained contested, and the integrated DR3 parameters — single-epoch position, parallax, and proper motion without comprehensive radial velocities, spectroscopic masses, or 66-month multiplicity solutions — left open several key systematic objections.

Chae (2023, 2024a) and Hernandez (2023) report a significant velocity boost at wide separations ($s > 3{,}000$ AU), interpreting it as evidence for Modified Newtonian Dynamics (MOND) at sub-galactic scales. Hernandez et al. (2024) and Chae (2024b) showed that the excess persists in kinematically cleaner subsamples and argued that triple contamination alone cannot account for the observed profile. By contrast, Banik et al. (2024) argue that their Gaia DR3 analysis is consistent with Newtonian gravity once hierarchical triple contamination is modeled explicitly, and Pittordis et al. (2025) reach a similar conclusion using triple population synthesis, attributing the apparent velocity excess to unresolved inner binaries that perturb photocenters and bias photometric masses. The debate therefore hinges on whether an outer velocity excess survives scale-free radial-velocity confirmation, spectroscopic mass estimates, exact three-dimensional perspective subtraction, and 66-month multiplicity vetoes, and whether its kinematic morphology and environmental dependence distinguish among Newtonian gravity, hierarchical triples, MOND with the Galactic External Field Effect (EFE), and screened conformal gravity.

Gaia Data Release 4, published on 2 December 2026, extends the observational baseline to 66 months across approximately 2.8 billion sources (Gaia Collaboration et al. 2026a; Gaia DR4 documentation), delivering expanded radial velocities, RVS spectroscopic astrophysical parameters (`gaiadr4.ap_rvs`), 66-month non-single-star catalogs (`nss_acceleration_astro`, `nss_two_body_orbit`, `nss_non_linear_spectro`, and `nss_resolved_pair`), per-transit Solar System astrometry, and exoplanet orbital catalogs. Because photon propagation is conformally invariant, a static conformal factor $A(\phi)$ leaves no imprint on per-transit positions, and a uniform clock-rate rescaling is absorbed into fitted astrometric and orbital parameters; what acts dynamically on orbital motion is the Temporal Shear $\Sigma_\mu \equiv \nabla_\mu \ln A$, which produces an anomalous central radial acceleration $c^2\Sigma^{\rm obs}$ in diffuse weak-field environments while remaining strongly suppressed in dense or high-acceleration regimes.

This paper executes a four-channel Gaia DR4 empirical programme anchored against the frozen DR3 wide-binary baseline: (i) wide-binary kinematics re-measured with 66-month DR4 astrometry, scale-free DR4 radial-velocity confirmation with local sky-shuffle purity controls, direct DR4 FLAME spectroscopic stellar masses (`mass_flame_spec`), exact 3D spherical perspective subtraction, full DR4 non-single-star multiplicity vetoes, distance-shell and conservation controls, and matched Galactic-$|Z|$ environmental diagnostics; (ii) extragalactic proper-motion stability across 1,884 clean bright Gaia DR4 quasars alongside validation of the transit-level epoch-astrometry pipeline on the 12-source June 2026 DR4 prerelease fixture (queued for full-archive 2D Keplerian fits once ESA DataLink endpoints stabilize); (iii) outer Solar System minor-planet astrometry across 276,921 fitted bodies (194,141 per-transit residuals across 752 objects out to Eris at $r = 96.2$ AU and Sedna at $a = 488$ AU), testing deep solar screening inside $r < 100$ AU and the radial localization of the outer Solar System proper-time domain boundary identified in Paper 36 (TEP-9); and (iv) 9,581 Gaia DR4 exoplanet candidate hosts (4,177 astrometric two-body orbits) providing an independent high-acceleration ($0.2$–$3$ AU) screened-regime environmental control across Galactic height.

To keep empirical inference cleanly separated from theoretical interpretation, Sections 4.3–4.6 establish the model-independent Gaia DR4 wide-binary observations first — selection-circularity diagnostics, perspective-corrected spectroscopic-mass velocity profiles, distance-shell decompositions, sky-plane radial-vs-tangential isotropy, fixed-angular-separation persistence, full DR4 multiplicity and SB2 vetoes, hemisphere, main-sequence, and metallicity invariance checks, mass-split acceleration collapse, and vertical Galactic-$|Z|$ modulation — before confronting them jointly with selection-aware forward models of Newtonian gravity, hierarchical triples, MOND+EFE, and the two-branch embedded PDE operator of TEP. The claim-discipline framework for the TEP corpus is established in Paper 9 (TEP-EXP).

## 2. Theoretical Framework: Temporal Shear Recovery

Unlike MOND, which is organized around a universal acceleration threshold $a_0 \approx 1.2 \times 10^{-10}$ m/s$^2$ (Milgrom 1983), the Temporal Equivalence Principle (TEP) is organized around Temporal Shear recovery in weak-field environments of a conformal scalar field. Paper 0 selects the $\sigma=1$ reciprocal matter metric, with local lapse $A_{\rm loc}=\exp(-u_{\rm grav})$ and spatial factor $A_{\rm loc}^{-2}A_{\rm sp}^2$. The wide-binary calculation uses its weak-field, slow-motion limit, where the disformal contribution is negligible and $\ln A_{\rm loc}$ supplies the temporal part of the matter-frame potential. The underlying screening transition is associated with a Temporal Topology saturation scale $\rho_T \approx 20$ g/cm$^3$ (Smawfield 2025g), which is not a binary on/off threshold but a non-linear saturation scale of the conformal-factor sector. In the language of scalar-tensor theory, the gravitational metric $g_{\mu\nu}$ corresponds to the Einstein frame and the matter metric $\tilde{g}_{\mu\nu}$ to the Jordan frame; the kinematic observables measured here—orbital velocities and projected separations—are defined in the Jordan frame, where matter propagates and clocks tick. The conformal factor $A(\phi)$ therefore enters the velocity ratio $\tilde{v}$ directly through its effect on matter-frame proper time, not merely as a post-Newtonian correction to the Einstein-frame potential. This frame distinction is what ties the kinematic enhancement to the clock-rate signature in Section 2.2.

In the weak-field limit, writing $\Theta = \ln A$, the matter-frame potential is $\Phi_{\rm eff} \simeq \Phi_N + c^2\Theta$. Matter-frame motion therefore responds to

\begin{equation} \label{eq:effective_acceleration} \mathbf{a}_{\rm eff} = -\nabla\Phi_N - c^2\,\boldsymbol{\Sigma}^{\rm obs}, \qquad \boldsymbol{\Sigma}^{\rm obs} = \mathcal{S}_\Sigma(\mathcal{E})\,\nabla\ln A \end{equation}

where $\mathcal{S}_\Sigma(\mathcal{E})$ is the environmental screening factor that suppresses the locally observable Temporal Shear. For an approximately radial binary response,

\begin{equation} \label{eq:vc_squared} v_c^2(s) \simeq \frac{GM}{s} + c^2\,s\,\hat{\mathbf{s}}\cdot\boldsymbol{\Sigma}^{\rm obs} \end{equation}

The observed velocity enhancement is therefore the kinematic projection of recovered Temporal Shear, while $\alpha_{\rm sat}$ parameterizes the wide-binary channel response rather than the microscopic coupling $\beta_A$. Concerning photon propagation across the DR4 channels (Sections 5 and 6), the general TEP matter metric takes the form $\tilde{g}_{\mu\nu} = A^2(\phi)g_{\mu\nu} + B(\phi)\nabla_\mu\phi\nabla_\nu\phi$ (Paper 0). In the purely conformal limit ($B = 0$), null geodesics satisfy $\mathrm{d}\tilde{s}^2 = 0 \Leftrightarrow \mathrm{d}s^2 = 0$, so static conformal potentials imprint no anomalous deflection or proper-motion shear on extragalactic light. When reciprocal spatial–temporal rescaling or disformal terms ($B \neq 0$) enter, weak-field departures from conformal null propagation scale at second order in the local field gradient as $\mathcal{O}(B(\nabla\phi)^2/A^2) \sim \mathcal{O}(|\boldsymbol{\Sigma}^{\rm obs}|^2)$ or as screened PPN corrections $(1 - \gamma) \ll 10^{-5}$ in the Solar System, falling well below Gaia DR4 quasar proper-motion and Solar System astrometric sensitivities while preserving closed-loop holonomy ($H_{\rm resid}$) as a distinct inter-sector observable. Throughout this paper, wide-binary predictions evaluate the embedded binary two-branch PDE operator coupled to an empirical Galactic baryonic-density prescription for the ambient boundary shear $u_0(|Z|)$, rather than a full three-dimensional Milky Way scalar-field PDE solution, which remains a dedicated theoretical next step (Section 7.3).

### 2.1 The Screening Radius

$R_T$ here denotes the projected separation at which the Temporal Shear suppression transitions from the screened to active-shear regime, related to but distinct from the GNSS correlation length $\lambda_T$ (which characterises the radial relaxation scale within a gravitational well) and the geometric saturation radius $R_T(M, \rho_T, \epsilon_{\rm env})$ derived in Paper 6 (which characterises the system-level boundary condition for a self-gravitating source of mass $M$). The wide-binary screening radius $R_s$ introduced below in Equation (\ref{eq:screening_radius}) is the empirical density-scaling benchmark for this transition scale.

For a binary of total mass $M$, the locally active Temporal Shear $\Sigma_\mu \equiv \nabla_\mu \ln A(\phi)$ is suppressed continuously by the environmental and source state rather than gated by an on/off density threshold (Smawfield 2025a, Section 7). As the binary's internal Newtonian potential becomes shallow enough that the source-charge sector no longer fully suppresses the locally observable Temporal Shear, the residual gradient of $\ln A$ generates an additional kinematic enhancement above the Keplerian baseline. The transition is therefore characterized by a continuous recovery of the Temporal Shear, parameterized below by an effective screening radius $R_s$.

Galactic embedding changes the wide-binary response. Paper 13 computes this response using the selected two-branch scalar operator in the ambient Galactic field. The power-law density scaling retained here serves as a DR3 comparison for the stratification test.

\begin{equation} \label{eq:rho_floor} \rho_{\rm floor} = \epsilon_{\rm env}\,\rho_T \end{equation}

\begin{equation} \label{eq:screening_radius} R_s = \sqrt{\frac{GM}{g_t}} \propto M^{1/2}, \qquad \rho_{\rm eff}(R_s) \equiv \frac{3M}{4\pi R_s^3} = \rho_{\rm floor} = \epsilon_{\rm env}\,\rho_T \end{equation}

Here $\epsilon_{\rm env} < 1$ is the pre-screening factor generated by the Galactic environment, and the formula above is the benchmark expression for $R_s$; in TEP it serves as a benchmark rather than a unique prediction of the underlying theory. Two of the three ingredients—$\rho_T$ and the field equation whose solution determines $\epsilon_{\rm env}$—are already derived in earlier work. The Temporal Topology saturation scale $\rho_T \approx 20$ g/cm$^3$ is anchored by GNSS atomic-clock networks and supported by SPARC rotation-curve slopes and compact-object consistency tests (Smawfield 2025g). The environment-dependent effective potential $V_{\rm eff}(\phi;\rho)$ whose ground state sets the local screening floor follows from the TEP two-metric action together with an admissible self-interaction sector (Smawfield 2025a, &sect;7). The character of the transition is further tested by comparing the canonical phenomenological TEP recovery profile to alternative transition morphologies. As shown in Section 4, both the thin-shell exterior profile itself and a sigmoid step-like proxy are rejected relative to the TEP exponential ($\Delta\chi^2 = +613.0$ and $+131.5$, respectively; Table 4.1). This rejection is naturally explained by the continuous Temporal Topology framework: the field gradient recovers smoothly, not via a step-function onset.

The characteristic acceleration threshold of the selected two-branch kinetic sector is $g_t = cH_{\rm drift}/(2|\beta_A|) \simeq 3.40\times 10^{-10}$ m/s$^2$ (at canonical $\beta_A = -1$ and $H_{\rm drift} = 70$ km/s/Mpc). The isolated radius $r_*(M) = \sqrt{GM/g_t} \propto M^{1/2}$ sets the intrinsic scale at which the kinetic stiffness transitions from the high-gradient quadratic regime to the low-gradient flat branch. In the Galactic disk, embedding in the Milky Way's background Temporal Shear modifies the boundary condition: solving the nonlinear elliptic PDE under self-consistent Solar-circle scalar shear ($u_0 \simeq 0.1629$) with isotropic deprojection yields a pure-propagator prediction ($q^2 = 1$) of $\alpha_{\rm sat} = 0.371$ (matching the derived flux identity $\Gamma_{\rm WB} = 4\sqrt{2}/k \simeq 0.353$ at $k = 16.03$) and an embedded monopole transition at 3,676 AU, refined to 2,940 AU under two-centre mutual-force integration (Paper 0, Paper 13). The DR3 observational baseline of $2{,}646\pm182$ AU (statistical; $\pm609$ AU total systematic budget) and $\alpha_{\rm sat}=0.366\pm0.012$ matches this two-branch closure at $0.44\sigma$ on amplitude and $0.48\sigma$ on scale, while strongly disfavoring the historical unit-term cubic benchmark ($1+2\xi$; $\alpha_{\rm sat}^{\rm pred} \approx 0.719$) at $29.4\sigma$. These frozen values establish the reference baseline for the DR4 tests.

The absolute value of $\epsilon_{\rm env}$ at a given Galactic position remains calibration-dependent at this stage. Numerically, using the sample median total mass ($M \approx 1.2\,M_\odot$), the observed onset corresponds to $\rho_{\rm eff} = 3M/(4\pi R_s^3) \approx 9.2 \times 10^{-18}$ g/cm$^3$, giving $\epsilon_{\rm env} \approx 4.6 \times 10^{-19}$ within the density-scaling benchmark. The height dependence of $\epsilon_{\rm env}$ is then semi-predictive within that benchmark: the screening radius is taken to scale as a power law in ambient baryonic density, $R_s \propto \rho_{\rm amb}^{p}$, so the ratio of screening radii at two Galactic heights depends only on the ambient density ratio and the empirical scaling exponent $p$. As shown in Paper 13 (Smawfield 2026d), the square-root benchmark $p = 1/2$ combined with a standard three-component Galactic density model reproduces the observed environmental $R_s$ ratio within $\sim 1\sigma$. The TEP-native statement is qualitative—more strongly screening environmental states more strongly suppress the locally observable Temporal Shear—while the quantitative exponent $p$ is an empirical property of the environmental response, not of a specified microscopic completion (the inverse-power chameleon form that motivates the parameterization $p = 1/(n+1)$ is excluded under the TEP coupling convention; Smawfield 2025a, F1). Promoting the absolute $\epsilon_{\rm env}$ to a first-principles prediction would require solving $\nabla^2\phi = dV_{\rm eff}/d\phi$ across the full three-dimensional baryonic density field, feasible with existing N-body–scalar-field codes (e.g., Llinares, Mota & Winther 2014). The large gap between $\rho_T$ and $\rho_{\rm eff}$ does not imply two unrelated saturation scales; it reflects the many orders of magnitude of pre-screening already absorbed by the Galactic halo and disk before the binary's own potential is tested.

### 2.2 The Velocity Enhancement Profile

Within this framework, the kinematic profile is expected to satisfy three qualitative constraints: (i) $\tilde{v} \to 1$ in the fully screened limit $s \ll R_s$; (ii) a monotonic transition near $s \sim R_s$; and (iii) saturation at a bounded enhancement $\tilde{v} \to 1 + \alpha_{\rm sat}$ for $s \gg R_s$. These follow directly from conformal-sector screening and do not depend on the detailed nonlinear field dynamics.

These qualitative features are not merely asserted; they follow from the continuous Temporal Topology of the conformal scalar field. In the TEP framework (Smawfield 2025a, &sect;7), screening operates not via the thin-shell approximation but through the continuous spatial profile of $\ln A(\phi)$ (the Temporal Topology), governed by the non-linear superposition of conformal-factor gradients (the Temporal Shear, $\Sigma_\mu \equiv \nabla_\mu \ln A = \alpha(\phi)\,\nabla_\mu\phi$). In dense environments the source-charge sector and environmental state drive the locally observable shear toward zero, flattening the Temporal Topology. As that suppression weakens with the diluting ambient environment—rather than crossing a binary on/off density threshold—the Temporal Shear recovers continuously, producing a smooth transition from the screened to the active-shear regime. This Temporal-Topology framing is independent of the specific microscopic screening completion; the empirical density-scaling benchmark used in &sect;2.1 is consistent with the same continuous-suppression ontology shared by the admissible completions (Vainshtein, Galileon, DBI, symmetron, or other density-dependent equilibria satisfying the F1–F6 constraints).

The classical thin-shell formalism (Khoury & Weltman 2004; Burrage & Sakstein 2018) provides useful context. For a screened mass $M$ with screening radius $R_s$ embedded in a background of effective scalar mass $m_{\rm bg} = \sqrt{V_{\rm eff}''(\phi_{\rm bg})}$, the exterior scalar field profile obtained under thin-shell matching conditions is:

\begin{equation} \label{eq:field_profile} \phi(r) = \phi_{\rm bg} - C\,\frac{R_s}{r}\,e^{-m_{\rm bg}(r - R_s)}, \qquad r > R_s \end{equation}

where $C$ is determined by the thin-shell matching and the $R_s/r$ prefactor arises from the thin-shell boundary. The corresponding unscreening fraction $f(s) = 1 - (R_s/s)\,e^{-m_{\rm bg}(s - R_s)}$ produces onset–rise–saturation morphology with a step-like character at $R_s$.

However, the TEP Temporal Topology framework replaces the thin-shell approximation with a continuous field profile. Without a step-function matching condition, the $R_s/s$ geometric prefactor—which encodes the thin-shell boundary—does not arise. Continuous Temporal Topology therefore requires a smooth, one-scale recovery from the screened state toward a finite asymptotic Temporal Shear. The canonical wide-binary realization of this relaxation is the pure exponential:

\begin{equation} \label{eq:velocity_profile} \tilde{v}(s) = 1 + \alpha_{\rm sat}\bigl(1 - e^{-s/R_s}\bigr) \end{equation}

where $R_s$ is the characteristic scale of the Temporal Topology transition and $\alpha_{\rm sat}$ is the saturation amplitude set by the asymptotic Temporal Shear. This is adopted as the canonical fitting function throughout the analysis. Unlike the thin-shell formula, the pure exponential is the canonical one-scale realization of continuous Temporal Topology in the wide-binary sector, containing exactly the two physical quantities required by the TEP screening geometry: the recovery scale $R_s$ and the asymptotic response $\alpha_{\rm sat}$. Equation (\ref{eq:velocity_profile}) is the minimal smooth realization of the TEP onset–recovery–saturation morphology; the transition scale and environmental ordering, rather than the exact exponential shape alone, carry the physical inference. Mass and environmental variation broaden this canonical profile rather than changing its underlying onset–recovery–saturation structure, as demonstrated explicitly by the mass-convolved TEP model in Section 4.1. A literal first-principles prediction for the precise profile shape would require solving the full coupled system $\nabla^2\phi = dV_{\rm eff}/d\phi$ in the realistic potential of each binary within its Galactic environment. What the data can test at this stage is whether the morphological class of profile predicted by continuous Temporal Topology—finite onset, smooth exponential rise, bounded saturation—is preferred over the alternatives (scale-free MOND, constant boost, flat Newtonian, or the sharper step-like transition of the thin-shell sigmoid). The sensitivity of the inferred transition scale to the choice of functional form is assessed explicitly in Section 4 by fitting sigmoid and double-exponential alternatives, and the resulting spread is absorbed into the systematic uncertainty budget. As shown there, all three transition models agree on a $\sim 2{,}000$–$3{,}200$ AU onset scale, confirming that the inferred $R_s$ is a robust feature of the data rather than an artifact of any particular parametric choice. Notably, the data reject both the stated thin-shell exterior profile ($\Delta\chi^2 = +613.0$ versus the TEP exponential) and the sigmoid step-like proxy ($\Delta\chi^2 = +131.5$). This rejection is naturally explained by the continuous Temporal Topology framework: the field gradient recovers smoothly, not via a step-function onset.

A natural question is what distinguishes TEP screening from a generic chameleon or symmetron model at the observational level, given that the qualitative profile shape (onset, rise, saturation) is common to all screening gravities. The answer lies in three features that go beyond morphology. First, TEP makes a quantitative cross-scale prediction: the same universal conformal sector and Temporal Topology saturation architecture that govern atomic and compact-object phenomenology (Smawfield 2025g) also set the Galactic screening floor. The wide-binary transition scale is therefore not theoretically isolated within the binary sector, but is anchored to independently measured TEP scales. Second, the environmental test (Sections 4.3–4.6 and 7) probes the environmental dependence of the locally observable Temporal Shear generated by the conformal sector; in the density-scaling benchmark this dependence projects primarily onto ambient baryonic density and vertical Galactic height $|Z|$. Third, continuous Temporal Topology predicts a smoother recovery than the thin-shell approximation of standard chameleon models; in the canonical wide-binary realization adopted here, that recovery is represented by the pure exponential $\tilde{v}(s) = 1 + \alpha_{\rm sat}(1 - e^{-s/R_s})$ rather than the thin-shell form $f(s) = 1 - (R_s/s)\,e^{-m_{\rm bg}(s-R_s)}$ with its geometric $R_s/s$ prefactor. Notably, the DR3 baseline data already favor this smooth morphology over both the stated thin-shell profile ($\Delta\chi^2 = +613.0$) and the sigmoid step-like proxy ($\Delta\chi^2 = +131.5$; Section 4.1). In the executed Gaia DR4 analysis below (Sections 4.3–4.6), two-component radial velocities enable three-dimensional perspective subtraction, sky-shuffle bound confirmation, and sky-plane radial-versus-tangential isotropy testing directly. Future measurements of the transition radius as a function of Galactocentric radius $R_{\rm gc}$ will further discriminate among candidate completions, since the density-scaling benchmark adopted here maps the screening floor onto the local baryonic density rather than the total gravitational potential, whereas symmetron- or Vainshtein-style completions imply different gradient-profile dependences.

## 3. Data and Methodology

### 3.1 Gaia DR4 Wide-Binary Samples and Multiplicity Vetoes

The Gaia DR4 wide-binary analysis re-measures wide-angle El-Badry et al. (2021) parent binary candidates (358,370 pairs) with 66-month Gaia DR4 astrometry and radial velocities across two complementary samples, anchored against the 341,315-system DR3 baseline (Paper 13): (i) an inverse-probability-weighted stratified sample of 49,994 wide-angle pairs (`strat50k`, Steps 000–002 and 026–032), which densely samples wide separations and intermediate chance-alignment scores so selection probabilities can be inverted explicitly, yielding 42,142 high-purity systems, 37,523 noise-budgeted pairs ($\sigma_v/v_c \le 0.5$), and 19,997 pairs with two-component DR4 radial velocities; and (ii) an expanded bright RV-eligible catalog of 21,924 complete pairs (assembled from 44,333 unique stars ingested across all 22,417 targeted parent candidate pairs prior to dropping incomplete one-component archive joins, Steps 033 and 035: all 6,041 inner $s < 1$ kAU pairs with $G < 13.5$, all 10,376 outer $s \ge 10$ kAU pairs with $G < 15.0$, and 6,000 intermediate $1$–$10$ kAU pairs with $G < 13.5$), joined directly with `gaiadr4.ap_rvs` and `gaiadr4.nss_acceleration_astro` (16,352 noise-budgeted pairs; 16,051 with finite two-component DR4 radial velocities). A 1,000-pair identity audit against `gaiadr4.dr3_neighbourhood` confirms $99.09\%$ unchanged source identifiers and a median positional offset of $0.041$ mas, while an `all_source_astrometry` fallback recovers 2,659 of 2,662 missing-astrometry entries.

Both samples enforce single-star astrometric reliability, DR3-to-DR4 positional continuity ($< 20$ mas), parallax $\mathrm{S/N} > 20$, proper-motion $\mathrm{S/N} > 10$, $\mathrm{RUWE} < 1.2$, `ipd_frac_multi_peak` $\le 2\%$, photometric completeness, and $50 < s < 50{,}000$ AU. Rather than relying on a hard proper-motion-based $R_{\rm chance\_align} < 0.01$ cut — which Step 026 and Step 028 show kinematically removes genuine fast wide binaries — physical binarity is confirmed solely through scale-free Gaia DR4 radial-velocity and parallax consistency ($|\Delta\mathrm{RV}| < 2 v_c$, $\sigma(\Delta\mathrm{RV}) < 1\,\mathrm{km\,s^{-1}}$, $|\Delta\pi|/\sigma_\pi < 3$, plus $|\Delta\mathrm{RV}|/\sigma < 2$ in the deep `strat50k` sample), calibrated by 200-repeat local sky-shuffle null controls pairing each primary with RVs from its 101 nearest sky neighbors.

To test unresolved hierarchical-triple contamination directly with 66-month DR4 products (the primary systematic highlighted by Banik et al. 2024 and Pittordis et al. 2025), Step 035 cross-matches all 5,596 stars in the 2,798-binary spectroscopic-mass sample against all four published Gaia DR4 Non-Single-Star tables: `gaiadr4.nss_acceleration_astro`, `gaiadr4.nss_two_body_orbit` (162 matched stars), `gaiadr4.nss_non_linear_spectro` (0 matches), and `gaiadr4.nss_resolved_pair` (608 matched stars, jointly processing pairs within $4''$ including candidate hierarchical triples; Dsilva et al. 2026). Step 036 extends this audit across 18,009 stars using half-billion-star `gaiadr4.ap_xp` (`mass_flame`, evolutionary stage `evolstage_flame`, and extinction `azero_gspphot`), matching exact `(source_id, source_id_secondary)` partner links in `gaiadr4.nss_resolved_pair` (separating $1{,}479$ self-confirmed close binary pairs from $127$ true third-star triples within $4''$) and adding `gaiadr4.rvs_two_body_orbit` plus the RVS double-lined binary flag (`fraction_double_lined` in `gaiadr4.all_source_rvs`) to yield 4,354 RV-confirmed FLAME-mass binaries (3,973 after five-channel multiplicity veto). Step 038 completes this selection uniformly across all separations ($100 \le s < 45{,}000$ AU) down to $G_{\max} < 14.5$ (plus outer $G_{\max} < 15.0$, 102,243 unique stars and 49,381 complete pairs; $N = 7{,}083$ RV-confirmed FLAME binaries) and adds Channel 6 wide-field degrouping out to $100$ kAU and $250$ kAU via live nested HEALPix primary-key scans of 1,221,272 local `gaiadr4.gaia_source` field stars combined with a 3D Cartesian KD-tree across all 716,740 parent stars ($N = 6{,}240$ six-channel-degrouped binaries). Combined with $\mathrm{RUWE} < 1.1$, `ipd_frac_multi_peak` $= 0$, `rv_renormalised_gof` $< 2.0$, and photometric non-variability, this provides a comprehensive empirical multiplicity and degrouping suite alongside tail-immune core estimators (Huber M-estimator, interquartile mean, and bound-core RMS; Boufourou 2026) and explicit forward modeling of surviving unresolved triples.

### 3.2 Stellar Mass Calibration and Gaia DR4 Spectroscopic Masses

Uniform solar-metallicity mass-luminosity relations (MLRs) overestimate masses of metal-poor high-$|Z|$ stars, inflating $v_c = \sqrt{GM_{\rm tot}/s}$ and suppressing $\tilde{v}$ away from the Galactic midplane. In the DR3 baseline and `strat50k` runs without spectroscopic cross-matches, masses are corrected via $M = M_{\rm solar}(M_G)\,(1 + \beta_{\rm MLR}\Delta C)$ using the color offset $\Delta C$ from the $|Z| < 100$ pc disk color-magnitude ridge (Pecaut & Mamajek 2013, updated 2022) and a non-circular external prior $\beta_{\rm MLR} = 1.5 \pm 0.5$ (kept distinct from the conformal coupling $\beta_A$). In the expanded bright DR4 sample (Steps 033 and 035), cross-matching `gaiadr4.ap_rvs` yields 9,302 spectroscopically informed FLAME evolutionary mass estimates (`mass_flame_spec`) and 12,236 spectroscopic metallicities (`mh_gspspec`). This directly measures $\beta_{\rm MLR} = 0.484 \pm 0.009$ ($r = +0.493$, $p < 10^{-300}$) and enables our primary kinematic validation to use `mass_flame_spec` directly, removing the empirical color-magnitude MLR prior while relying on DR4's stellar-evolution FLAME pipeline (which combines GSP-Spec atmospheric parameters with $G$-band photometry, GSP-Phot extinction $A_G$, and parallax; these remain stellar-evolution-model-dependent estimates rather than dynamical masses). Step 036 further cross-validates `gaiadr4.ap_xp` FLAME mass estimates (`mass_flame`) against `mass_flame_spec` across 12,526 overlapping stars (median ratio $1.0164$, MAD $0.0684$, $r = 0.8961$), extending Gaia DR4 FLAME-mass coverage to $G < 15.5$.

### 3.3 Exact 3D Perspective Subtraction, Unbiased Second-Moment Kinematics, and Forward Modeling

At wide angular separations ($\theta \sim 1'$–$5'$), systemic radial motion $v_r$ projects onto the components' distinct sky tangent planes and induces a purely geometric proper-motion difference (Shaya & Olling 2011; El-Badry et al. 2021). Step 035 eliminates this bias exactly without small-angle approximations by forming full 3D ICRS velocity vectors for each star from its proper motion, the weighted mean binary parallax $\bar\varpi$, and the weighted mean systemic DR4 radial velocity $\bar v_r$: $\mathbf{v}_{3\mathrm{D}, i} = \bar v_r\hat{r}_i + v_{\alpha^*,i}\hat{e}_{\alpha^*,i} + v_{\delta,i}\hat{e}_{\delta,i}$, then projecting $\Delta\mathbf{v}_{3\mathrm{D}} = \mathbf{v}_{3\mathrm{D},2} - \mathbf{v}_{3\mathrm{D},1}$ onto the midpoint sky basis $(\hat{e}_{\alpha^*,m}, \hat{e}_{\delta,m})$. The resulting perspective-corrected sky-plane velocity is decomposed into radial ($v_{\rm rad}$, along separation $\hat{s}$) and tangential ($v_{\rm tan}$, perpendicular $\hat{s}_\perp$) components, yielding the position-velocity angle $\gamma = \arctan(|v_{\rm tan}|/|v_{\rm rad}|)$.

Full two-component Gaia DR4 proper-motion covariance matrices are propagated into the per-pair velocity noise variance $\sigma_v^2$. To avoid the downward bias of per-object positive-part noise clipping at wide separation, we use the noise-subtracted second moment $\langle \tilde{v}_{\rm obs}^2 - \sigma_v^2/v_c^2\rangle$ (which is unbiased for the variance under accurate covariance propagation) and report its square root $\tilde{v}_{\rm rms} = \sqrt{\langle \tilde{v}_{\rm obs}^2 - \sigma_v^2/v_c^2\rangle}$ alongside quantile ratios (median, q80, q90, q95); any minor finite-sample Jensen curvature in the square root is matched identically by applying the exact same estimator to every forward-simulated model. All model comparisons propagate 3D phase-mixed Keplerian orbital templates (thermal $f(e) = 2e$, superthermal $\alpha_e = 1.3$, and circular $e = 0$), exact proper-motion covariance, RV measurement noise, the $|\Delta\mathrm{RV}| < 2 v_c$ confirmation cut, and any upper velocity truncation identically through Newtonian gravity, filtered hierarchical triples, MOND plus McMillan (2017) Galactic External Field Effect (Standard, McGaugh RAR, and Simple QUMOND/AQUAL), and the vendored two-branch embedded TEP PDE operator (`data/theory/`). Correlated bin ratios and distribution quantiles are scored using exact empirical bootstrap covariance matrices ($\chi^2_{\rm cov}$, nonparametric bootstrap tail probabilities $p_{\rm boot}$ bounded by simulation resolution, $\mathrm{AIC} = \chi^2 + 2k$, and $\mathrm{BIC} = \chi^2 + k\ln N$), and cross-channel joint comparisons verify both pair-tuple and individual-star independence ($|S_1 \cap S_2| = 0$ shared stars; Step 037).

### 3.4 Time-Domain, Solar-System, and Exoplanet Pipelines

Three orthogonal Gaia DR4 channels complement the wide-binary analysis. In the time-domain channel (Steps 010–014 and 034), a 5-parameter plus quadratic-drift along-scan (AL) transit solver, cross-source coherence test, and orbital periodogram diagnostic are validated on the 12-source June 2026 DR4 epoch-astrometry prerelease fixture, while Step 034 conducts a live Gaia DR4 proper-motion census across 1,884 clean bright quasars ($G < 19.0$, $\mathrm{RUWE} < 1.2$) drawn from `gaiadr4.vari_agn` alongside an upstream selection audit of `gaiadr4.nss_acceleration_astro`. In the Solar System channel (Steps 015–016), all 276,921 fitted bodies in `gaiadr4.sso_source` are transformed to J2000 ecliptic elements and 194,141 per-transit `gaiadr4.sso_observation` residuals across all 102 outer bodies plus 650 Main-Belt and Trojan controls are detrended against apparent magnitude $G$ and fitted for quadratic secular drift $c_{\rm AL}$. In the exoplanet channel (Steps 017–018), all 9,581 unique hosts in `gaiadr4.gaia_exoplanet_candidates` are joined with `gaiadr4.nss_two_body_orbit` (4,177 astrometric orbits) and tested for Galactic-$|Z|$ goodness-of-fit dependence within matched distance and magnitude bins.

## 4. Results: Wide-Binary Screening Transition

The central prediction of TEP is a distinct kinematic transition in wide binaries at the separation where the
        source-charge suppression of the locally observable Temporal Shear continuously gives way and the
        conformal-sector gradient $\nabla \ln A(\phi)$ becomes kinematically active above the Keplerian baseline.

*Scope of Section 4:* Sections 4.1 and 4.2 summarize the frozen Gaia DR3 baseline (Paper 13, TEP-WB;
            341,315 systems) that pre-registers the phenomenological screening parameters. Sections 4.3–4.8
            present the executed Gaia DR4 wide-binary analysis (Steps 000–002 and 026–038):
            selection-function debiasing, scale-free DR4 radial-velocity confirmation, Gaia DR4 FLAME spectroscopic
            stellar masses (`mass_flame_spec` and `ap_xp.mass_flame`), exact 3D spherical
            perspective subtraction, distance-shell, hemisphere, main-sequence, and metallicity invariance
            decompositions, six-channel 66-month multiplicity and live 100–250 kAU wide-field degrouping vetoes,
            tail-immune estimator-forensics controls, conservation controls, and strictly non-overlapping 9-bin and
            15-bin 2D $(g_N \times |Z|)$ multi-model comparisons.

**Table 4.0:** Discriminating model comparison. The claim of this paper is not merely a velocity
        excess at large separation, but a specific three-feature pattern—resolved transition scale, bounded saturation
        amplitude, and environmental ordering—that must be reproduced simultaneously.

| Model | Free parameters | Fits transition? | Fits saturation? | Fits environmental ordering? | Status |
| --- | --- | --- | --- | --- | --- |
| Newtonian flat profile | low | no | no | no | rejected ($\Delta\chi^2 = +14{,}845$) |
| Constant velocity boost | low | partial | yes | no | rejected ($\Delta\chi^2 = +3{,}583$) |
| MOND (no EFE) | medium | partial | partial | weak | disfavored ($\Delta\chi^2 = +7{,}195$ to $+10{,}346$) |
| MOND + EFE | low | partial | partial | opposite sign in $\|Z\|$ | disfavored (DR3 $\Delta\chi^2 = +540$; DR4 9-bin $p = 0.0014$, $\Delta\mathrm{AIC} = +18.2$) |
| Triple contamination | high | tail only | no (median/core $\le 1.06$) | no | rejected (5-stat $\chi^2_{\rm cov} \ge 38.9$; 6-channel DR4 veto) |
| TEP screening | low (DR3-anchored) | yes | yes | yes | favored across DR3 & DR4 (DR4 $p = 0.26$–$0.86$) |

The central risk is that unresolved multiplicity, photometric mass bias, or selection effects could mimic part of
        the velocity excess. The discriminating claim of this paper is therefore not merely an excess at large
        separation, but a transition morphology and environmental ordering that must be reproduced simultaneously. Table
        4.0 frames the empirical burden: any viable alternative must match not one but three distinct features—the
        characteristic transition scale ($R_s \approx 2{,}600$ AU), the bounded saturation amplitude ($\alpha_{\rm sat}
        \approx 0.37$), and the environmental ordering (denser environments $\to$ larger $R_s$)—none of which are
        guaranteed to co-occur under generic systematic explanations.

### 4.1 The Transition Scale

Applying the methodology described above to the highly purified Gaia DR3 sample yields a clear and interpretable
        velocity profile $\tilde{v}$ with three recognizable regimes:

- The Screened Regime ($s < 500$ AU): The velocity profile is consistent with pure Keplerian expectations

            ($\langle \tilde{v} \rangle \approx 1$), deep within the screened regime.
- The Transition Regime ($s \sim 500 - 1{,}500$ AU): The profile begins a resolved, statistically significant

            upward departure from the Keplerian baseline. By fitting the profile with the canonical TEP generalized
            transition function, the analysis yields a best-fit screening scale of $R_s = 2{,}646 \pm 182$ AU, where the
            quoted uncertainty is the formal statistical fit error.
- The Large-Separation Regime ($s > 5{,}000$ AU): The velocity profile approaches a broad plateau

            approximately 35% to 40% above the inner baseline ($\tilde{v}_{out}/\tilde{v}_{in} \approx 1.35$ to $1.40$).
            This behavior is consistent with the fitted saturation amplitude $\alpha_{\rm sat} = 0.366 \pm 0.012$ and
            indicates that the anomaly remains bounded rather than diverging with separation.
The canonical fit yields $\chi^2 = 86.3$ for 17 degrees of freedom (19 bins minus 2 parameters), giving a reduced
        $\chi^2_{\nu} = 5.1$. The elevated $\chi^2_{\nu}$ reflects bin-to-bin scatter beyond the diagonal error model. A
        residual autocorrelation analysis identifies the source: the standardized residuals exhibit significant lag-1
        autocorrelation ($\rho_1 = 0.49$, $z = 2.14$, Durbin–Watson $= 0.97$), indicating that adjacent bins tend
        to deviate in the same direction—consistent with spatially correlated substructure such as moving groups
        or distance-correlated completeness variations. The Wald–Wolfowitz runs test ($p = 0.485$) does not flag
        this because it tests only the sign sequence, not the magnitude correlation.

To properly account for this correlated structure, two covariance-aware refits are performed. First, an AR(1)
        Generalized Least Squares (GLS) refit uses the covariance matrix $C_{ij} =
        f^2\,\sigma_i\,\sigma_j\,\rho_1^{|i-j|}$, where $f = \sqrt{\chi^2_{\nu}}$ inflates the diagonal to match the
        observed scatter. This yields $R_s = 2{,}692 \pm 181$ AU and $\alpha_{\rm sat} = 0.366 \pm 0.011$
        ($\chi^2_{\nu,\rm AR(1)} = 0.97$). Second, a Gaussian Process (GP) regression with a squared-exponential kernel
        in $\log_{10}(s)$ space models the covariance without imposing a rigid parametric structure. The GP marginal
        likelihood optimizes two hyperparameters: signal amplitude $\sigma_f = 0.015$ and correlation length $\ell =
        0.18$ dex. The GP-covariance refit yields $R_s = 2{,}823 \pm 229$ AU and $\alpha_{\rm sat} = 0.373 \pm 0.010$
        ($\chi^2_{\nu,\rm GP} = 1.01$), with a marginal log-likelihood improvement of 2.9 over AR(1) model. Both
        covariance models absorb the excess scatter, both preserve the model-comparison hierarchy, and neither shifts
        the parameters outside the existing systematic uncertainty budget ($\pm 609$ AU). Throughout the remainder of
        this paper, the diagonal-fit values ($R_s = 2{,}646 \pm 182$ AU, $\alpha_{\rm sat} = 0.366 \pm 0.012$) are
        reported as the primary results, with the AR(1) and GP refits serving as covariance robustness checks.

Relative to a flat Newtonian profile the fitted screening curve improves the description by $\Delta \chi^2 =
        14{,}845$, $1{,}073$, or $1{,}346$, and relative to a separation-independent constant boost by $\Delta \chi^2 =
        3{,}583$, $284$, or $451$. Under all three error models the observed signal is not merely elevated in amplitude;
        it is organized in separation in the specific way expected for a screened transition. When jackknife stability
        and transition-shape freedom are treated conservatively as systematics, the total uncertainty broadens to $\pm
        609$ AU, but the finite-separation onset remains intact.

Expanded model comparison reinforces that interpretation. Table 4.1 summarizes fit statistics for all eleven
        models considered, including four MOND variants fit directly to the same binned profile using per-bin median
        masses. Among the smooth-transition alternatives, a sigmoid is substantially worse than the canonical
        phenomenological TEP recovery profile ($\Delta\chi^2 = +131.5$), and the thin-shell exterior profile $f(s) = 1 -
        (R_s/s)\,e^{-m_{\rm bg}(s-R_s)}$ itself—the form stated in Section 2 rather than a step-like
        proxy—is rejected still more strongly ($\Delta\chi^2 = +613.0$): its sharp onset at $R_s$ followed by the
        slow geometric $(R_s/s)$ recovery cannot reproduce the observed smooth approach to the saturation plateau, and
        the fit drives $m_{\rm bg}$ to its lower bound in a failed attempt to soften the tail. Meanwhile a
        double-exponential fit—which adds a shape exponent—achieves a lower raw $\chi^2$ ($\Delta \chi^2 =
        -33.9$) and is preferred by AIC. The data therefore contain some transition-shape information beyond what the
        two-parameter canonical model captures.

The physical origin of this extra shape information is identified by a mass-convolved TEP model (Table 4.1, row
        4). The derived screening-radius law (Equation \ref{eq:screening_radius}) gives $R_s \propto M^{1/2}$; the
        sample spans a broad mass range ($M \approx 0.1$–$5.7\,M_\odot$, $\sigma_M/M \approx 0.42$), so each
        separation bin contains a distribution of screening radii rather than a single value. The mass-convolved model
        integrates over the per-bin mass distribution: $\tilde{v}(s) = 1 + \alpha_{\rm sat}\,\langle 1 -
        e^{-s/R_s(M)}\rangle_M$, with $R_s(M) = R_s^{\rm ref}\,(M/M_{\rm ref})^{1/2}$. This model has the same two free
        parameters ($\alpha_{\rm sat}$, $R_s^{\rm ref}$) as the single-scale exponential, yet it captures the bulk of
        the double-exponential's advantage ($\Delta\chi^2 = -25.9$ versus $-33.9$; 76\% of the improvement) without any
        additional free parameter. The remaining gap is consistent with environmental broadening from the $|Z|$
        distribution within the sample. The double-exponential's extra shape parameter is therefore not evidence against
        TEP; it is a phenomenological proxy for the mass-dependent screening that TEP qualitatively predicts. The
        self-screening test (Paper 13, Smawfield 2026d) independently confirms the mass dependence: $\alpha_{\rm
        sat}(M)$ follows an exponential screening form with $M_{\rm screen} = 0.46 \pm 0.04\,M_\odot$.

The canonical single-scale exponential is nonetheless retained as the primary model because it is the minimal
        function satisfying the three qualitative TEP constraints (Section 2.2) and because both the mass-convolved and
        double-exponential variants agree on the physically meaningful parameters: onset scale ($R_s^{\rm ref} \approx
        2{,}822$ and $3{,}176$ AU versus $2{,}646$ AU) and saturation amplitude ($\alpha_{\rm sat} \approx 0.377$ and
        $0.389$ versus $0.366$). The AIC-preferred models sharpen the transition but do not relocate it, and the spread
        among them is absorbed into the systematic uncertainty budget ($\pm 609$ AU total).

The overfitting diagnosis proceeds as follows. With $\chi^2_{\nu} = 5.1$ on 19 bins, the diagonal error model
        underestimates the true scatter because residual substructure introduces correlated fluctuations that a per-bin
        variance estimate does not capture. A third free parameter—the shape exponent in the
        double-exponential—has the flexibility to track those bin-to-bin fluctuations, reducing $\chi^2$ by
        fitting noise rather than signal. The clearest test of this interpretation is the inflated-error scheme: when
        bin uncertainties are scaled up by $\sqrt{\chi^2_{\nu}}$ to honestly reflect the observed scatter, the
        double-exponential's advantage collapses from $\Delta\chi^2 = -33.9$ to only $-7$ (Table 4.1, final column). The
        mass-convolved TEP, which has no extra free parameter, retains $\Delta\chi^2 = -5$ under the same
        inflation—confirming that its improvement reflects real mass-dependent broadening rather than
        noise-fitting. Once the error budget is corrected, the extra shape parameter of the double-exponential buys
        little leverage on the physically meaningful scale beyond what the mass-convolved model already provides. The
        canonical two-parameter model is therefore the appropriate primary description: it captures the transition
        without absorbing sample-specific scatter into a nuisance shape parameter.

The MOND comparison is particularly informative. In the simplest treatment, the $\nu$-function (Famaey &
        Binney 2005; Milgrom 1983) with per-bin median masses and a single free parameter $a_0$ recovers a
        characteristic acceleration scale of the right order, confirming that the MOND transition scale is present in
        the data. However, without the External Field Effect (EFE) both variants are catastrophically rejected because
        the $\nu$-function predicts $\tilde{v} \propto s^{1/2}$ in the deep-MOND regime while the data saturate.

Incorporating the EFE via the angle-averaged QUMOND prescription (Milgrom 2010; Famaey & McGaugh 2012)
        substantially improves the MOND fits by introducing saturation at large separations. With $g_e$ fixed at the
        solar-neighborhood value the simple $\nu$-function drops to $\chi^2 = 1{,}625$ ($\Delta\chi^2 = +1{,}539$ versus
        TEP). Even with $g_e$ treated as a second free parameter, the best MOND+EFE fit (simple $\nu$) gives $\chi^2 =
        627$ ($\Delta\chi^2 = +540$ versus TEP). The failure remains threefold: the preferred acceleration scale is
        driven far away from the canonical value, the transition shape is too steep, and the EFE-limited plateau
        undershoots the observed saturation.

The data require a finite, saturating transition whose shape and amplitude match the TEP screening family. The
        spread among saturating transition models—including the mass-convolved TEP, which explains the bulk of the
        double-exponential's advantage as a physical mass-broadening effect—is absorbed into the systematic
        uncertainty budget rather than interpreted as evidence against screening itself.

Because $\chi^2_{\nu} = 5.1$ indicates that the diagonal error model underestimates the true scatter, a
        conservative robustness check inflates each bin uncertainty by a factor of $\sqrt{\chi^2_{\nu}}$, which forces
        $\chi^2_{\nu} = 1$ for the TEP fit by construction. Under this inflated-error scheme every $\Delta\chi^2$ in
        Table 4.1 scales down by the same factor. The key comparisons remain robust, confirming that the
        model-comparison hierarchy is not an artifact of the error model.

**Table 4.1:** Model comparison summary for the 19-bin velocity profile. $k$ is the number of free
        parameters; AIC $= \chi^2 + 2k$. The mass-convolved TEP model integrates over the per-bin mass distribution with
        $R_s(M) \propto M^{1/2}$ (Equation \ref{eq:screening_radius}), using the same two free parameters as the
        single-scale exponential. The final column reports $\Delta\chi^2$ under inflated bin errors ($\sigma \to
        \sigma\sqrt{\chi^2_\nu}$, forcing $\chi^2_\nu = 1$ for the TEP fit), providing a conservative lower bound on all
        model-comparison significances. MOND fits use per-bin median masses; EFE rows use the angle-averaged QUMOND
        prescription.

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

Supplemental controls show that this transition is not confined to a single demographic slice. When the sample is
        split by mass ratio and by primary mass, all four half-samples continue to prefer a finite screening transition
        over a constant boost, with $\Delta \chi^2$ values ranging from $1{,}033$ to $2{,}234$. The saturation amplitude
        $\alpha_{\rm sat}$ varies systematically with primary mass: the high-primary-mass half yields $\alpha_{\rm sat}
        = 0.237$, the low-primary-mass half $\alpha_{\rm sat} = 0.509$. This monotonic progression—weaker
        self-screening in lower-mass binaries revealing a larger fraction of the unsuppressed conformal-sector
        response—is qualitatively consistent with the independently measured compact-object conformal response
        hierarchy from the millisecond-pulsar spin-down analysis (screened full response $\tilde\kappa_{\rm MSP} \sim
        2.9 \times 10^4$, Paper 10, Smawfield 2026a; the unsuppressed geometric factor $\sim 10^6$ is the
        dense-environment upper bound). A stricter radial-velocity consistency subset (6,117 systems
        with measured component radial velocities, small formal errors, and mutual consistency) yields $R_s = 7{,}709
        \pm 3{,}222$ AU and $\Delta \chi^2 = 33.6$ relative to a constant boost. The central $R_s$ is $\sim 3\times$ the
        full-sample value, but the dramatic reduction in sample size leaves the fit poorly constrained: the full-sample
        $R_s = 2{,}646$ AU lies within the $2\sigma$ interval ($1.6\sigma$). Even in this small subset the data still
        prefer a finite screening transition, preserving the qualitative morphology of the signal.

Direct null controls reinforce the same conclusion. After scrambling the observed $\tilde{v}$ values
        globally—and again within distance quartiles to preserve large-scale distance structure—none of
        $10{,}000$ valid realizations reproduced the observed improvement of the screening profile over a flat Newtonian
        or constant-boost description ($p = 1.0 \times 10^{-4}$ and $p = 1.0 \times 10^{-4}$, respectively). The
        resolved transition is therefore difficult to attribute to trivial label assignment or bulk distance mixing.

**Table 4.2:** Bin-level velocity profile data. $s$ is the geometric-mean projected separation; $N$
        the number of systems; $\tilde{v}$ the normalized median velocity ratio; $\sigma$ the parametric-resampling
        uncertainty of the normalized median; $\tilde{v}_{\rm model}$ the canonical TEP fit value. All 19 bins are
        logarithmically spaced between 50 and 30,000 AU.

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

### 4.2 DR3 Forward-Model Check of the Derived Operator

A stronger test than profile fitting asks whether the operator derived in Section 2.1—rather than a
        phenomenological transition family—reproduces the observed profile when propagated through the full
        forward model. The catalog-level forward model deprojects each of the 341,315 binaries' projected separation,
        assigns the per-binary shell radius from the derived law $r_* = \sqrt{GM/g_t}$ (with lognormal scatter), carries
        the Galactic ambient floor $S_{\rm env}$ (with environmental scatter), and includes unresolved-triple
        contamination with the vector-addition kinematics of Paper 13 (Smawfield 2026d). The binned median prediction is
        then compared against the 19-bin measurement for two classes of candidate transition profile: the
        phenomenological power-law family $[1+(R_s/s)^k]^{-1}$ over $k = 0.8\ldots4$ and the exact flux-conserving
        profile $y(s)$ of the resolved operator (the implicit solution of $y[1+y^2(r_*/s)^4]=1$).

The result is direct support for the derived transition law. The exact $y(s)$ profile—the comparable-mass
        saturated-ambient regime of the nested operator, $\mathcal R = S_{\rm env}^2\,y \sim s^{4/3}$—achieves
        $\chi^2_{\rm red} \approx 8.4$ under the full forward model, substantially better than the steep hierarchical
        form ($k = 4$: $\chi^2_{\rm red} = 18.3$) and the steeper power laws ($k = 2.5, 3$: $15.3, 16.3$), and
        comparable to the best unconstrained interpolation in the family ($k = 1.3$: $\chi^2_{\rm red} = 3.9$), whose
        fitted slope is itself the effective exponent of the derived profile through the transition region. The
        ambient-floor parameter is simultaneously recovered at $S_{\rm env} \approx 0.45$, matching the squared Galactic
        vertex factor $q_{\rm GAL}^2 \approx 0.43$ implied by the plateau amplitude (Section 2.1): the forward model
        independently returns the plateau's derived value rather than requiring it as input. The resolved operator
        therefore passes the catalog-level test on both axes it predicts—the $s^{4/3}$ transition steepness and
        the ambient-floor-limited saturation—while the residuals against the ideal power law reflect the forward
        model's simplified ambient-scatter prescription rather than a failure of the profile itself.

### 4.3 Gaia DR4 Stratified Validation, Radial-Velocity Confirmation, and Zero-Parameter Embedded-Operator Test

To test the TEP screening transition directly on 66-month Gaia DR4 astrometry and radial velocities without
        kinematic selection bias from proper-motion-based chance-alignment thresholds, we construct an
        inverse-probability-weighted stratified validation sample of 49,994 wide-angle DR3 parent candidates re-measured
        in Gaia DR4 (Step 000). A 1,000-pair identity audit against `gaiadr4.dr3_neighbourhood` confirms
        99.09% unchanged source identifiers and a median positional offset of 0.041 mas, while an
        `all_source_astrometry` fallback repairs 2,659 of 2,662 missing-astrometry rows. Applying strict DR4
        quality cuts (single-star astrometric reliability, positional continuity $< 20$ mas, parallax $\mathrm{S/N}
        > 20$, $\mathrm{RUWE} < 1.2$, `ipd_frac_multi_peak` $\le 2\%$, photometric completeness, and
        $50 < s < 50{,}000$ AU) yields 42,142 pure systems, of which 37,523 satisfy the velocity-noise budget
        $\sigma_v / v_c \le 0.5$ and 19,997 possess finite two-component DR4 radial velocities.

Selection-function and estimator audits (Steps 026–027) isolate two biases that suppress apparent amplitudes in
        naive strict-cut median analyses. First, imposing a hard $R_{\rm chance\_align} < 0.01$ cut preferentially
        removes genuine wide binaries whose enhanced relative proper motion inflates their nominal chance-alignment
        score: on the debiased median estimator, the saturation amplitude rises from $\alpha = 0.111 \pm 0.010$ ($R_s =
        3{,}641 \pm 1{,}037$ AU) under the hard cut to $\alpha = 0.266 \pm 0.024$ ($R_s = 10{,}954 \pm 1{,}940$ AU,
        $\Delta\chi^2 = 157.9$ versus constant boost) under posterior inverse-probability weighting. Second, per-object
        positive-part noise clipping biases the median downward at wide separation; switching to the unbiased
        noise-corrected second-moment estimator $\sqrt{\langle \tilde{v}_{\rm obs}^2 - \sigma_v^2/v_c^2\rangle}$ (Step
        027) recovers $\alpha = 0.510 \pm 0.020$ and $R_s = 7{,}434 \pm 639$ AU ($\chi^2 = 12.2$ across 16 bins,
        $\Delta\chi^2 = 575.2$ versus constant boost) under posterior weighting.

Step 028 breaks proper-motion selection circularity by confirming physical binarity solely through Gaia DR4
        radial velocities and parallaxes. Under the primary scale-free confirmation scheme ($|\Delta\mathrm{RV}| < 2
        v_c$, $\sigma(\Delta\mathrm{RV}) < 1\,\mathrm{km\,s^{-1}}$, $|\Delta\mathrm{RV}|/\sigma < 2$,
        $|\Delta\pi|/\sigma_\pi < 3$), 746 pairs are confirmed (68 inner $s < 1$ kAU, 234 intermediate $3$–$10$
        kAU, and 336 outer $s > 10$ kAU). A 200-repeat local sky-shuffle null control (pairing each primary with a
        secondary RV drawn from the 101 nearest sky neighbours at mean angular separation $5.2^\circ$) yields a
        false-pass rate of $0.025\%$ in the outer regime versus $2.79\%$ observed, bounding physical purity at $\ge
        99.1\%$ overall and $\ge 98.8\%$ in the intermediate-$R_{\rm chance\_align}$ class ($0.01 \le R_{\rm
        chance\_align} < 0.2$). Within the 336 RV-confirmed outer binaries, intermediate-$R$ systems ($n = 58$)
        exhibit a noise-corrected RMS of $1.097$ versus $0.814$ for low-$R$ systems ($n = 275$), a separation-stratified
        contrast of $+0.344$ ($p < 0.0005$; median contrast $+0.182$, $p = 0.0075$). This provides direct empirical
        evidence that hard $R_{\rm chance\_align} < 0.01$ cuts discard genuine, RV-confirmed, high-velocity wide
        binaries.

Across the full 746-system RV-confirmed sample, design-weighted outer-to-inner ratios rise coherently across
        every quantile: median $1.186$ ($p(\le 1) = 0.049$), 80th percentile $1.111$ ($p = 0.078$), 90th percentile
        $1.268$ (95% CI $[1.054, 1.467]$, $p = 0.0055$), 95th percentile $1.304$ ($p < 0.0005$), and noise-corrected
        RMS $1.255$ (95% CI $[1.109, 1.441]$, $p = 0.0005$). Targeted purity controls confirm that neither photometric
        variability nor mild astrometric or spectroscopic excess noise drives this boost: excluding all flagged
        photometric variables raises the RMS ratio to $1.344$ ($n_{\rm in}=33$, $n_{\rm out}=185$, $p = 0.0010$),
        restricting to $\mathrm{RUWE} < 1.1$ yields $1.209$ ($p = 0.0040$), restricting to RV renormalised
        goodness-of-fit $< 2.0$ yields $1.227$ ($p = 0.0020$), and imposing all three cuts simultaneously (the
        ultra-clean subset, $n_{\rm in}=23$, $n_{\rm out}=156$) yields $1.257$ ($p = 0.0140$).

Steps 030 and 031 propagate full 3D Keplerian orbital templates, the exact two-component Gaia DR4 proper-motion
        covariance matrix, radial-velocity measurement noise, the scale-free $|\Delta\mathrm{RV}| < 2 v_c$
        confirmation cut, and inverse-probability design weights forward through the entire measurement chain. To
        account for correlations among the five summary ratios (median, q80, q90, q95, and noise-corrected RMS), we
        evaluate each forward model using the full $5 \times 5$ empirical bootstrap covariance matrix (condition number
        $99.0$) via the exact 5-dof Mahalanobis $\chi^2_{\rm cov}$ and its nonparametric bootstrap tail probability
        $p_{\rm boot}$ (Table 4.3).

**Table 4.3:** Selection-aware Gaia DR4 RV-confirmed forward-model comparison (Steps 030–031). All
        models propagate exact 3D projection, two-component proper-motion covariance, RV noise, and the
        $|\Delta\mathrm{RV}| < 2 v_c$ selection cut. $\chi^2_{\rm cov}$ is the exact 5-dof Mahalanobis statistic
        using the $5 \times 5$ empirical bootstrap covariance matrix across median, q80, q90, q95, and noise-corrected
        RMS; $p_{\rm cov}$ is the analytic $\chi^2_5$ survival probability and $p_{\rm boot}$ the nonparametric
        bootstrap Mahalanobis tail probability.

| Forward Model (Thermal Orbits) | Free Params | Median Ratio | q90 Ratio | RMS Ratio | $\chi^2_{\rm ind}$ | $\chi^2_{\rm cov}$ (5 dof) | $p_{\rm cov}$ | $p_{\rm boot}$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DR4 RV-confirmed observed ($n_{\rm in}=68, n_{\rm out}=336$) | — | 1.186 | 1.268 | 1.255 | — | — | — | — |
| Newtonian control (Step 031 thermal) | 0 | 0.986 | 0.986 | 0.986 | 26.36 | 25.07 | $1.35 \times 10^{-4}$ | 0.0030 |
| Newtonian envelope (7 eccentricity laws, max) | 1 | 1.066 | 1.008 | 1.025 | — | — | — | — |
| Newtonian + 10% triples (filtered, 1.6% outer surv.) | 1 | 0.985 | 1.001 | 2.478 | — | 3,077.4 | $<10^{-16}$ | $<0.0005$ |
| Newtonian + 20% triples (filtered, 3.5% outer surv.) | 1 | 0.995 | 1.006 | 3.474 | — | 8,963.8 | $<10^{-16}$ | $<0.0005$ |
| Newtonian + 35% triples (filtered, 7.1% outer surv.) | 1 | 1.018 | 1.066 | 3.761 | — | 9,231.3 | $<10^{-16}$ | $<0.0005$ |
| Canonical TEP embedded operator ($u_0 = 0.1629$) | 0 | 1.237 | 1.239 | 1.235 | 1.41 | 5.33 | 0.377 | 0.368 |
| TEP embedded + environmental $u_0(\|Z\|)$ ($p = 0.5$) | 0 | 1.245 | 1.244 | 1.248 | 1.38 | — | — | — |
| TEP phenomenological ($\alpha = 0.371$, $R_s = 7$ kAU) | 2 | 1.275 | 1.281 | 1.282 | 2.19 | 3.68 | 0.596 | 0.549 |

Three conclusions follow directly from Table 4.3. First, Newtonian gravity cannot reproduce the observed
        outer/inner boost through RV confirmation selection, eccentricity variation (circular through $e = 0.95$), or
        proper-motion error underestimation (even at $2\times$ noise inflation, the Newtonian RMS ratio remains
        $1.004$): the thermal Newtonian null is rejected at $\chi^2_{\rm cov} = 25.07$ ($p_{\rm cov} = 1.35 \times
        10^{-4}$, $p_{\rm boot} = 0.0030$). Second, hierarchical-triple contamination produces a sharply incompatible
        velocity morphology under the RV confirmation cut: tight spectroscopic triples are rejected by
        $|\Delta\mathrm{RV}| < 2 v_c$, while the small fraction of face-on inner companions that slip past the RV and
        astrometric filters ($1.6\%$–$7.1\%$ of outer pairs) inject extreme tangential outliers that drive the RMS ratio
        to $2.48$–$3.76$ while leaving the median ($0.985$–$1.018$) and 90th percentile ($1.001$–$1.066$) near unity
        ($\chi^2_{\rm cov} = 3{,}077$–$9{,}231$). Third, the zero-free-parameter canonical TEP two-branch embedded
        operator ($y = \frac{2}{3}y_\perp + \frac{1}{3}y_\parallel$ evaluated per component mass scale $r_*(M_i)$ at the
        fixed Solar-circle ambient scalar shear $u_0 = 0.1629$, using frozen PDE response tables) predicts a coherent
        multiplicative shift across every quantile (median $1.237$, q90 $1.239$, RMS $1.235$), improving the exact 5-dof
        Mahalanobis fit by $\Delta\chi^2_{\rm cov} = -19.74$ relative to Newtonian gravity ($\chi^2_{\rm cov} = 5.33$,
        $p_{\rm cov} = 0.377$, $p_{\rm boot} = 0.368$) and locating the minimum of the independent-statistic $u_0$ scan
        at $u_0 = 0.1629$.

Finally, Steps 029 and 032 test environmental screening in the DR4 stratified sample using a model-independent
        difference-in-differences estimator across 6,864 mass-matched systems ($0.8$–$2.2\,M_\odot$, $\sigma_v/v_c <
        0.10$, comparing $|Z| < 100$ pc against $|Z| > 150$ pc relative to each environment's $0.5$–$1$ kAU
        baseline). High-$|Z|$ binaries exhibit an earlier RMS rise, with a mean 1–8 kAU differential increment of
        $+0.076$ (95% CI $[+0.006, +0.145]$, $p = 0.0166$) and a $5\%$ increment crossing at $1{,}032$ AU (high-$|Z|$;
        versus $2{,}689$ AU low-$|Z|$; ordering preserved in $98.1\%$ of bootstrap draws). Diagnostic decomposition
        shows that the raw 1–2 kAU second-moment jump ($+0.112$) is partly amplified by a distance-dependent growth of
        extreme $\tilde{v} > 1.5$ outliers across noise shells and small baseline-bin counts ($n = 101$–$219$),
        explaining why tighter $\sigma_v/v_c < 0.05$ cuts suppress the raw difference-in-differences signal.
        Restricting to an equal-distance window ($200$–$450$ pc, $n_{\rm low} = 1{,}753$, $n_{\rm high} = 1{,}558$)
        preserves both the all-velocity difference-in-differences excess ($+0.075$, $p = 0.041$) and a clean bound-core
        ($\tilde{v} < 1.5$) excess in the 4–16 kAU transition regime ($+0.031$). Propagating the canonical embedded
        operator through the exact mass and $|Z|$ mixture (Step 032) confirms that Newtonian gravity ($0.000$, $\chi^2 =
        7.19$) and constant-$u_0$ embedded models ($-0.0015$, $\chi^2 = 7.49$) fail in the responsive 2–16 kAU window
        (observed $+0.065$), whereas density-scaled ambient shear $u_0(|Z|) = u_{\rm mid}[\rho_b(|Z|)/\rho_b(47\text{
        pc})]^p$ predicts $+0.038$ ($p = 0.5$, $\chi^2 = 1.33$, $z = -1.09$) to $+0.044$ ($p = 2/3$, $\chi^2 = 1.03$, $z
        = -0.87$), achieving quantitative agreement with the observed environmental differential.

### 4.4 Expanded Bright RV-Confirmed Validation, Gaia DR4 Spectroscopic Masses, and Direct RV Environmental Test

To eliminate small-sample uncertainty in the RV-confirmed inner baseline ($n_{\rm in} = 68$ in the 50k stratified
        sample) and replace the external photometric mass-luminosity prior with direct Gaia DR4 RVS spectroscopy, Step
        033 ingests all 6,041 bright inner pairs ($s < 1$ kAU, both $G < 13.5$), all 10,376 bright outer pairs ($s
        \ge 10$ kAU, both $G < 15.0$), and 6,000 intermediate pairs ($1$–$10$ kAU, both $G < 13.5$) from the
        358,370-pair parent catalog, joining `gaiadr4.gaia_source` directly with `gaiadr4.ap_rvs`
        (calibrated spectroscopic metallicities and FLAME spectroscopic masses) and
        `gaiadr4.nss_acceleration_astro` (66-month epoch-astrometry acceleration solutions). This yields
        44,333 unique Gaia DR4 stars and 21,924 complete pairs (16,352 clean noise-budgeted pairs; 16,051 with finite
        two-component DR4 RVs).

Direct spectroscopic calibration across 9,302 clean main-sequence stars with Gaia DR4
        `mass_flame_spec` (and 12,236 stars with `mh_gspspec`) yields an empirical color-mass
        slope $\beta_{\rm MLR} = 0.484 \pm 0.009$ ($r = +0.493$, $p < 10^{-300}$), replacing the literature prior
        completely. Scale-free RV confirmation ($|\Delta\mathrm{RV}| < 2 v_c$, $\sigma(\Delta\mathrm{RV}) <
        1\,\mathrm{km\,s^{-1}}$, $|\Delta\pi|/\sigma_\pi < 3$) confirms 3,633 physical wide binaries ($n_{\rm in} =
        1{,}271$, $n_{\rm out} = 672$; local sky-shuffle control rate $0.258\%$ versus $7.46\%$ observed, purity $\ge
        96.5\%$). Every one of the five outer-to-inner ratio statistics individually clears unity: median $1.102$ (95%
        CI $[1.024, 1.178]$, $p = 0.0045$), q80 $1.093$ ($[1.037, 1.157]$, $p < 0.0005$), q90 $1.132$ ($[1.055,
        1.206]$, $p = 0.0005$), q95 $1.235$ ($[1.144, 1.349]$, $p < 0.0005$), and noise-corrected RMS $1.145$
        ($[1.090, 1.204]$, $p < 0.0005$). Excluding every binary with a 66-month `nss_acceleration_astro`
        companion solution yields RMS ratio $1.150$ ($n_{\rm in}=1{,}244$, $n_{\rm out}=670$, $p < 0.0005$), and
        combining non-variable, no-acceleration, $\mathrm{RUWE} < 1.1$, and RV-GOF $< 2.0$ cuts simultaneously
        yields $1.156$ ($n_{\rm in}=427$, $n_{\rm out}=305$, $p < 0.0005$).

Computing orbital velocities directly from Gaia DR4 FLAME spectroscopic stellar masses
        (`mass_flame_spec`, $n_{\rm in} = 829$, $n_{\rm out} = 395$, removing the empirical color-magnitude
        MLR prior while retaining DR4's evolutionary FLAME+GSP-Spec pipeline) corrects a mild photometric mass
        overestimate in distant bright turnoff/subgiant outer stars and raises the observed outer-to-inner ratios to
        median $1.137$, q80 $1.111$, q90 $1.166$, q95 $1.290$, and RMS $1.184$ ($p < 0.0005$; Table 4.4). Note that
        the difference between the DR3 headline linear median excess ($\tilde{v}_{\rm sat} = 1 + \alpha_{\rm sat} =
        1.366$, normalized over $50$–$270$ AU with photometric MLR and no RV cut) and this bright DR4 RV-confirmed
        `mass_flame_spec` RMS ratio ($1.184$ raw; $1.176$ after 3D perspective subtraction, normalized over
        $s < 1$ kAU) reflects three physical and methodological differences: the broader inner normalization window
        ($s < 1$ kAU versus $50$–$270$ AU, which Paper 13 showed lowers the apparent ratio from $1.37$ to $\sim
        1.24$), the higher stellar mass of the bright RVS-selected sample ($M_{\rm spec} \approx 2.1\,M_\odot$ versus
        $1.2\,M_\odot$ in DR3, shifting $r_*(M) \propto M^{1/2}$ outward by $\sim 32\%$), and the removal of unbound
        flybys and photometric mass biases. In exact $5 \times 5$ covariance Mahalanobis testing, Newtonian gravity is
        disfavored at $\chi^2_{\rm cov} = 35.36$ ($p_{\rm cov} = 1.27 \times 10^{-6}$, $p_{\rm boot} < 0.0005$) and
        hierarchical triples at $\chi^2_{\rm cov} = 19{,}011.8$, while the embedded TEP operator improves the fit by
        $\Delta\chi^2_{\rm cov} = -19.13$ at the fixed Solar-circle benchmark $u_0 = 0.1629$ ($\chi^2_{\rm cov} =
        16.23$) and by $\Delta\chi^2_{\rm cov} = -22.30$ at $u_0 = 0.20$ ($\chi^2_{\rm cov} = 13.06$, predicting RMS
        $1.197$ versus $1.184$ observed). Testing the upward quantile tilt from median ($1.137$) to q95 ($1.290$) with a
        symmetric Hwang et al. (2022) eccentricity gradient (inner thermal $f(e) = 2e$ transitioning to outer
        superthermal $f(e) = 3e^2$) worsens Newtonian gravity to $\chi^2_{\rm cov} = 42.10$ ($p_{\rm cov} = 5.63 \times
        10^{-8}$) while improving both midplane TEP ($\chi^2_{\rm cov} = 12.34$, $p_{\rm boot} = 0.034$,
        $\Delta\chi^2_{\rm cov} = -29.76$ versus Newton) and per-system density-scaled TEP $u_0(|Z|)$ ($\chi^2_{\rm cov}
        = 12.95$, $p_{\rm boot} = 0.029$). Within the RV-confirmed sample itself, lower-mass binaries ($M_{\rm tot} <
        2.0\,M_\odot$) exhibit a larger RMS ratio ($1.178$) than higher-mass binaries ($M_{\rm tot} \ge 2.0\,M_\odot$,
        $1.093$), and restricting to $d < 350$ pc yields a high-$|Z|$ minus low-$|Z|$ RMS excess of $+0.038$ in the
        $1$–$10$ kAU transition window ($n_{\rm low} = 720$, $n_{\rm high} = 247$, one-sided Mann–Whitney $p =
        0.021$) and $+0.030$ at $s \ge 10$ kAU ($n_{\rm low} = 258$, $n_{\rm high} = 97$).

**Table 4.4:** Expanded bright Gaia DR4 RV-confirmed validation using direct FLAME spectroscopic
        stellar masses (`mass_flame_spec`, $n_{\rm in} = 829$, $n_{\rm out} = 395$, removing the empirical
        color-magnitude MLR prior; Step 033) and exact $5 \times 5$ bootstrap covariance Mahalanobis tests, including
        symmetric Hwang et al. (2022) eccentricity-gradient controls (inner thermal $f(e) = 2e$ to outer superthermal
        $f(e) = 3e^2$).

| Model (Pure Spectroscopic-Mass Sample) | Free Params | Median Ratio | q90 Ratio | RMS Ratio | $\chi^2_{\rm cov}$ (5 dof) | $p_{\rm cov}$ | $p_{\rm boot}$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| DR4 RV-confirmed `mass_flame_spec` observed | — | 1.137 | 1.166 | 1.184 | — | — | — |
| Newtonian thermal control | 0 | 0.976 | 0.988 | 0.987 | 35.36 | $1.27 \times 10^{-6}$ | $<0.0005$ |
| Newtonian + eccentricity gradient (th $\to$ st) | 0 | 0.916 | 0.989 | 0.962 | 42.10 | $5.63 \times 10^{-8}$ | $<0.0005$ |
| Newtonian + 20% triples (filtered) | 1 | 0.983 | 1.011 | 2.971 | 19,011.8 | $<10^{-16}$ | $<0.0005$ |
| Canonical TEP embedded ($u_0 = 0.1629$) | 0 | 1.225 | 1.249 | 1.243 | 16.23 | 0.0062 | 0.0095 |
| Corpus midplane TEP embedded ($u_0 = 0.20$) | 1* | 1.180 | 1.203 | 1.197 | 13.06 | 0.0229 | 0.0285 |
| Corpus midplane TEP ($u_0 = 0.20$) + ecc. gradient | 1* | 1.116 | 1.199 | 1.174 | 12.34 | 0.0304 | 0.0340 |
| Per-system $u_0(\|Z\|)$ TEP ($p = 2/3$) + ecc. gradient | 1* | 1.147 | 1.230 | 1.202 | 12.95 | 0.0238 | 0.0290 |

*Note on $u_0$ normalization ($1^*$) and triple tail truncation:* Table 4.4 reports Step 033's exploratory $u_0 = 0.20$ scan alongside the
        fixed $u_0 = 0.1629$ benchmark before introducing the unified midplane normalization $u_{\rm mid} = 0.35$
        (counted explicitly as $k = 1$ with DR3-fixed $p = 1/2$, or $k = 2$ with $p = 2/3$) in Tables 4.6 and 4.8 below.
        The filtered 20% triple RMS ratio of $2.971$ in Table 4.4 reflects Step 033's untruncated RV-confirmed
        distribution (where a small surviving tail of face-on short-period inner companions reaches $\tilde{v} \gg 5$),
        whereas Tables 4.6 and 4.8 enforce the same $\tilde{v} < 5.0$ upper truncation applied to the observed samples
        (yielding $1.095$–$1.107$ while leaving the median and $\tilde{v} < 1.5$ bound core below unity).

### 4.5 Multi-Model Acceleration-Domain Validation, 3D Perspective Correction, Distance-Shell Decomposition, and
        Conservation Controls

To evaluate geometric projection effects, distance-shell structure, orbital conservation laws, full DR4
        multiplicity vetoes, and competing gravity models on a uniform spectroscopic-mass baseline, Step 035 analyzes
        the complete RV-confirmed Gaia DR4 `mass_flame_spec` sample ($N = 2{,}798$ binaries spanning $100$ AU
        to $45{,}000$ AU: $1{,}239$ inner $< 1$ kAU, $1{,}164$ intermediate $1$–$10$ kAU, and $395$ outer $\ge 10$
        kAU). Exact 3D ICRS spherical-geometry perspective subtraction using each binary's weighted mean parallax and
        systemic Gaia DR4 radial velocity reduces the raw outer-to-inner RMS ratio slightly from $1.203$ to $1.176$ (95%
        CI $[1.104, 1.252]$, $p < 0.0003$; median ratio $1.118$).

Before fitting any physical gravity model, Table 4.5 presents the model-independent empirical decomposition
        across distance shells, conservation laws, angular geometry, full DR4 non-single-star vetoes, and velocity
        truncation. Splitting explicitly by heliocentric distance clarifies where the excess arises: inside the local
        midplane shell ($d < 200$ pc, median $d = 111$ vs $140$ pc, $|Z| = 48$ vs $57$ pc, $n_{\rm in} = 1{,}011$,
        $n_{\rm out} = 129$), the outer-to-inner RMS ratio is $1.115$ (95% CI $[1.022, 1.214]$, $p = 0.0070$; median
        ratio $1.128$); inside the intermediate shell ($200 \le d < 450$ pc, median $d = 245$ vs $295$ pc, $|Z| =
        127$ vs $135$ pc, $n_{\rm in} = 227$, $n_{\rm out} = 192$), the ratio is $1.084$ ($[0.982, 1.198]$, $p = 0.052$;
        median ratio $1.083$); across the distance-restricted overlap range ($d < 450$ pc, $n_{\rm in} =
        1{,}238$, $n_{\rm out} = 321$), the ratio is $1.113$ ($[1.047, 1.184]$, $p < 0.0003$). In the distant outer
        shell ($d \ge 450$ pc, median $d = 541$ pc, median $|Z| = 171$ pc, $n_{\rm out} = 74$, where inner $s < 1$
        kAU binaries fall below $2''$ resolution and only $n_{\rm in} = 1$ exists), outer RMS rises to $0.836$ overall
        ($0.719$ for the $n = 69$ bound-core pairs with $\tilde{v} < 1.5$), reflecting both higher vertical height
        $|Z|$ and 5 of the 7 outer pairs with $\tilde{v} \ge 1.5$. Both the full sample ($1.176$) and the strictly
        distance-matched $d < 450$ pc sample ($1.113$) are carried forward through every model test below.

Every orthogonal systematic and conservation control preserves the signal (Table 4.5). Decomposing
        perspective-corrected sky-plane velocities into radial ($\hat{s}$) and tangential ($\hat{s}_\perp$) components
        yields identical outer-to-inner ratios under exact $2 \times 2$ proper-motion covariance projection ($R_{\rm rad} = 1.177$, $p = 0.0003$; $R_{\rm tan} = 1.174$, $p =
        0.0007$; isotropy ratio $R_{\rm rad}/R_{\rm tan} = 1.003$; position-velocity angle $\gamma$ median $41.4^\circ$
        inner versus $43.0^\circ$ outer, KS $p = 0.478$), as expected for a central radial force enhancement rather than
        unbound flybys. Holding on-sky angular separation fixed in $\theta \in [20'', 80'']$ still yields a $+16.5\%$
        rise from $s < 5$ kAU ($n = 167$, RMS $0.616$) to $s \ge 10$ kAU ($n = 219$, RMS $0.717$; ratio $1.165$, $p =
        0.0037$). Removing every binary with any component listed in any of the four Gaia DR4 Non-Single-Star tables
        (`nss_acceleration_astro`, `nss_two_body_orbit`, `nss_non_linear_spectro`, and
        partner-matched third-star $<4''$ `nss_resolved_pair` triples) leaves $n_{\rm in} = 1{,}125$, $n_{\rm out} = 373$ and yields RMS ratio $1.178$
        ($[1.106, 1.259]$, $p < 0.0003$; and $1.119$, $[1.046, 1.190]$, $p = 0.0010$ inside $d < 450$ pc). Intersecting that full DR4 NSS
        veto with `ipd_frac_multi_peak` $= 0$, $\mathrm{RUWE} < 1.1$, $\mathrm{RV\text{-}GOF} < 2.0$,
        and photometric non-variability ($n_{\rm in} = 443$, $n_{\rm out} = 203$) yields $1.203$ ($[1.094, 1.318]$, $p
        < 0.0003$). Noise-completeness and inflation stress tests confirm stability: propagating parallax and systemic-RV perspective uncertainties changes the outer/inner RMS ratio by $<10^{-5}$ ($1.176 \to 1.176$), and inflating $\sigma_v$ by $1.25\times$ or $1.50\times$ shifts it only to $1.175$ and $1.174$. Restricting strictly to the low-velocity core ($\tilde{v} < 1.5$, excluding all 7 outer systems with
        $\tilde{v} \ge 1.5$) retains $1.119$ overall ($p < 0.0003$) and $1.096$ inside $d < 450$ pc ($p =
        0.0020$). Forward modeling under the exact $\tilde{v} < 1.5$ truncation confirms that Newtonian gravity
        predicts $1.002$ ($0.00\%$ of outer pairs above $1.5$), Newtonian plus 20% filtered triples predicts $0.977$
        (below unity, because triples inflate only the tail while depressing the core), and 3D-Galactic TEP predicts
        $1.176$ (with a genuine boosted escape tail above $1.5$). Splitting by spectroscopic mass ($M_{\rm spec} <
        2.0\,M_\odot$ versus $\ge 2.0\,M_\odot$) shifts the transition separation outward from $s \approx 6.5$ kAU to $s
        \approx 8.6$ kAU while collapsing both branches onto one curve in internal acceleration $g_N = G M_{\rm
        spec}/s^2$ ($\chi^2_3 = 0.96$, $p = 0.811$) centered on $g_t = 3.40 \times 10^{-10}\,\mathrm{m\,s^{-2}}$.

**Table 4.5:** Model-independent distance-shell, conservation, geometry, full DR4 NSS multiplicity,
        and bound-core controls on RV-confirmed Gaia DR4 `mass_flame_spec` wide binaries with exact 3D
        spherical perspective subtraction (Step 035).

| Control / Distance Shell | $n_{\rm in} / n_{\rm out}$ | Med. $d_{\rm in}/d_{\rm out}$ (pc) | Measured Statistic | 95% Bootstrap CI | $p$-value |
| --- | --- | --- | --- | --- | --- |
| Primary RV + `mass_flame_spec` + 3D persp. corr. | 1,239 / 395 | 126 / 263 | RMS ratio $1.176$ | $[1.104, 1.252]$ | $<0.0003$ |
| Distance shell: $d < 200$ pc (midplane $\|Z\|=48/57$ pc) | 1,011 / 129 | 111 / 140 | RMS ratio $1.115$ (med $1.128$) | $[1.022, 1.214]$ | $0.0070$ |
| Distance shell: $200 \le d < 450$ pc ($\|Z\|=127/135$ pc) | 227 / 192 | 245 / 295 | RMS ratio $1.084$ (med $1.083$) | $[0.982, 1.198]$ | $0.052$ |
| Strictly distance-matched range ($d < 450$ pc) | 1,238 / 321 | 126 / 228 | RMS ratio $1.113$ | $[1.047, 1.184]$ | $<0.0003$ |
| Distant outer shell ($d \ge 450$ pc, $\|Z\|=171$ pc) | 1 / 74 | 456 / 541 | Outer RMS $0.836$ ($0.719$ for $\tilde{v}<1.5$) | — | — |
| Full DR4 NSS veto (all 4 NSS tables, partner-matched $<4''$) | 1,125 / 373 | 125 / 265 | RMS ratio $1.178$ | $[1.106, 1.259]$ | $<0.0003$ |
| Full DR4 NSS veto inside $d < 450$ pc | 1,124 / 302 | 125 / 231 | RMS ratio $1.119$ | $[1.046, 1.190]$ | $0.0010$ |
| Strict 7-cut purity (all 4 NSS + `ipd`$=0$, $\mathrm{RUWE}<1.1$, nonvar, RV-GOF$<2$) | 443 / 203 | 136 / 296 | RMS ratio $1.203$ | $[1.094, 1.318]$ | $<0.0003$ |
| Bound-core subset only ($\tilde{v} < 1.5$; all $d$ / $d < 450$ pc) | 1,239 / 388 | 126 / 258 | RMS ratio $1.119$ ($1.096$ for $d<450$) | $[1.057, 1.181]$ | $<0.0003$ |
| Sky-plane radial vs. tangential conservation | 1,239 / 395 | 126 / 263 | $R_{\rm rad}=1.177$, $R_{\rm tan}=1.174$ ($1.003$) | $[0.903, 1.114]$ | $\gamma$ KS $0.478$ |
| Fixed angular separation ($\theta \in [20'', 80'']$; $s<5$ vs $\ge 10$ kAU) | 167 / 219 | — | RMS ratio $1.165$ | $[1.044, 1.306]$ | $0.0037$ |
| Mass-split acceleration collapse ($M < 2$ vs $\ge 2\,M_\odot$) | 1,400 / 1,398 | — | Common $g_N$ curve $\chi^2_3 = 0.96$ | $s_{\rm trans}: 6.5 \to 8.6$ kAU | $0.811$ (consistent) |

Next, we evaluate competing physical models consistently using one unified parameterization of the ambient
        Galactic scalar shear and explicit parameter counting ($k$, $\mathrm{AIC} = \chi^2 + 2k$). In the smoothly
        screened two-branch TEP PDE operator (`data/theory/`), the uncalibrated Paper 0/13 Solar-circle
        benchmark ($u_0 = 0.1629$, $k = 0$) reproduces the deeper `strat50k` sample (Section 4.3,
        $\chi^2_{\rm cov} = 5.33$) but overpredicts the denser, higher-mass bright midplane sample ($1.302$ versus
        $1.176$, $g_N$ $\chi^2_6 = 16.19$). Allowing a single calibrated midplane ambient normalization $u_{\rm mid} =
        0.35$ at $|Z| = 47$ pc with the Paper 13 DR3 density-scaling exponent $p = 1/2$ fixed ($u_0(|Z|) = u_{\rm
        mid}[\rho_b(|Z|)/\rho_b(47\text{ pc})]^{1/2}$, $k = 1$; or $k = 2$ if $p = 2/3$ is also counted as calibrated)
        reconciles both the midplane acceleration profile and the vertical Galactic gradient simultaneously.

To perform a strictly non-overlapping joint comparison with zero double-counting of stars, Step 035 combines
        exactly two disjoint Gaia DR4 channels: (i) Channel 1, the 6-bin baseline-normalized $g_N$ curve across all
        2,798 RV-confirmed `mass_flame_spec` binaries (scored with the full $6 \times 6$ empirical bootstrap
        covariance matrix, capturing the shared-baseline correlation, and repeated independently inside $d < 450$
        pc); and (ii) Channel 2, the 3-bin matched environmental $|Z|$ difference-in-differences profile ($2$–$4$,
        $4$–$8$, $8$–$16$ kAU) from `strat50k` after explicitly excluding all 355 `source_id`
        pairs overlapping Channel 1 ($N_{\rm disjoint} = 4{,}774$ systems, observed DiD $+0.055, +0.079, +0.088$, mean
        $+0.074$, scored with its full $3 \times 3$ empirical bootstrap covariance matrix). Table 4.6 and Figure 1
        summarize the resulting 9-bin strictly disjoint comparison alongside the 5-statistic outer/inner
        quantile-plus-RMS covariance $\chi^2_{\rm cov}$. Notice how reporting both 5-statistic quantile space and 9-bin
        joint space resolves the hierarchical-triple behavior: while 20% filtered triples can raise outer RMS slightly
        ($1.095$), they depress the outer median ($0.979$) and bound-core $\tilde{v} < 1.5$ ratio ($0.977$) below
        unity, worsening the 5-statistic covariance fit to $\chi^2_{\rm cov} = 62.1$ (nearly twice Newtonian gravity's
        $33.1$).

Separately (and without adding it into the 9-bin $\chi^2$ to avoid overlapping Channel 1), the equal-distance
        ($200$–$450$ pc) RV-confirmed `mass_flame_spec` vertical $|Z|$ diagnostic provides an opposite-sign
        test between MOND+EFE and TEP. Because the Galactic vertical force $K_z(|Z|)$ increases away from the midplane
        symmetry plane $Z = 0$, the total Galactic external field $g_{\rm ext}(|Z|) = \sqrt{g_R^2 + K_z(|Z|)^2}$ rises
        slightly between $|Z| < 100$ pc and $|Z| > 150$ pc, so MOND+EFE predicts a slightly negative vertical
        shift ($\Delta\tilde{v}_{\rm rms} = -0.004$). Conversely, local baryonic density $\rho_b(|Z|)$ drops by a factor
        of $\sim 3$, so 3D-Galactic TEP predicts a positive vertical shift ($\Delta\tilde{v}_{\rm rms} = +0.040$ for $p
        = 1/2$, $+0.044$ for $p = 2/3$). At matched distance ($294$ versus $302$ pc) with identical inner baselines
        ($0.626$ versus $0.626$) and zero $\tilde{v} \ge 1.5$ outliers, outer binaries rise from $0.600$ ($n = 78$, $|Z|
        < 100$ pc) to $0.687$ ($n = 86$, $|Z| > 150$ pc), an observed shift of $+0.086$ ($p_{\rm boot} = 0.061$).
        On the strictly non-overlapping 9-bin joint comparison (Table 4.6), the 1-parameter 3D-Galactic TEP PDE ($u_{\rm
        mid} = 0.35$, DR3 $p = 1/2$, $k = 1$) achieves $\chi^2 = 3.95$ ($8$ dof, $p = 0.862$, $\mathrm{AIC} = 5.95$),
        strongly favored over Newtonian gravity ($\chi^2 = 35.64$, $p = 4.6 \times 10^{-5}$, $\Delta\mathrm{AIC} =
        +29.7$), Newtonian plus 20% filtered triples ($\chi^2 = 18.76$, $\Delta\mathrm{AIC} = +14.8$, 5-stat $\chi^2 =
        62.1$), Solar-System-safe Standard-$\nu$ MOND+EFE ($\chi^2 = 26.85$, $p = 0.0015$, $\Delta\mathrm{AIC} =
        +20.9$), McGaugh RAR MOND+EFE ($\chi^2 = 9.78$, $\Delta\mathrm{AIC} = +3.8$, plus opposite sign on the vertical
        $|Z|$ diagnostic), and constant-$u_0$ unmodulated TEP ($\chi^2 = 8.04$, $\Delta\mathrm{AIC} = +4.1$). Inside the
        distance-restricted $d < 450$ pc subset, 3D-Galactic TEP retains $\chi^2 = 7.48$ ($p = 0.485$) versus
        $23.24$ ($p = 0.0057$) for Newton and $18.05$ ($p = 0.035$) for Standard-$\nu$ MOND+EFE.

**Table 4.6:** Strictly non-overlapping 9-bin Gaia DR4 model comparison (zero shared
        `source_id` pairs: 6-bin $g_N$ curve with full $6 \times 6$ bootstrap covariance + 3-bin disjoint
        environmental $|Z|$ DiD with full $3 \times 3$ bootstrap covariance; Step 035), together with the $d < 450$
        pc distance-matched total and 5-statistic quantile+RMS covariance fit.

| Physical Model | $k$ | $g_N$ (6 bin) | Disj. Env (3 bin) | Total $\chi^2$ | $p$-value | $\Delta\mathrm{AIC}$ | $d<450$ Total $\chi^2$ ($p$) | 5-Stat $\chi^2_{\rm cov}$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Newtonian gravity (thermal, $f(e)=2e$) | 0 | 31.19 | 4.45 | 35.64 | $4.6 \times 10^{-5}$ | $+29.7$ | 23.24 ($0.0057$) | 33.1 |
| Newtonian gravity (superthermal $\alpha_e=1.3$) | 0 | 30.95 | 4.83 | 35.78 | $4.3 \times 10^{-5}$ | $+29.8$ | 22.89 ($0.0065$) | 33.3 |
| Newtonian + 20% filtered triples | 1 | 14.05 | 4.72 | 18.76 | $0.016$ | $+14.8$ | 17.74 ($0.023$) | 62.1 |
| MOND + EFE (Standard $\nu$, Solar-System safe) | 0 | 21.90 | 4.95 | 26.85 | $0.0015$ | $+20.9$ | 18.05 ($0.035$) | 26.9 |
| MOND + EFE (McGaugh RAR $\nu$) | 0 | 4.46 | 5.32 | 9.78 | $0.369$ | $+3.8$ | 8.62 ($0.473$) | 15.2 |
| MOND + EFE (Simple $\nu$, excluded by Cassini) | 0 | 2.65 | 5.31 | 7.96 | $0.538$ | $+2.0$ | 8.75 ($0.460$) | 13.3 |
| TEP PDE (fixed Paper 0/13 Solar $u_0=0.1629$) | 0 | 16.19 | 4.92 | 21.11 | $0.012$ | $+15.2$ | 43.75 ($1.6\times 10^{-6}$) | 24.3 |
| Constant-$u_0$ TEP PDE ($u_0 = 0.35$, no $\|Z\|$) | 1 | 3.89 | 4.16 | 8.04 | $0.429$ | $+4.1$ | 8.64 ($0.374$) | 12.8 |
| 3D-Galactic TEP PDE ($u_{\rm mid}=0.35$, DR3 $p=1/2$) | 1 | 2.95 | 1.00 | 3.95 | $0.862$ | $0.0$ | 7.48 ($0.485$) | 10.9 |
| 3D-Galactic TEP PDE ($u_{\rm mid}=0.35$, $p=2/3$) | 2 | 2.79 | 1.36 | 4.15 | $0.763$ | $+2.2$ | 8.52 ($0.289$) | 10.4 |

![Multi-Model Gaia DR4 Validation](results/figures/step_035_multimodel_dr4_validation.png)

**Figure 1:** Multi-model Gaia DR4 validation on 2,798 RV-confirmed
            `mass_flame_spec` binaries with exact 3D perspective subtraction (Step 035). (a)
            Baseline-normalized acceleration-domain curve versus Newtonian ($k=0$), MOND+EFE ($k=0$), and 1-parameter
            3D-Galactic TEP PDE ($u_{\rm mid}=0.35$, DR3 $p=1/2$) predictions across four decades in $g_N$. (b)
            Mass-split acceleration collapse ($\chi^2_3 = 0.96$, $p = 0.811$) showing that low- and high-mass binaries
            transition at different physical separations ($6.5$ versus $8.6$ kAU) but the same internal acceleration
            $g_t = 3.40 \times 10^{-10}\,\mathrm{m\,s^{-2}}$. (c) Conservation, geometry, full DR4 NSS veto, and
            opposite-sign vertical $|Z|$ controls ($+0.086$ observed versus $+0.040$ TEP and $-0.004$ MOND+EFE). (d)
            Strictly non-overlapping 9-bin Gaia DR4 AIC comparison using full empirical bootstrap covariance matrices
            across zero shared systems.

### 4.6 Deep AP-XP FLAME Expansion, Five-Channel 66-Month Multiplicity Census, and Dust-Controlled Vertical $|Z|$
        Discriminator (Step 036)

Because `gaiadr4.ap_rvs` (`mass_flame_spec`) is restricted to bright stars ($G \lesssim
        14$), Step 036 extends the RV-confirmed validation across the half-billion-star `gaiadr4.ap_xp`
        (`mass_flame`, covering $\sim 5 \times 10^8$ stars) catalog under the exact single-star baseline
        astrometric purity criteria of Step 001 ($\mathrm{RUWE} < 1.2$, `ipd_frac_multi_peak` $\le 2\%$,
        parallax $\mathrm{S/N} > 20$, proper-motion $\mathrm{S/N} > 10$), simultaneously joining all 18,009 unique
        stars against five live 66-month Gaia DR4 multiplicity channels: `nss_acceleration_astro`,
        `nss_two_body_orbit`, exact partner-matched third-star `nss_resolved_pair` ($< 4''$,
        explicitly distinguishing $1{,}479$ self-confirmed close binary pairs where the resolved partner is the binary
        companion itself from $127$ genuine third-star hierarchical triples), `rvs_two_body_orbit`, and the
        spectroscopic double-lined binary fraction `fraction_double_lined` in
        `gaiadr4.all_source_rvs`. Across 12,526 overlapping stars with both catalogs,
        `ap_xp.mass_flame` agrees tightly with `ap_rvs.mass_flame_spec` (median ratio $1.0164$,
        MAD scatter $0.0684$, Pearson $r = 0.8961$), enlarging the exact 3D-perspective-corrected FLAME-mass RV binary
        sample by $+56\%$ to $N = 4{,}354$ pairs ($1{,}790$ inner $<1$ kAU, $1{,}903$ intermediate $1$–$10$ kAU,
        $661$ outer $\ge 10$ kAU).

This live multi-table join yields three empirical tests of hidden triples, vertical screening, and
        competing gravity models (Table 4.7; Figure 2). First, the empirical 66-month multiplicity incidence is lower in
        wide outer binaries than in inner binaries: combining all five Gaia DR4 non-single-star and SB2 channels flags
        $10.17\%$ ($182/1{,}790$) of inner binaries versus $8.17\%$ ($54/661$) of outer binaries ($-2.00$ percentage
        points, Fisher exact $p = 0.143$; four-channel union $9.66\%$ versus $6.81\%$, $p = 0.0306$; individually
        $2.35\%$ versus $0.30\%$ in `nss_acceleration_astro`, $7.49\%$ versus $6.35\%$ in
        `nss_two_body_orbit`, $0.50\%$ versus $1.51\%$ in partner-matched $< 4''$
        `nss_resolved_pair` third-star triples, $0.00\%$ versus $0.00\%$ in
        `rvs_two_body_orbit`, and $0.61\%$ versus $1.82\%$ in RVS SB2). Removing every pair flagged in any of
        the five channels ($N = 3{,}973$ pairs; $n_{\rm in} = 1{,}608$, $n_{\rm out} = 607$) raises the outer-to-inner
        RMS boost from $1.177$ ($[1.122, 1.236]$) to $1.185$ ($[1.127, 1.246]$, $p < 0.0003$; $1.188$ under the
        four-channel veto), with isotropic radial and tangential components ($R_{\rm rad} = 1.173$, $R_{\rm tan} =
        1.200$, $R_{\rm rad}/R_{\rm tan} = 0.978$). Using pure `ap_xp.mass_flame` masses exclusively yields
        $1.151$ ($[1.096, 1.207]$, $p < 0.0003$), imposing twelve simultaneous purity cuts yields $1.196$ ($n =
        545/283$, $[1.104, 1.291]$, $p < 0.0003$; eleven-fold $1.198$), and amputating all $\tilde{v} \ge 1.5$
        systems on top of the five-channel multiplicity veto leaves a zero-outlier bound-core boost of $1.132$ ($[1.082,
        1.185]$, $n = 1{,}607/596$, $p < 0.0003$).

Second, across the 3,973 five-channel-vetoed binaries, the outer-to-inner boost satisfies every geometric,
        evolutionary, metallicity, and distance-shell consistency check (Table 4.7): Northern Galactic hemisphere ($b
        > 0$, $n = 793/302$: $1.163$, $p = 0.0003$), Southern Galactic hemisphere ($b < 0$, $n = 815/305$:
        $1.206$, $p < 0.0003$), pure main-sequence stars excluding all subgiants and giants
        (`evolstage_flame` $< 360$ for both components, $n = 1{,}271/433$: $1.158$, $p < 0.0003$),
        spectroscopic metallicity subsamples ($[\mathrm{M/H}] \ge -0.1$ thin disk, $n = 994/384$: $1.143$, $p <
        0.0003$; $[\mathrm{M/H}] < -0.1$ thicker older disk, $n = 614/223$: $1.255$, $p < 0.0003$), and strict
        distance shells ($d < 200$ pc, $n = 1{,}213/168$: $1.135$, $p = 0.0010$; $200$–$450$ pc, $n = 393/318$:
        $1.125$, $p = 0.0017$; $d < 450$ pc, $n = 1{,}606/486$: $1.144$, $p < 0.0003$). Low- and high-mass
        branches ($n = 1{,}916$ versus $2{,}057$) collapse onto one common $g_N$ curve ($\chi^2_3 = 2.98$, $p =
        0.394$).

In the equal-distance ($200$–$450$ pc) vertical $|Z|$ test, joining `gaiadr4.ap_xp.azero_gspphot`
        isolates a subtle astrophysical bias in unfiltered photometric masses: midplane pairs ($|Z| < 100$ pc at $d
        \approx 285$ pc, $|b| \approx 10^\circ$) traverse the Galactic dust layer, where GSP-Phot $T_{\rm eff}$–$A_0$
        degeneracy biases faint `ap_xp`-only midplane masses downward relative to dust-immune RVS
        spectroscopy and dilutes $\tilde{v}$ differentials. Removing $< 4''$ third-star triples and controlling for
        midplane dust sharpens the opposite-sign vertical discriminator across every clean estimator: (i) on
        five-channel-vetoed RVS-spectroscopic outer binaries ($n_{\rm low} = 69$ at median $291$ pc versus $n_{\rm high}
        = 80$ at $302$ pc, zero $\tilde{v} \ge 1.5$ outliers, identical inner $<1$ kAU baselines $0.606$ versus
        $0.610$), outer $\tilde{v}_{\rm rms}$ rises from $0.562$ to $0.682$, a shift of $\Delta = +0.120 \pm 0.053$ (95%
        CI $[+0.013, +0.223]$, one-sided $p = 0.0147$, two-sided $p = 0.0295$), matching 3D-Galactic TEP ($+0.066$) and
        disfavoring MOND+EFE ($-0.000$, single-channel $\Delta\chi^2 = +4.04$); (ii) on the completely mass-model-free
        Kepler velocity invariant $\Delta v_{\rm pcorr}\sqrt{s / 10^4\,\mathrm{AU}}$ across dust-immune binaries
        (`ap_rvs` or $A_0 < 0.10$ mag, $n = 73$ versus $90$), physical orbital speed rises from $0.258$ to
        $0.294\,\mathrm{km\,s^{-1}}$ ($\Delta = +0.037 \pm 0.023\,\mathrm{km\,s^{-1}}$, $p_{\rm 1s} = 0.0553$) even
        though median stellar mass is higher in the midplane ($2.24$ versus $2.11\,M_\odot$); and (iii) in normalized
        velocity space, dust-immune outer binaries rise by $+0.078 \pm 0.055$ ($0.592 \to 0.670$, $p_{\rm 1s} = 0.0710$;
        3-bin profile $0.612 \pm 0.047 \to 0.676 \pm 0.051 \to 0.673 \pm 0.037$ across $<80$, $80$–$160$, $>160$
        pc) while unfiltered `ap_xp` outer binaries ($n = 126$ versus $133$) rise by $+0.066 \pm 0.042$
        ($0.635 \to 0.701$, $p_{\rm 1s} = 0.0628$, $\Delta\chi^2 = +2.97$).

Third, repeating the strictly pair-tuple-deduplicated 9-bin covariance comparison on the $+42\%$ larger
        five-channel-vetoed sample ($N = 3{,}973$ RV-confirmed FLAME binaries in Channel 1 plus $N_{\rm disjoint} =
        4{,}700$ zero-overlap environmental systems in Channel 2 after excluding all $532$ shared pair tuples; $8{,}673$
        systems total; Table 4.8) using the same explicit parameter counting as Table 4.6 ($k = 1$ for $u_{\rm mid} =
        0.35$ with DR3-fixed $p = 1/2$; $k = 2$ with $p = 2/3$) cleanly separates 3D-Galactic TEP from every competitor:
        1-parameter 3D-Galactic TEP ($u_{\rm mid} = 0.35$, DR3 $p = 1/2$, $k = 1$) achieves the lowest total $\chi^2 =
        10.03$ ($8$ dof, $p = 0.263$, $\Delta\mathrm{AIC} = 0.0$; $p = 2/3$, $k = 2$ yields $\chi^2 = 10.52$, $7$ dof,
        $p = 0.161$, $\Delta\mathrm{AIC} = +2.5$), strongly outperforming Newtonian gravity ($\chi^2 = 54.79$, $p =
        1.34 \times 10^{-8}$, $\Delta\mathrm{AIC} = +42.8$), Solar-System-safe Standard-$\nu$ MOND+EFE ($\chi^2 =
        40.22$, $p = 6.9 \times 10^{-6}$, $\Delta\mathrm{AIC} = +28.2$), Newtonian plus 20% filtered triples ($\chi^2 =
        27.20$, $p = 0.00065$, $\Delta\mathrm{AIC} = +17.2$), McGaugh RAR MOND+EFE ($\chi^2 = 17.30$, $p = 0.044$,
        $\Delta\mathrm{AIC} = +5.3$), and constant-$u_0$ unmodulated TEP ($\chi^2 = 13.19$, $p = 0.106$,
        $\Delta\mathrm{AIC} = +3.2$).

**Table 4.7:** Deep Gaia DR4 `ap_xp` FLAME-mass expansion ($N = 4{,}354$ RV-confirmed
        binaries; $3{,}973$ five-channel-vetoed), statistical consistency controls, dust-controlled vertical $|Z|$ discriminator, and
        enlarged strictly disjoint 9-bin comparison (Step 036).

| Subset / Control (Step 036) | Sample ($n_{\rm in} / n_{\rm out}$) | Measured Statistic | 95% Bootstrap CI / Note | $p$-value |
| --- | --- | --- | --- | --- |
| All deep FLAME-mass RV binaries (3D persp. corr.) | 1,790 / 661 | RMS ratio $1.177$ | $[1.122, 1.236]$ | $<0.0003$ |
| Pure `ap_xp.mass_flame` only (zero `ap_rvs`) | 1,790 / 661 | RMS ratio $1.151$ | $[1.096, 1.207]$ | $<0.0003$ |
| Veto all 5 66-month multiplicity channels (incl. $<4''$ triples) | 1,608 / 607 | RMS ratio $1.185$ | $[1.127, 1.246]$ (4-ch: $1.188$) | $<0.0003$ |
| Twelve-fold max purity (5 mult. + `ipd`$=0$ + $\mathrm{RUWE}<1.1$ + nonvar + RV-GOF$<2$) | 545 / 283 | RMS ratio $1.196$ | $[1.104, 1.291]$ (11-fold: $1.198$) | $<0.0003$ |
| Zero-outlier low-velocity core ($\tilde{v} < 1.5$, 5-channel vetoed) | 1,607 / 596 | RMS ratio $1.132$ | $[1.082, 1.185]$ | $<0.0003$ |
| Galactic hemisphere split: North ($b > 0$) / South ($b < 0$) | 793/302; 815/305 | $1.163$ / $1.206$ | $[1.080,1.256]$ / $[1.125,1.291]$ | $0.0003$ / $<0.0003$ |
| Pure main-sequence only (`evolstage_flame` $< 360$, both stars) | 1,271 / 433 | RMS ratio $1.158$ | $[1.092, 1.227]$ | $<0.0003$ |
| Spectroscopic metallicity: rich ($[\mathrm{M/H}]\ge -0.1$) / poor ($<-0.1$) | 994/384; 614/223 | $1.143$ / $1.255$ | $[1.070,1.215]$ / $[1.154,1.360]$ | $<0.0003$ / $<0.0003$ |
| Distance shells (5-ch vetoed): $d<200$ / $200$–$450$ / $d<450$ pc | 1213/168; 393/318; 1606/486 | $1.135$ / $1.125$ / $1.144$ | All shells strictly $> 1$ | $0.0010$ / $0.0017$ / $<0.0003$ |
| Equal-distance ($200$–$450$ pc) 5-ch RVS-spec vertical $\|Z\|$ step | 69 low vs 80 high $\|Z\|$ | $0.562 \to 0.682$ ($\Delta = +0.120$) | $[+0.013, +0.223]$; TEP $+0.066$ vs MOND $-0.000$ | $0.0147$ (1-sided) |
| Mass-free Kepler invariant $\Delta v\sqrt{s/10^4\,\mathrm{AU}}$ ($200$–$450$ pc) | 73 low vs 90 high $\|Z\|$ | $0.258 \to 0.294\,\mathrm{km\,s^{-1}}$ | $\Delta = +0.037 \pm 0.023\,\mathrm{km\,s^{-1}}$ ($M: 2.24\to 2.11\,M_\odot$) | $0.0553$ (1-sided) |
| Enlarged disjoint 9-bin fit ($3{,}973 + 4{,}700$ systems): TEP vs competitors | 8,673 total | TEP $\chi^2 = 10.03$ ($p=0.263$) | Newton $54.79$ ($\Delta\mathrm{AIC}=+42.8$); RAR $17.30$ ($+5.3$) | Newton $1.34\times 10^{-8}$; RAR $0.044$ |

**Table 4.8:** Enlarged strictly non-overlapping 9-bin covariance comparison on the
        five-channel-vetoed FLAME-mass sample ($N = 3{,}973$ Channel 1 + $N_{\rm disjoint} = 4{,}700$ zero-overlap
        Channel 2 environmental systems after excluding all $532$ shared pair tuples; $8{,}673$ systems total, Step
        036), using the same parameter counting ($k$, $\mathrm{AIC} = \chi^2 + 2k$) as Table 4.6.

| Model (Step 036 Disjoint 9-Bin) | $k$ | Pred. Ratio | $\chi^2_{g_N}$ (6) | $\chi^2_{\rm Env}$ (3) | $\chi^2_{\rm Total}$ (9) | $p$-value | $\Delta\mathrm{AIC}$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 3D-Galactic TEP PDE ($u_{\rm mid}=0.35$, DR3 $p=1/2$) | 1 | 1.185 | 8.40 | 1.64 | 10.03 | 0.263 | 0.0 |
| 3D-Galactic TEP PDE ($u_{\rm mid}=0.35$, $p=2/3$) | 2 | 1.201 | 9.17 | 1.35 | 10.52 | 0.161 | +2.5 |
| Constant-$u_0$ unmodulated TEP ($u_0=0.35$) | 1 | 1.154 | 7.62 | 5.56 | 13.19 | 0.106 | +3.2 |
| MOND + EFE (McGaugh RAR $\nu$) | 0 | 1.116 | 12.18 | 5.11 | 17.30 | 0.044 | +5.3 |
| Newtonian + 20% filtered triples | 1 | 1.107 | 22.22 | 4.99 | 27.20 | 0.00065 | +17.2 |
| MOND + EFE (Standard $\nu$, Solar-System safe) | 0 | 1.030 | 35.45 | 4.77 | 40.22 | $6.9 \times 10^{-6}$ | +28.2 |
| Newtonian gravity (thermal) | 0 | 1.004 | 48.96 | 5.83 | 54.79 | $1.34 \times 10^{-8}$ | +42.8 |

An explicit Gaia DR4 catalog-trap and covariance-conditioning audit on the $N = 3{,}973$ five-channel-vetoed sample confirms that no catalog-specific artifact drives either the outer boost or the vertical $|Z|$ step: zero retained binaries contain duplicate or $<0.12''$ sources, non-positive uncertainties, invalidated RVs (`rv_invalid_reason` $\neq 0$), or non-`all_source_astrometry` / non-`all_source_rvs` origins (and zero `all_source_astrometry` fallback rows from Step 000 enter `clean_binary_sample`); splitting strictly across Gaia DR4's $G_{\rm RVS}^{\rm ext} = 11$ RV-pipeline mode boundary preserves the boost on both sides ($1.155$ for epoch-median pairs $G_{\rm RVS}^{\rm ext} \le 11$, $n = 950/169$; $1.193$ for combined-CCF pairs $G_{\rm RVS}^{\rm ext} > 11$, $n = 279/173$); subtracting `tentative_parallax_bias` (median $-57.4\,\mu\mathrm{as}$) retains RMS ratio $1.167$ and dust-immune vertical step $+0.075$; filtering on Gaia DR4's `spurious_signal` metric (`astro_scanangle_sig35` $< 5$ and $< 3$) preserves the boost ($1.165$ and $1.154$) and positive vertical $|Z|$ step ($+0.047$ and $+0.057$ in RMS; $+0.079$ and $+0.100$ in median); inflating proper-motion uncertainties by $1.25\times$ or $1.50\times$ shifts the ratio only from $1.185$ to $1.184$ and $1.183$ (vertical step $+0.078$ unchanged); and both joint-fit bootstrap covariance matrices are well conditioned ($\kappa(C_{6\times 6}) = 6.76$, $\lambda_{\min} = 5.08 \times 10^{-4}$; $\kappa(C_{3\times 3}) = 6.00$, $\lambda_{\min} = 7.09 \times 10^{-4}$).

![Deep Gaia DR4 AP-XP Expansion, 5-Channel 66-Month Multiplicity Census, and Vertical |Z| Discriminator](results/figures/step_036_deep_apxp_multiplicity_and_z.png)

**Figure 2:** Deep Gaia DR4 `ap_xp` FLAME-mass expansion and partner-matched
            five-channel 66-month multiplicity audit across 4,354 RV-confirmed wide binaries (Step 036). (a)
            Cross-validation of `ap_xp.mass_flame` versus `ap_rvs.mass_flame_spec` across 12,526
            overlapping stars (median ratio $1.0164$, $r = 0.8961$). (b) Empirical 66-month multiplicity incidence
            across all five Gaia DR4 channels including partner-matched $<4''$ `nss_resolved_pair` triples
            (union $10.17\%$ inner versus $8.17\%$ outer, Fisher $p = 0.143$). (c) Outer-to-inner RMS boost under pure
            `ap_xp` masses ($1.151$), five-channel multiplicity veto ($1.185$), twelve-fold maximum purity
            ($1.196$), and zero-outlier low-velocity core ($1.132$). (d) Equal-distance ($200$–$450$ pc) five-channel-vetoed
            vertical $|Z|$ discriminator ($+0.120 \pm 0.053$, $p = 0.0147$ on RVS-spec; $+0.037 \pm
            0.023\,\mathrm{km\,s^{-1}}$ mass-free invariant; 3-bin dust-immune $0.612 \to 0.676 \to 0.673$) compared
            against 3D-Galactic TEP ($u_{\rm mid} = 0.35$, DR3 $p = 1/2$) and MOND+EFE.

### 4.7 Out-of-Sample Predictive Closure, Star-Level Independence, Hidden-Triple Completeness, and Continuous Density Discrimination (Step 037)

To convert the joint 9-bin fit into a genuine out-of-sample predictive test and close three methodological checks on independence, triple completeness, and continuous Galactic environmental dependence, Step 037 executes four targeted tests on the five-channel-vetoed FLAME sample ($N = 3{,}973$) and the independent `strat50k` sample (Table 4.9):

- Exact individual-star independence ($S_1 \cap S_2$): Auditing both pair-tuple intersections and individual stellar `source_id` sets confirms zero extra star-only overlaps in both Step 035 ($291$ pair overlaps, $291$ star overlaps across $5{,}596$ unique Channel 1 stars) and Step 036 ($450$ pair overlaps, $450$ star overlaps across $7{,}946$ unique Channel 1 stars), yielding $|S_1 \cap S_2| = 0$ shared individual stars across Channel 1 and Channel 2 in every joint 9-bin covariance comparison.
- Out-of-sample ambient shear cross-prediction ($k = 0$ on held-out populations): Calibrating the single midplane normalization exclusively on local midplane binaries ($|Z| < 100$ pc, $d < 200$ pc, $n = 1{,}025/135$, observed RMS ratio $1.128$) yields $\hat{u}_{\rm mid} = 0.315$ (with DR3-fixed $p = 1/2$). Holding $\hat{u}_{\rm mid} = 0.315$ strictly frozen ($k = 0$), 3D-Galactic TEP predicts every held-out population without further adjustment: across three strictly disjoint held-out Galactic-height strata ($|Z| < 80$ pc at $d \ge 200$ pc: predicted $1.136$ versus observed $1.144 \pm 0.084$; $80$–$160$ pc: $1.147$ versus $1.140 \pm 0.060$; $|Z| \ge 160$ pc: $1.212$ versus $1.211 \pm 0.068$), zero-parameter TEP achieves $\chi^2_3 = 0.02$ ($p = 0.999$) compared against Newtonian gravity ($\chi^2_3 = 18.15$, $p = 4.1 \times 10^{-4}$, $\Delta\chi^2 = +18.13$). The same frozen calibration predicts $1.166$ ($z = -0.96$) on the held-out $200$–$450$ pc shell ($1.125 \pm 0.043$), $1.159$ ($z = +0.88$) on held-out low-mass binaries ($1.219 \pm 0.068$), $1.168$ ($z = -1.14$) on held-out high-mass binaries ($1.115 \pm 0.046$), and transfers directly to the independent deeper `strat50k` RV-confirmed sample ($|Z| \approx 195$ pc: $u_{\rm pred} = 0.225$, predicted outer boost $1.255$ versus observed $1.255$, 95% CI $[1.109, 1.441]$).
- Hidden-triple completeness marginalization grid (30 models): Passing a 30-model hierarchical-triple grid ($f_{\rm triple} \in [0.10, 0.50]$, inner semi-major axes spanning $0.1$–$200$ AU, uniform and twin-biased mass-ratio distributions) through Gaia DR4's empirical 66-month detection completeness floors (`nss_acceleration_astro` $> 14.1\,\mu\mathrm{as\,yr^{-2}}$, `nss_two_body_orbit`, $<4''$ resolved pairs, RVS SB2, and $|\Delta\mathrm{RV}| < 2 v_c$) demonstrates that no undetected-triple configuration can reproduce the low-velocity core enhancement: across the entire 30-model parameter space, the maximum achievable $\tilde{v} < 1.5$ core ratio is only $1.018$ (versus observed $1.132 \pm 0.026$). The best-fitting marginalized triple model ($f_{\rm triple} = 0.30$, $2$–$200$ AU) yields RMS $1.165$, median $1.023$, core $1.009$, and tail $2.21\%$, and is rejected at $\chi^2_{4,\rm kin} = 29.18$ ($p = 7.2 \times 10^{-6}$) on kinematics alone and $\chi^2_{5,\rm tot} = 34.20$ ($p = 2.2 \times 10^{-6}$) when including the vertical $|Z|$ step.
- Continuous Galactic baryonic density $\rho_b(R_{\rm gc}, Z)$ versus external field $|g_{\rm ext}(R_{\rm gc}, Z)|$: Evaluating exact McMillan (2017) 3D cylindrical predictors simultaneously while controlling for $\log_{10} d$, $\log_{10} g_N$, $\log_{10} M$, and $[\mathrm{M/H}]$ (where $\log_{10}\rho_b$ and $\log_{10}|g_{\rm ext}|$ are mildly anti-correlated, $r = -0.20$ to $-0.31$) yields the TEP-predicted negative $\log_{10}\rho_b$ slope across every distance-controlled sample while $|g_{\rm ext}|$ takes the opposite positive sign: on $200$–$450$ pc RVS-spectroscopic outer binaries ($n = 181$), $\beta(\log\rho_b) = -0.0489$ ($t = -1.30$, $p_{\rm 1s} = 0.097$) versus $\beta(\log|g_{\rm ext}|) = +0.0372$ ($t = +0.90$, $p_{\rm 1s} = 0.815$); on dust-immune $200$–$450$ pc outer binaries ($n = 198$), $-0.0327$ ($t = -0.90$) versus $+0.0219$ ($t = +0.53$); and on the large `strat50k` $2$–$16$ kAU sample ($n = 5{,}135$), $-0.0125$ ($t = -0.97$) versus $+0.0089$ ($t = +0.67$). While individual continuous slopes remain modest at current sample sizes, all three distance-controlled datasets align with $\rho_b(R_{\rm gc}, Z)$ rather than $|g_{\rm ext}(R_{\rm gc}, Z)|$.

**Table 4.9:** Out-of-sample predictive transfer ($k = 0$ from local midplane calibration $\hat{u}_{\rm mid} = 0.315$), star-level independence, hidden-triple marginalization, and continuous $\rho_b$ versus $|g_{\rm ext}|$ summary (Step 037).

| Predictive Closure / Completeness Test (Step 037) | Sample ($n_{\rm in}/n_{\rm out}$) | Observed | TEP ($k=0$ OOS) | Competitor / Null | Statistic |
| --- | --- | --- | --- | --- | --- |
| Training calibration: local midplane ($\|Z\|<100$, $d<200$ pc) | 1,025 / 135 | $1.128$ | $\hat{u}_{\rm mid}=0.315$ | — | Frozen for OOS tests |
| Held-out OOS low-$\|Z\|$ ($<80$ pc, $d \ge 200$ pc) | 138 / 120 | $1.144 \pm 0.084$ | $1.136$ ($z=+0.09$) | Newton $1.012$ ($z=+1.56$) | $k=0$ prediction |
| Held-out OOS intermediate-$\|Z\|$ ($80$–$160$ pc) | 300 / 144 | $1.140 \pm 0.060$ | $1.147$ ($z=-0.12$) | Newton $1.000$ ($z=+2.34$) | $k=0$ prediction |
| Held-out OOS high-$\|Z\|$ ($\ge 160$ pc) | 145 / 208 | $1.211 \pm 0.068$ | $1.212$ ($z=-0.01$) | Newton $0.994$ ($z=+3.20$) | Disjoint 3-part. $\chi^2_3 = 0.02$ ($p=0.999$) vs Newton $18.15$ |
| Transfer to independent `strat50k` RV ($\|Z\|\approx 195$ pc) | 68 / 336 | $1.255$ $[1.109, 1.441]$ | $1.255$ ($u=0.225$) | Newton $0.986$ | Zero-parameter transfer |
| 30-model hidden-triple completeness grid (DR4 floors) | 1,608 / 607 | Core $1.132$, RMS $1.185$ | Core $1.176$, RMS $1.185$ | Max triple core $1.018$ | Best triple $\chi^2_5 = 34.20$ ($p=2.2\times 10^{-6}$) |
| Individual-star intersection ($S_1 \cap S_2$) after dedup | 7,946 Ch1 stars | 0 shared stars | — | 0 extra star-only overlaps | Exact star independence |

### 4.8 Uniform $G_{\max} < 14.5$ All-Separation Expansion, Live 100–250 kAU Wide-Field Degrouping, 15-Bin 2D $(g_N \times |Z|)$ Surface Fit, and Estimator-Forensics Controls (Step 038)

Two remaining methodological tests separate a genuine screened gravitational transition from residual wide-binary systematics and sharpen discrimination between TEP and McGaugh RAR MOND+EFE. First, Steps 033–036 enforced $G < 13.5$ for $s < 10$ kAU pairs and $G < 15.0$ for $s \ge 10$ kAU pairs, leaving intermediate $1$–$10$ kAU transition pairs sparser than the outer plateau; simultaneously, wide-binary tests require explicit wide-radius degrouping out to $100$–$250$ kAU to exclude binaries embedded in triple hierarchies, moving groups, or loose associations. Second, Boufourou (2026) demonstrated in Gaia DR3 simulations that coupling a separation-dependent eccentricity gradient $e(s)$ with undetected long-period hierarchical triples can bias full-distribution estimators unless tail-immune core estimators are evaluated directly against filtered triple-plus-eccentricity grids.

Step 038 closes both requirements directly on the live 66-month Gaia DR4 archive (Table 4.10; Figure 3). Querying all 49,381 complete parent candidate pairs satisfying a uniform $G_{\max} < 14.5$ limit across all separations $100 \le s < 45{,}000$ AU (plus outer $G_{\max} < 15.0$, 102,243 unique stars joined across eight DR4 tables including 16,542 exact `nss_resolved_pair` partner links separating 15,200 self-resolved close binary pairs from 746 true $<4''$ third-star triples) expands the RV-confirmed FLAME-mass sample to $N = 7{,}083$ binaries ($1{,}871$ inner $s < 1$ kAU, $4{,}546$ intermediate $1$–$10$ kAU, and $666$ outer $s \ge 10$ kAU). To perform boundary-free wide-field degrouping, Step 038 combines a live nested HEALPix level-9 primary-key range scan across `gaiadr4.gaia_source` (1,221,272 local field stars retrieved around all 7,083 binaries) with a 3D Cartesian KD-tree across all 716,740 parent stars, flagging any binary whose primary or secondary shares a co-moving third star ($|\Delta\varpi|/\sigma_\varpi < 3$ and sky-plane $\Delta v_\perp < 5\,\mathrm{km\,s^{-1}}$) within projected radius $100$ kAU (Channel 6) or $250$ kAU (the Solar-neighborhood Jacobi tidal radius):

- Six-channel wide-radius degrouping and uniform-$G$ consistency: Co-moving third stars within $< 100$ kAU occur in $5.18\%$ ($97/1{,}871$) of inner binaries versus $4.20\%$ ($28/666$) of outer binaries (Fisher $p = 0.349$), bringing the combined six-channel 66-month multiplicity and degrouping incidence to $14.64\%$ ($274/1{,}871$) inner versus $12.16\%$ ($81/666$) outer ($p = 0.119$). Vetoing all six channels yields $N = 6{,}240$ strictly isolated binaries ($1{,}597$ inner, $4{,}058$ intermediate, $585$ outer) and increases the outer-to-inner RMS ratio from $1.175$ (unvetoed) and $1.182$ (five-channel internal veto) to $1.190$ ($[1.129, 1.253]$, $p < 0.0003$), with an identical $1.190$ ($[1.128, 1.252]$) on the strictly magnitude-uniform $G_{\max} < 14.5$ all-separation sample. Extending degrouping out to $< 250$ kAU ($N = 5{,}870$, removing $17.00\%$ inner and $19.37\%$ outer, $p = 0.173$) preserves an outer-to-inner RMS ratio of $1.174$ ($[1.113, 1.237]$, $p < 0.0003$).
- Tail-immune core estimators and Boufourou (2026) 20-model triple-plus-eccentricity forensics: Across the $N = 6{,}240$ six-channel-degrouped sample, every tail-immune core estimator exhibits a clean weak-field boost: median ratio $1.148$ ($[1.069, 1.241]$, $p < 0.0003$), Huber M-estimator ($\delta = 1.345$) $1.145$ ($[1.086, 1.206]$, $p < 0.0003$), $25\%$–$75\%$ interquartile truncated mean $1.153$ ($[1.089, 1.224]$, $p < 0.0003$), $\tilde{v} < 1.50$ bound-core RMS $1.135$ ($[1.084, 1.185]$, $N = 6{,}212$), and strict $\tilde{v} < 1.25$ bound-core RMS $1.086$ ($[1.040, 1.132]$, $N = 6{,}113$). Evaluating a 20-model grid spanning $f_{\rm triple} \in [0\%, 50\%]$ crossed with four orbital eccentricity laws (uniform thermal, Hwang et al. 2022 thermal-to-superthermal, subthermal-to-superthermal gradient, and thermal-to-hyperthermal gradient) for long-period inner companions ($P = 6$–$1{,}000$ yr) specifically filtered through Gaia DR4's 66-month evasion window ($\dot\mu_{\rm photo} < 14.1\,\mu\mathrm{as\,yr^{-2}}$, $\theta < 0.4''$ or $\Delta G > 4$, and $|\Delta\mathrm{RV}| < 2 v_c$) confirms that eccentricity-triple coupling cannot manufacture the observed core shift: across all 20 cells, the maximum predicted Huber M-estimator ratio is $1.059$ (versus $1.145$ observed, and $\le 1.038$ whenever $e(s)$ increases outward) and the minimum 5-statistic covariance $\chi^2_{\rm cov}$ is $38.94$ ($p < 2.5 \times 10^{-7}$; Figure 3a).
- Six-channel-degrouped and 1:1 caliper-matched vertical $|Z|$ discriminator: In the equal-distance $180$–$450$ pc shell, six-channel-degrouped RVS-spectroscopic outer binaries ($s \ge 10$ kAU, $n_{\rm low} = 74$, $n_{\rm high} = 83$, median $d = 270$ versus $298$ pc, $M = 2.23$ versus $2.08\,M_\odot$) rise from $\tilde{v}_{\rm rms} = 0.565$ at $|Z| < 100$ pc to $0.684$ at $|Z| > 150$ pc ($\Delta\tilde{v}_{\rm rms} = +0.119 \pm 0.051$, $+2.34\sigma$, one-sided $p = 0.0083$, two-sided $p = 0.0165$; $+0.122 \pm 0.054$, $p_{\rm 1s} = 0.0118$ in $200$–$450$ pc; mass-free Kepler invariant $+0.038 \pm 0.023\,\mathrm{km\,s^{-1}}$, $p_{\rm 1s} = 0.0512$). Enforcing exact 1:1 greedy minimum-distance caliper matching without replacement simultaneously on $(\ln d, \ln M, \ln s)$ across $150$–$550$ pc outer binaries confirms the positive vertical step with identical covariate medians: $+0.130 \pm 0.065$ ($p_{\rm 1s} = 0.0227$) on the unclipped all-$\tilde{v}$ Huber M-estimator ($59$ matched pairs, $d = 297/300$ pc, $M = 2.19/2.15\,M_\odot$, $s = 15.5/15.9$ kAU) and $+0.114 \pm 0.056$ ($+2.03\sigma$, $p_{\rm 1s} = 0.0187$, two-sided $p = 0.0375$) on the $\tilde{v} < 1.5$ dust-immune bound core ($65$ matched pairs, $d = 297/293$ pc, $M = 2.20/2.15\,M_\odot$; $+0.125 \pm 0.064$, $p_{\rm 1s} = 0.0255$ on $58$ RVS-spectroscopic pairs; Figure 3c).
- Coupled Milky Way quadrature screening law and enlarged 10,848-system 9-bin and 15-bin 2D $(g_N \times |Z|)$ comparison: Coupling the zero-parameter Paper 0/13 Solar-circle radial kinetic flux floor ($u_{\rm kin} = 0.16291$) in quadrature with the local disk baryonic-density term yields $u_{\rm eff}(|Z|) = [u_{\rm kin}^2 + u_\rho^2\,\rho_b(|Z|)/\rho_b(0)]^{1/2}$, which reduces analytically to $u_{\rm kin} = 0.1629$ in the low-density halo ($\rho_b \to 0$) while capturing local thin-disk screening via a single parameter $u_\rho$. Cross-validating $u_\rho$ strictly out of sample between Galactic hemispheres ($\hat{u}_\rho = 0.500$ on $b > 0$ predicting $b \le 0$ at $k = 0$ with $\chi^2_6 = 6.34$, $p = 0.386$; $\hat{u}_\rho = 0.400$ on $b \le 0$ predicting $b > 0$ at $k = 0$ with $\chi^2_6 = 10.30$, $p = 0.112$; cross-validated mean $\hat{u}_\rho = 0.450$, $u_{\rm eff}(47\,\mathrm{pc}) = 0.433$) and scoring on the strictly pair-disjoint 10,848-system dataset ($6{,}240$ six-channel-degrouped Channel 1 binaries plus $4{,}608$ zero-overlap Channel 2 binaries, $696$ overlapping pairs removed, retaining honest $k = 1$ counting for all TEP variants versus $k = 0$ for MOND+EFE and thermal Newtonian) sharpens model selection decisively (Table 4.10; Figure 3b,d). Because the $4{,}546$ intermediate $G_{\max} < 14.5$ pairs tightly pin the 6-bin $g_N$ transition curve, McGaugh RAR MOND+EFE ($1.120$ predicted versus $1.190$ observed) is now disfavored in the 9-bin disjoint test at $\chi^2_9 = 27.01$ ($p = 0.00140$, $\Delta\mathrm{AIC}_9 = +18.2$) and trails Quadrature TEP by $\Delta\mathrm{AIC}_{15} = +8.3$ across the 15-bin 2D $(12\text{-cell } g_N \times |Z| + 3\text{-bin Env})$ surface ($\chi^2_{15} = 22.40$, $p = 0.098$), whereas Quadrature TEP ($\chi^2_9 = 6.85$, $p = 0.553$; $\chi^2_{15} = 12.11$ on $14$ dof, $p = 0.597$) and DR3-exponent 3D-Galactic TEP ($\chi^2_9 = 7.18$, $p = 0.518$, $\Delta\mathrm{AIC}_9 = +0.3$; $\chi^2_{15} = 16.28$, $p = 0.297$) reproduce both the acceleration profile and vertical stratification simultaneously.

**Table 4.10:** Enlarged strictly pair-disjoint model comparison across 10,848 Gaia DR4 wide binaries ($N = 6{,}240$ six-channel $<100$ kAU degrouped uniform-$G$ FLAME binaries in Channel 1 plus $N_{\rm disjoint} = 4{,}608$ zero-overlap environmental binaries in Channel 2; Step 038), reporting both the 9-bin ($6\,g_N + 3\,\mathrm{Env}$) and 15-bin 2D ($12\,[g_N \times |Z|] + 3\,\mathrm{Env}$) covariance fits with $k = 1$ for TEP and $k = 0$ for MOND+EFE and thermal Newtonian gravity.

| Model (Step 038, $N = 10{,}848$ Disjoint) | $k$ | Pred. Ratio | 9-Bin $\chi^2$ ($p$-value) | $\Delta\mathrm{AIC}_9$ | 15-Bin 2D $\chi^2$ ($p$-value) | $\Delta\mathrm{AIC}_{15}$ |
| --- | --- | --- | --- | --- | --- | --- |
| 3D-Galactic Quadrature TEP ($u_{\rm kin}=0.1629$, CV $\hat{u}_\rho=0.45$) | 1 | 1.143 | 6.85 ($0.553$) | 0.0 | 12.11 ($0.597$) | 0.0 |
| 3D-Galactic TEP PDE ($u_{\rm mid}=0.35$, DR3 $p=1/2$) | 1 | 1.189 | 7.18 ($0.518$) | +0.3 | 16.28 ($0.297$) | +4.2 |
| Constant-$u_0$ unmodulated TEP ($u_0=0.35$, no $\|Z\|$) | 1 | 1.153 | 11.89 ($0.156$) | +5.0 | 17.74 ($0.219$) | +5.6 |
| MOND + EFE (McGaugh RAR $\nu$) | 0 | 1.120 | 27.01 ($0.00140$) | +18.2 | 22.40 ($0.098$) | +8.3 |
| Newtonian + 20% filtered triples (20-cell $\chi^2_{\rm cov} \ge 38.9$) | 1 | 1.101 | 19.45 ($0.0126$) | +12.6 | 32.28 ($0.00365$) | +20.2 |
| MOND + EFE (Standard $\nu$, Solar-System safe) | 0 | 1.029 | 58.26 ($2.9 \times 10^{-9}$) | +49.4 | 43.83 ($1.2 \times 10^{-4}$) | +29.7 |
| Newtonian gravity (thermal) | 0 | 1.000 | 74.00 ($2.5 \times 10^{-12}$) | +65.1 | 60.05 ($2.5 \times 10^{-7}$) | +45.9 |

![Six-Channel 100-250 kAU Degrouping, Tail-Immune Core Forensics, 2D (g_N x |Z|) Surface Fit, and Enlarged 10,848-System Model Comparison](results/figures/step_038_decisive_degrouping_2d_and_forensics.png)

**Figure 3:** Uniform $G_{\max} < 14.5$ all-separation Gaia DR4 expansion, live 100–250 kAU six-channel degrouping across 1,221,272 local field stars ($N = 6{,}240$), estimator-forensics controls, and 10,848-system 2D $(g_N \times |Z|)$ comparison (Step 038). (a) Outer-to-inner ratios under $<100$ kAU six-channel degrouping ($1.190$), $<250$ kAU Jacobi degrouping ($1.174$), strict uniform $G_{\max} < 14.5$ all-separation selection ($1.190$), Huber M-estimator ($1.145$), $25\%$–$75\%$ interquartile mean ($1.153$), and $\tilde{v} < 1.25$ bound core ($1.086$), compared against the shaded Huber envelope ($\le 1.059$) of the 20-model Boufourou (2026) long-period triple $\times$ eccentricity-gradient grid ($\chi^2_{\rm cov} \ge 38.94$). (b) Stratum-normalized 2D $(g_N \times |Z|)$ acceleration curves in the midplane ($|Z| < 80$ pc) and thicker disk ($|Z| \ge 160$ pc) compared against split-hemisphere cross-validated Quadrature TEP ($k_{\rm oos} = 0$ on Channel 1) and McGaugh RAR MOND+EFE. (c) Six-channel-degrouped equal-distance ($180$–$450$ pc: $+0.119 \pm 0.051$, $p_{\rm 1s} = 0.0083$; $200$–$450$ pc: $+0.122 \pm 0.054$, $p_{\rm 1s} = 0.0118$) and 1:1 $(\ln d, \ln M, \ln s)$ caliper-matched ($+0.130 \pm 0.065$ all-$\tilde{v}$ Huber; $+0.114 \pm 0.056$ bound core, $p_{\rm 1s} = 0.0187$) vertical $|Z|$ contrasts. (d) Strictly pair-disjoint 9-bin and 15-bin $\Delta\mathrm{AIC}$ model selection ($k = 1$ for TEP, $k = 0$ for MOND+EFE and Newtonian gravity).

## 5. Time-Domain Astrometry: Extragalactic Proper-Motion Bounds and Prerelease Epoch Pipeline

Gaia DR4 includes transit-level astrometric measurements across a 66-month baseline together with full-archive 66-month non-single-star catalogs (`nss_acceleration_astro`, `nss_two_body_orbit`, `nss_non_linear_spectro`, and `nss_resolved_pair`). Because photon propagation is conformally invariant, a static conformal factor $A(\phi)$ imprints nothing on per-transit positions, and a constant rescaling of internal rates is absorbed into fitted astrometric and orbital parameters. What can appear in time-domain residuals is the Temporal Shear itself: an anomalous acceleration $c^2\Sigma^{\rm obs}$ produces non-Keplerian orbital evolution and secular quadratic drift after the 5-parameter fit.

## 5.1 Data Scope: Prerelease Transit Fixture and Live Full-Archive Census

Our time-domain analysis combines two complementary Gaia DR4 components. First, Steps 010–014 implement the transit-level along-scan (AL) astrometric solver, cross-source coherence test, quadratic drift estimator, and orbital periodogram diagnostic, executed end-to-end on the 12-source June 2026 Gaia DR4 epoch-astrometry prerelease fixture (3 magnitude-benchmark single stars, 3 parallax-benchmark single stars, 3 extragalactic QSOs, and 3 known astrometric orbit systems: Gaia-4, HD 114762, and Gaia BH3). Second, because bulk downloads from the ESA DataLink `EPOCH_ASTROMETRY` endpoint experience intermittent post-release server timeouts, Steps 033–038 query the live full-archive Gaia DR4 66-month tables via TAP: a clean bright census of 1,884 DR4 quasars ($G < 19.0$, $\mathrm{RUWE} < 1.2$) drawn from `gaiadr4.vari_agn`, an upstream selection audit of `gaiadr4.nss_acceleration_astro`, full four-table NSS multiplicity vetoes across the 2,798-binary spectroscopic-mass sample, partner-matched five-channel multiplicity and SB2 vetoes across the 4,354-binary FLAME sample, and six-channel $100$–$250$ kAU wide-field degrouping across the 7,083-binary uniform-$G$ FLAME sample. Per-transit 2D Keplerian orbit modeling of individual wide binaries remains queued for ESA DataLink stability.

## 5.2 Per-Epoch Residual Structure (Step 011)

Step 011 fits the standard 5-parameter astrometric model ($\Delta\alpha^*, \Delta\delta, \varpi, \mu_{\alpha^*}, \mu_\delta$) using the exact Gaia scan-angle geometry and evaluates AL residuals, excess-noise ratios, lag-1 temporal autocorrelation, and Durbin–Watson statistics. Across all 12 prerelease benchmark sources, fitted parallaxes match ESA catalog values to within $6\%$, validating the scan-geometry design matrix. Single-star benchmarks exhibit near-ideal white-noise residuals: the magnitude group yields median excess-noise ratio $1.22$, reduced $\chi^2 = 1.37$, lag-1 autocorrelation $-0.021$, and Durbin–Watson $1.98$; the parallax group yields excess-noise ratio $1.09$, reduced $\chi^2 = 1.09$, lag-1 autocorrelation $-0.054$, and Durbin–Watson $2.10$. The three prerelease QSOs remain consistent with quoted transit uncertainties (median excess-noise ratio $1.47$, reduced $\chi^2 = 1.83$, lag-1 autocorrelation $+0.005$, Durbin–Watson $1.76$). By contrast, the three unmodeled orbital systems (Gaia-4, HD 114762, and Gaia BH3) stand out clearly with median excess-noise ratio $22.87$, reduced $\chi^2 = 453.9$, lag-1 autocorrelation $+0.486$, and Durbin–Watson $1.01$, confirming that the transit solver cleanly separates coherent time-domain accelerations from single-star measurement noise.

## 5.3 Extragalactic Proper-Motion Bounds and DPAC Selection Audit (Steps 012 & 034)

In the 12-source prerelease validation fixture (Step 012), the 3 QSOs return a null cross-source coherence signal (median QSO pairwise correlation $0.138$; median off-diagonal correlation across all source pairs $0.010$). To establish a live full-sky Gaia DR4 extragalactic bound, Step 034 analyzes 1,884 clean bright quasars ($G < 19.0$, $\mathrm{RUWE} < 1.2$) selected from `gaiadr4.vari_agn`. Across this sample, the median total proper motion is $0.105\,\mathrm{mas\,yr^{-1}}$ (consistent with median proper-motion uncertainty $0.131\,\mathrm{mas\,yr^{-1}}$), setting a median per-QSO 66-month inferred acceleration sensitivity of $0.083\,\mathrm{mas\,yr^{-2}}$ and a global proper-motion-derived coherent acceleration sensitivity estimate of $3.30\,\mu\mathrm{as\,yr^{-2}}$ (noting that catalog proper motions are first-order position derivatives rather than direct second-order epoch acceleration fits). Neither astrometric excess noise (Spearman $\rho = +0.034$, $p = 0.144$) nor total proper motion ($\rho = -0.009$, $p = 0.703$) correlates significantly with Galactic latitude $|b|$, confirming that the Gaia DR4 extragalactic reference frame is free of spurious coherent shear at the few-$\mu\mathrm{as\,yr^{-2}}$ sensitivity scale (Gaia Collaboration et al. 2026b), consistent with conformal invariance of photon propagation in the weak-field limit (Section 2).

As a cross-check, we audited cross-matches between `gaiadr4.nss_acceleration_astro` and both `gaiadr4.vari_agn` (1,966,371 quasars: zero matches) and the broader `gaiadr4.qso_candidates` catalog (5,370,820 candidates: 1,567 matches, $0.0292\%$). Inspecting a 1,000-source sample of `gaiadr4.nss_acceleration_astro` joined with `gaiadr4.gaia_source` shows that DPAC's astrometric acceleration pipeline targets bright stars ($G \in [7.19, 17.88]$, median $14.84$, $0.0\%$ with $G > 19$ or quasar probability $> 0.5$). The zero overlap in `vari_agn` (and $0.0292\%$ stellar-contaminant fraction in `qso_candidates`) therefore reflects DPAC's upstream source selection rather than an independent astrophysical null; the primary extragalactic diagnostic is therefore the direct proper-motion stability census (inferred coherent acceleration sensitivity $3.30\,\mu\mathrm{as\,yr^{-2}}$ and $|b|$ null) across the 1,884 clean bright QSOs.

## 5.4 Quadratic Drift Test and 66-Month Wide-Binary Multiplicity Vetoes (Steps 013, 033, 035, & 036)

Step 013 augments the 5-parameter epoch model with a quadratic drift term $c\,t^2$ (with $c$ in $\mathrm{mas\,yr^{-2}}$) to bound secular temporal shear in individual transit time series. In the prerelease fixture, single-star magnitude and parallax controls show negligible quadratic drift (median $c = +0.008$ and $+0.002\,\mathrm{mas\,yr^{-2}}$, median $F$-test $p = 0.438$ and $0.815$), while the three QSOs yield a single-fixture upper bound of $0.263\,\mathrm{mas\,yr^{-2}}$ ($p = 0.236$). Extending this test to full-archive per-transit data once DataLink stabilizes will enable a direct comparison between environment-resolved astrometric accelerations ($S_\Sigma$) and the clock-rate amplitude channel ($S_A$) of Papers 1–2 and 5/8 (Smawfield 2025b, 2025c, 2025f, 2025i).

Meanwhile, the live 66-month Gaia DR4 non-single-star catalogs already provide direct time-domain multiplicity controls for the wide-binary transition itself (Sections 4.4–4.6). Excluding every wide binary in which either component carries a 66-month `nss_acceleration_astro` solution retains $n_{\rm in} = 1{,}244$ inner and $n_{\rm out} = 670$ outer RV-confirmed pairs and preserves the outer-to-inner RMS ratio at $1.150$ ($p < 0.0005$ in photometric masses; $1.179$ in `mass_flame_spec`). Expanding the veto to all four Gaia DR4 NSS tables (`nss_acceleration_astro`, `nss_two_body_orbit`, `nss_non_linear_spectro`, and `nss_resolved_pair`) leaves $n_{\rm in} = 669$, $n_{\rm out} = 373$ and yields RMS ratio $1.176$ ($p < 0.0003$; $1.118$, $p = 0.0020$ inside $d < 450$ pc), while the enlarged Step 036 five-channel census across 4,354 FLAME-mass pairs incorporating partner-matched $<4''$ `nss_resolved_pair` triples, `rvs_two_body_orbit`, and RVS double-lined (SB2) flags yields $1.185$ ($N = 3{,}973$, $n = 1{,}608/607$, $p < 0.0003$; $1.196$ under twelve purity cuts). Quantitatively, the empirical 66-month `nss_acceleration_astro` detection floor among flagged binary components is $14.1\,\mu\mathrm{as\,yr^{-2}}$ (10th percentile; median $32.9\,\mu\mathrm{as\,yr^{-2}}$), whereas the expected sky-plane TEP orbital curvature of a wide binary at $s \ge 10$ kAU is $2.94 \times 10^{-4}\,\mu\mathrm{as\,yr^{-2}}$ ($4.8 \times 10^4$ times smaller). The 66-month acceleration catalog thus efficiently strips AU-scale inner triples without biasing wide-binary orbits, while direct time-domain orbital curvature measurement requires multi-decade baselines or stacked per-transit solutions.

## 5.5 Scan-Law Aliasing Methodology (Step 014)

Step 014 evaluates Lomb–Scargle periodograms on 1D AL residuals for the three prerelease orbital systems (Gaia-4, HD 114762, and Gaia BH3) and identifies an important methodological requirement for full-archive Gaia DR4 epoch astrometry. In all three systems, the 1D AL periodogram peaks at Gaia scan-law window aliases rather than the true orbital period: Gaia-4 (known $P = 860.0$ d, 109 transits) peaks at $62.3$ d; HD 114762 (known $P = 89.3$ d, 89 transits) peaks at $243.2$ d; and Gaia BH3 (known $P = 1{,}858.0$ d, 64 transits) peaks at $479.9$ d. Injection tests confirm that scan-angle precession rotates the 1D projection axis from transit to transit, scrambling sinusoidal orbital phases in scalar AL time series. Full-archive per-transit searches for orbital-phase anomalies therefore require joint 2D Keplerian fits in $(\alpha^*, \delta)$ rather than 1D AL periodograms. Table 5.1 summarizes the completed prerelease and live full-archive time-domain diagnostics.

**Table 5.1:** Summary of completed Gaia DR4 prerelease epoch-astrometry validation (Steps 010–014) and live full-archive 66-month time-domain controls (Steps 033–038).

| Channel / Test | Sample (Source) | Primary Metric | Outcome |
| --- | --- | --- | --- |
| 5-parameter AL solver (Step 011) | 12 prerelease sources | Parallax match; single-star excess noise | $<6\%$ match; $1.09$–$1.22$ (orbit $22.87$) |
| Prerelease QSO coherence (Step 012) | 3 prerelease QSOs | Median pairwise AL correlation | $0.138$ (null fixture) |
| Prerelease quadratic drift (Step 013) | 3 prerelease QSOs | Single-fixture quadratic drift bound | $0.263\,\mathrm{mas\,yr^{-2}}$ ($p = 0.236$) |
| 1D AL orbital periodogram (Step 014) | Gaia-4, HD 114762, Gaia BH3 | Recovered peak vs. true orbital period | Scan-law aliases ($62, 243, 480$ d); 2D fit required |
| Bright QSO proper-motion census (Step 034) | 1,884 clean DR4 QSOs ($G < 19$) | Inferred per-QSO / global accel. sensitivity | $0.083\,\mathrm{mas\,yr^{-2}}$; $3.30\,\mu\mathrm{as\,yr^{-2}}$ ($\|b\|$ $p = 0.703$) |
| Full DR4 NSS binary veto (Step 035) | 1,042 spec-mass pairs (4 NSS tables) | Outer/inner RMS ratio (all $d$ / $d<450$) | $1.176$ ($p < 0.0003$) / $1.118$ ($p = 0.0020$) |
| Deep 5-channel multiplicity & SB2 veto (Step 036) | 4,354 FLAME pairs (NSS + $<4''$ triples + RVS + SB2) | 66-mo incidence; vetoed RMS ratio | $10.17\%$ in vs $8.17\%$ out ($p=0.143$); $1.185$ ($p<0.0003$) |
| Uniform-$G$ 6-channel $100$–$250$ kAU degrouping (Step 038) | 7,083 FLAME pairs + 1,221,272 DR4 field stars | 6-ch incidence; degrouped RMS / Huber | $14.64\%$ in vs $12.16\%$ out ($p=0.119$); $1.190$ / $1.145$ |

## 6. Solar-System and Exoplanet Channels

Beyond wide binaries and stellar epoch astrometry, Gaia DR4 provides sub-milliarcsecond per-transit orbital residuals for 276,921 fitted Solar System bodies (`gaiadr4.sso_source` and `gaiadr4.sso_observation`) and 9,581 exoplanet candidate hosts (`gaiadr4.gaia_exoplanet_candidates` joined with `gaiadr4.nss_two_body_orbit`). These two channels probe TEP across acceleration scales spanning eight orders of magnitude ($10^{-11}$ to $10^{-1}\,\mathrm{m\,s^{-2}}$), testing both the screened-regime prediction inside $r_*(M_\odot) \simeq 4{,}175$ AU and the radial localization of the outer Solar System proper-time domain boundary identified in Paper 36 (TEP-9).

## 6.1 Outer Solar-System Astrometry and the TEP-9 Domain-Boundary Test

The outer Solar System involves two physically distinct TEP regimes that must be separated explicitly. Inside $r \lesssim 100$ AU, the Sun's Newtonian gravitational acceleration ($GM_\odot/r^2 \approx 6.6\times 10^{-6}\,\mathrm{m\,s^{-2}}$ at $30$ AU, and $6.5\times 10^{-7}\,\mathrm{m\,s^{-2}}$ at $96$ AU) remains three to four orders of magnitude above the horizon-anchored transition scale $g_t = cH_{\rm drift}/(2|\beta_A|) \simeq 3.40\times 10^{-10}\,\mathrm{m\,s^{-2}}$ ($r_*(M_\odot) \simeq 4{,}175$ AU). Under the canonical screening operator, isotropic radial conformal shear inside $r < 100$ AU is strongly suppressed. Beyond $r \sim 150$–$250$ AU, however, Paper 36 (TEP-9) identifies a directional proper-time domain boundary centered on ecliptic axis $(\lambda, \beta) = (49.9^\circ, -17.0^\circ)$ (a $60^\circ$ cap), evidenced by perihelion clustering of detached extreme TNOs ($a > 150$ AU, $q > 30$ AU) and an aphelion dipole plus orbit-reconstruction rotation in Oort-spike comets plunging through the boundary from $>250$ AU. Gaia DR4's direct $G \lesssim 20.7$ Solar System census reaches $r \approx 96$ AU (including Sedna at $a = 488$ AU, $r = 85.3$ AU and Eris at $r = 96.2$ AU), enabling two concrete tests: (i) a radial screened-regime acceleration bound from $2$ to $96$ AU, and (ii) a direct directional test of whether any in-arc residual anomaly from the TEP-9 boundary leaks inside $r < 100$ AU.

Step 015 ingests all 276,921 fitted minor planets with heliocentric state vectors in `gaiadr4.sso_source`, computes exact J2000 ecliptic orbital elements, and retrieves 194,141 per-transit `gaiadr4.sso_observation` orbital residuals across all 102 outer Solar System bodies ($a \ge 10$ AU or $r \ge 10$ AU: 31 Centaurs, 54 classical/resonant TNOs, 10 detached outer TNOs, and 7 scattering outer TNOs) together with 250 Jupiter Trojan and 400 Main-Belt controls. Step 016 calibrates the empirical $G$-magnitude photon-noise curve on the inner controls ($\log_{10}\text{AL RMS}$ quadratic fit in $G$) and evaluates both the $G$-detrended along-scan residual ratio and the quadratic secular acceleration $c_{\rm AL}$ ($\mathrm{mas\,yr^{-2}}$), fitted using the exact kinematic design convention $\mathrm{AL}(t) = a_0 + a_1 \Delta t + \tfrac{1}{2} c_{\rm AL} \Delta t^2$ (so $c_{\rm AL} = \mathrm{d}^2\mathrm{AL}/\mathrm{d}t^2$ directly, with no factor-of-two omission, and converted to implied transverse acceleration $a_{\rm anom}$ in $\mathrm{m\,s^{-2}}$) across radial bins (Table 6.1).

**Table 6.1:** Radial screened-regime profile of Gaia DR4 along-scan orbital fit residuals across 752 Solar System bodies (194,141 transits, Step 016). The $G$-detrended ratio divides each object's observed along-scan RMS by the inner-control photon-noise baseline at the same apparent magnitude.

| Dynamical Bin | $N$ | Median $r$ (AU) | $g_\odot(r)$ ($\mathrm{m\,s^{-2}}$) | Median AL RMS (mas) | $G$-Detrended Ratio | Median $\|a_{\rm anom}\|$ ($\mathrm{m\,s^{-2}}$) |
| --- | --- | --- | --- | --- | --- | --- |
| Main Belt ($2.0$–$3.5$ AU) | 400 | 2.7 | $8.1\times 10^{-4}$ | 5.44 | 1.00 | $6.19\times 10^{-13}$ |
| Jupiter Trojans ($4.9$–$5.5$ AU) | 250 | 5.4 | $2.0\times 10^{-4}$ | 6.18 | 0.97 | $9.12\times 10^{-13}$ |
| Centaurs ($10$–$30$ AU) | 31 | 11.1 | $4.8\times 10^{-5}$ | 6.20 | 0.96 | $5.49\times 10^{-12}$ |
| TNOs ($30$–$50$ AU) | 54 | 39.2 | $3.9\times 10^{-6}$ | 6.59 | 1.03 | $8.24\times 10^{-12}$ |
| Outer / Detached TNOs ($a \ge 50$ AU) | 17 | 36.6 | $4.4\times 10^{-6}$ | 6.31 | 0.97 | $8.43\times 10^{-12}$ |

Across the entire radial span from $2.7$ AU to $96.2$ AU, the $G$-detrended along-scan orbital residual ratio remains strictly flat between $0.96$ and $1.03$, confirming deep solar screening inside $100$ AU with median per-object residual acceleration magnitudes $|a_{\rm anom}| \le 8.4\times 10^{-12}\,\mathrm{m\,s^{-2}}$. Among benchmark bright TNOs, Haumea ($r = 50.6$ AU, $n = 435$ accepted transits) yields $c_{\rm AL} = +0.00\,\mathrm{mas\,yr^{-2}}$ ($+0.02\sigma$, $a_{\rm anom} = +7.9\times 10^{-14}\,\mathrm{m\,s^{-2}}$), Makemake ($r = 52.5$ AU, $n = 590$) yields $-0.03\,\mathrm{mas\,yr^{-2}}$ ($-1.13\sigma$, $-1.2\times 10^{-12}\,\mathrm{m\,s^{-2}}$), Eris ($a = 67.6$ AU, $r = 96.2$ AU, $\theta_{\rm TEP9} = 26.4^\circ$, $n = 546$) yields $-0.14\,\mathrm{mas\,yr^{-2}}$ ($-0.75\sigma$, $-9.7\times 10^{-12}\,\mathrm{m\,s^{-2}}$; its $3.81\,\mathrm{mas}$ AL RMS, $1.55\times$ the single-body $G = 18.6$ control curve in Figure 4a, reflects bright-TNO and Eris–Dysnomia photocenter scatter without secular drift), and Sedna (semi-major axis $a = 488.0$ AU, observed at heliocentric distance $r = 85.3$ AU, $\theta_{\rm TEP9} = 7.6^\circ$, $n = 161$) yields $-1.46\,\mathrm{mas\,yr^{-2}}$ ($-2.19\sigma$, $p = 0.029$, $a_{\rm anom} = -9.1\times 10^{-11}\,\mathrm{m\,s^{-2}}$). Direct comparison against 235 faint Main-Belt and Trojan controls in $G \in [20.3, 21.0]$ (median $|c_{\rm AL}/\sigma| = 0.43$, 95th percentile $1.44$, $1.3\%$ with $|z| \ge 2.0$) and across all 101 outer SSOs tested ($6/101 = 5.9\%$ with $|z| \ge 2.0$, matching the $4.6\%$ Gaussian two-sided expectation) confirms that Sedna's $-2.19\sigma$ excursion—occurring right at Gaia's faint photometric cutoff where no $G$ magnitude is reported ($G \approx 20.8$)—is consistent with faint-end scatter and multi-object look-elsewhere trials rather than an in-arc anomaly.

Because a median per-object residual magnitude is not automatically a confidence-level upper limit when a 6-element Keplerian orbit fit absorbs part of an anomalous radial force, Step 037 performs a direct 3D DOP853 dynamical force-injection and nonlinear 6-element Keplerian orbital-refit audit in a fixed inertial sky frame across 10 benchmark Gaia DR4 Solar System objects spanning $2.6$–$96.2$ AU (2 Main-Belt asteroids, 2 Jupiter Trojans, 2 Centaurs, and 4 TNOs: Haumea, Makemake, Eris, and Quaoar) sampled at their actual 66-month Gaia DR4 transit epochs. Integrating a constant radial perturbation $a_{\rm inj}$ and refitting all 6 Keplerian elements absorbs $92.7\%$–$99.0\%$ of the sky-projected radial signal ($92.7\%$–$95.9\%$ on the four outer TNOs, $93.7\%$–$94.4\%$ on the Centaurs, and $98.2\%$–$99.0\%$ on the Trojans and Main-Belt asteroids), yet leaves a well-calibrated unabsorbed along-scan residual response across the full 66-month arc. Propagating this exact absorption transfer function yields a formal 95% confidence upper limit of $|a_{\rm anom}| < 2.12 \times 10^{-12}\,\mathrm{m\,s^{-2}}$ across the 10-body benchmark ($|a_{\rm anom}| < 1.03 \times 10^{-11}\,\mathrm{m\,s^{-2}}$ across the six outer bodies in $10$–$96$ AU, and $|a_{\rm anom}| < 2.04 \times 10^{-10}\,\mathrm{m\,s^{-2}}$ from the four outer TNOs alone). An unscreened inward extrapolation of the phenomenological wide-binary $n = 2$ transfer profile $1 - \exp(-(r/R_s)^2)$ would predict a constant anomalous acceleration floor of $4.34 \times 10^{-10}\,\mathrm{m\,s^{-2}}$ across $r \ll R_s$, which is excluded by $204\times$ ($400.3\sigma$) by the absorption-corrected 95% Gaia DR4 cross-radial bound (by $82.3\sigma$ across $10$–$96$ AU, by $4.2\sigma$ from the four outer TNOs alone, and by four orders of magnitude by Cassini at Saturn, $\lesssim 10^{-14}\,\mathrm{m\,s^{-2}}$). Under continuous Temporal Topology core suppression matched smoothly onto the resolved two-branch PDE table at its inner numerical boundary ($x = r/r_*(M_\odot) \ge 0.20$, $r \ge 835$ AU; Figure 4c), the predicted anomalous acceleration remains deeply suppressed inside $100$ AU ($3.57 \times 10^{-13}\,\mathrm{m\,s^{-2}}$ at Eris, $96$ AU, and negligible at Saturn, $9.5$ AU), passing cleanly beneath both Cassini and the absorption-corrected Gaia DR4 limit while recovering across the $r \sim 250$–$1{,}500$ AU outer-heliospheric window and converging onto the exact two-branch wide-binary PDE beyond $r \ge 835$ AU.

Testing the TEP-9 directional cap ($\theta_{\rm TEP9} \le 60^\circ$ around ecliptic $(49.9^\circ, -17.0^\circ)$) across all 71 Gaia DR4 TNOs ($a \ge 30$ AU: 26 in-cap, 45 out-of-cap) and the 29 outermost TNOs ($a \ge 45$ AU: 10 in-cap, 19 out-of-cap) reveals no elevated in-cap residual excess or quadratic drift inside $r < 100$ AU ($a \ge 30$ AU $G$-detrended ratio $0.96$ in-cap versus $1.05$ out-of-cap, Mann–Whitney $p = 0.085$; $|c_{\rm AL}/\sigma|$ median $0.71$ versus $0.82$, $p = 0.738$; $a \ge 45$ AU $G$-ratio $0.96$ versus $0.99$, $p = 0.858$). This sub-milliarcsecond null at $r < 100$ AU independently corroborates the radial localization established in Paper 36 (TEP-9, Section 3.4 and step 156): the outer Solar System proper-time domain boundary does not intrude inside $100$ AU, where an in-arc crossing would disrupt planetary and TNO orbits, and instead lies beyond $r \gtrsim 150$–$250$ AU. Direct Gaia DR4 leverage on the active TEP-9 boundary therefore operates through the upgraded 66-month stellar reference frame for MPC/LSST Oort-spike comet refits and sub-milliarcsecond stellar occultation astrometry of detached $a > 150$ AU TNOs.

![Gaia DR4 Outer Solar System Screening and TEP-9 Directional Test](results/figures/step_016_solar_system_screening.png)

**Figure 4:** Gaia DR4 outer Solar System screening, TEP-9 directional audit, and cross-scale screening verification (Steps 015–016, 752 objects, 194,141 transits). (a) $G$-detrended along-scan orbital residual ratio across semi-major axes from $2.7$ to $\sim 300$ AU (radial bin medians spanning heliocentric distances $2.7$–$96.2$ AU remain flat at $0.96$–$1.03$, with Makemake and Eris highlighted; Sedna, $a = 488$ AU observed at $r = 85.3$ AU, lacks a Gaia DR4 $G$ magnitude and is evaluated via direct quadratic drift in the text). (b) Outer SSO ($a \ge 10$ AU) residual ratios versus angular distance $\theta_{\rm TEP9}$ from the TEP-9 axis, confirming the absence of an in-arc boundary intrusion inside $r < 100$ AU. (c) Cross-scale anomalous acceleration bounds from Cassini ($9.5$ AU) and Gaia DR4 ($2.7$–$96$ AU) compared against the excluded unscreened $n = 2$ floor ($4.34 \times 10^{-10}\,\mathrm{m\,s^{-2}}$), continuous Temporal Topology core suppression joined to the solved two-branch PDE ($r \ge 835$ AU), and the outer-heliospheric TEP-9 / Rubin-LSST discovery window ($250$–$1{,}500$ AU).

## 6.2 Exoplanet Astrometric Orbits Across Galactic Environments

For an exoplanet orbiting a solar-type host at $a \sim 0.2$–$3$ AU (orbital periods $P \sim 30$–$1{,}800$ days), the host gravitational acceleration is $g \sim 10^{-3}$ to $10^{-1}\,\mathrm{m\,s^{-2}}$—seven to nine orders of magnitude above $g_t = 3.40\times 10^{-10}\,\mathrm{m\,s^{-2}}$ and three orders of magnitude inside the host's screening radius $r_* \sim 4{,}175$ AU. Because a constant proper-time rescaling is absorbed into the fitted orbital period and intra-system shear is deeply screened at AU separations, TEP predicts no environmental Galactic-$|Z|$ excess in astrometric orbital residuals once host distance and apparent magnitude are matched. This provides an independent high-acceleration control directly complementary to the kilo-AU wide-binary channel.

Steps 017 and 018 ingest all 9,581 unique Gaia DR4 exoplanet candidate hosts from `gaiadr4.gaia_exoplanet_candidates` joined with `gaiadr4.gaia_source`, `gaiadr4.nss_two_body_orbit`, and `gaiadr4.vari_planetary_transit`, yielding 4,177 astrometric two-body orbital solutions with finite Galactic height $|Z|$ and goodness of fit (GOF). Raw comparisons show higher GOF and non-Keplerian acceleration/jerk incidence in the midplane ($6.62\%$ versus $2.01\%$ at $100$–$400$ pc), driven by nearer, brighter midplane hosts with higher signal-to-noise sensitivity to stellar activity and outer companions. Controlling simultaneously for distance ($200$–$350$ pc) and apparent magnitude eliminates this selection offset completely: for wide-orbit exoplanets ($P > 500$ d, $a \sim 1.5$–$3$ AU), midplane ($|Z| < 100$ pc) and high-$|Z|$ ($|Z| > 150$ pc) hosts show no detected environmental goodness-of-fit excess in either the bright bin ($G \in [11, 13]$, $n_{\rm low} = 317$, $n_{\rm high} = 213$: median GOF $+1.828$ versus $+1.832$, Mann–Whitney $p = 0.297$, Spearman $\rho = -0.046$) or the fainter bin ($G \in [13, 15]$, $n_{\rm low} = 132$, $n_{\rm high} = 118$: median GOF $+0.959$ versus $+0.621$, $p = 0.232$, $\rho = -0.072$). Because orbital GOF also correlates with Gaia's scan-law transit count (`astrometric_n_good_obs_al`, Spearman $\rho = +0.168$, $p = 1.05 \times 10^{-27}$; ecliptic latitude $|\beta|$ $\rho = -0.063$), Step 018 further matches simultaneously on transit count within the interquartile band $N_{\rm obs} \in [535, 801]$, confirming the same high-acceleration null ($G \in [11, 13]$: $n = 154/102$, median GOF $+1.387$ versus $+1.609$, Mann–Whitney $p = 0.922$, $\rho = -0.007$; $G \in [13, 15]$: $n = 62/61$, $+0.959$ versus $+0.312$, $p = 0.256$, $\rho = -0.082$).

## 6.3 Cross-Scale Summary

Together, Steps 015–019 and Step 037 establish a clean cross-scale screening hierarchy within Gaia DR4 itself: AU-scale exoplanets ($g \sim 10^{-3}$–$10^{-1}\,\mathrm{m\,s^{-2}}$) and Solar System minor planets out to $r = 96$ AU ($g \sim 4\times 10^{-6}\,\mathrm{m\,s^{-2}}$) remain deeply screened with no detected anomalous acceleration excess or environmental unscreening (absorption-corrected 95% limit $|a_{\rm anom}| < 2.12 \times 10^{-12}\,\mathrm{m\,s^{-2}}$ across 10 bodies; $|a_{\rm anom}| < 2.04 \times 10^{-10}\,\mathrm{m\,s^{-2}}$ on outer TNOs alone), consistent both with $r_*(M_\odot) \simeq 4{,}175$ AU and with Paper 36's localization of the outer Solar System domain boundary beyond $r \gtrsim 150$–$250$ AU, whereas kilo-AU wide binaries ($g \lesssim 10^{-9}\,\mathrm{m\,s^{-2}}$, Sections 4.3–4.8) enter the active Temporal Shear regime with the separation scaling, acceleration collapse, and vertical Galactic modulation expected from the embedded conformal operator.

## 7. Discussion

The wide-binary debate has largely polarized between two interpretations: either gravity departs universally from Newton's law below $a_0 \sim 1.2 \times 10^{-10}\,\mathrm{m\,s^{-2}}$ (Chae 2023, 2024a, 2024b; Hernandez 2023; Hernandez et al. 2024), or the apparent DR3 excess is an artifact of unresolved hierarchical triples, eccentricity-triple estimator coupling, chance alignments, and photometric mass calibration (Banik et al. 2024; Pittordis et al. 2025; Boufourou 2026). The four-channel Gaia DR4 dataset analyzed in Sections 4–6 narrows both positions substantially and provides a quantitative test of screened conformal gravity under TEP.

**Screening projection notice.** Screening in TEP is represented at theory level by the environmental operator $\mathcal{S}_\Sigma(\mathcal{E})$. Quantities such as $\rho_T$, $R_s(M)$, local baryonic density $\rho_b(|Z|)$, compactness $\Phi/c^2$, and boundary geometry are domain-specific projections of $\mathcal{E}$, not independent screening mechanisms.

### 7.1 Addressing the Triple-Contamination, Degrouping, and Estimator-Forensics Objections (Banik et al. 2024; Pittordis et al. 2025; Boufourou 2026)

Gaia DR4 directly tests the four principal systematics invoked to explain the DR3 wide-binary excess under Newtonian gravity:

- Proper-motion selection circularity: Step 028 breaks reliance on $R_{\rm chance\_align}$ by confirming physical binarity solely through scale-free DR4 radial velocities and parallaxes ($\ge 99.1\%$ purity in `strat50k`, $\ge 96.5\%$ in the expanded bright sample, calibrated by 200-repeat local sky shuffles). Within RV-confirmed outer pairs, intermediate-$R$ binaries exhibit a $+0.344$ RMS contrast over low-$R$ pairs ($p < 0.0005$), showing that hard $R_{\rm chance\_align} < 0.01$ cuts discard genuine fast wide binaries rather than merely excluding chance alignments.
- Unresolved hierarchical triples: Cross-matching all 5,596 stars of the spectroscopic-mass sample against all four Gaia DR4 Non-Single-Star tables (`nss_acceleration_astro`, `nss_two_body_orbit`, `nss_non_linear_spectro`, and `nss_resolved_pair`) leaves the outer/inner RMS ratio unchanged at $1.176$ overall ($p < 0.0003$) and $1.118$ inside $d < 450$ pc ($p = 0.0020$); intersecting with `ipd_frac_multi_peak` $= 0$, $\mathrm{RUWE} < 1.1$, $\mathrm{RV\text{-}GOF} < 2.0$, and photometric non-variability yields $1.199$ ($p < 0.0003$). Extending via Step 036 to 4,354 FLAME-mass binaries joined with partner-matched $<4''$ third-star `nss_resolved_pair` links, `rvs_two_body_orbit`, and RVS double-lined SB2 flags shows empirically that 66-month five-channel multiplicity is lower in wide binaries ($10.17\%$ inner versus $8.17\%$ outer, Fisher $p = 0.143$), and removing all five channels yields $1.185$ ($1.196$ under twelve simultaneous cuts; $1.132$ in the $\tilde{v} < 1.5$ bound core). Equally important, forward modeling in Step 030, Step 033, and Step 035 resolves why hierarchical triples cannot imitate the observed velocity distribution: while surviving face-on inner companions can inflate the upper RMS tail, they leave the median ($0.979$–$0.991$) and truncated bound core ($\tilde{v} < 1.5$: $0.977$–$0.986$) at or below unity, worsening the 5-statistic quantile+RMS covariance fit to $\chi^2_{\rm cov} = 62.1$ in Step 035 (and $3{,}077$–$19{,}012$ in Steps 030 and 033). In the real DR4 data, both the median ($1.118$–$1.137$) and the $\tilde{v} < 1.5$ bound core ($1.119$–$1.132$) rise cleanly above unity.
- Geometric perspective projection and angular systematics: Exact 3D ICRS spherical perspective subtraction using each binary's systemic DR4 radial velocity reduces the raw boost modestly from $1.203$ to $1.176$ ($p < 0.0003$). Moreover, the boost is isotropic between sky-plane radial ($1.177$) and tangential ($1.174$) velocity components ($R_{\rm rad}/R_{\rm tan} = 1.003$, $\gamma$-angle KS $p = 0.478$) and persists when on-sky angular separation is held fixed in $\theta \in [20'', 80'']$ ($1.165$, $p = 0.0037$), ruling out unbound flybys and angular focal-plane artifacts.
- Photometric mass-luminosity bias and distance-shell mixing: Replacing the empirical color-magnitude MLR prior with Gaia DR4 FLAME spectroscopic stellar masses (`mass_flame_spec`, empirically calibrating $\beta_{\rm MLR} = 0.484 \pm 0.009$ across 9,302 stars) strengthens the signal rather than erasing it. Explicit distance-shell decomposition (Table 4.5) clarifies that the $+17.6\%$ full-sample boost comprises a clean $+11.3\%$ boost within the distance-restricted $d < 450$ pc range ($+11.5\%$ for $d < 200$ pc, $+8.4\%$ for $200$–$450$ pc) combined with a stronger outer RMS ($0.836$ overall, $0.719$ for $\tilde{v} < 1.5$) in the higher-$|Z|$ $d \ge 450$ pc shell (median $|Z| = 171$ pc). Even when the entire $d \ge 450$ pc shell is discarded, the 9-bin strictly disjoint comparison still disfavors Newtonian gravity ($\chi^2 = 23.24$, $p = 0.0057$) and favors 3D-Galactic TEP ($\chi^2 = 7.48$, $p = 0.485$). Furthermore, across a 30-model hidden-triple completeness grid passed through Gaia DR4's empirical 66-month detection floors (Step 037), no undetected-triple population exceeds a $\tilde{v} < 1.5$ low-velocity core ratio of $1.018$ (versus observed $1.132 \pm 0.026$), rejecting marginalized triple contamination at $\chi^2_5 = 34.20$ ($p = 2.2 \times 10^{-6}$). Finally, expanding uniformly to $G_{\max} < 14.5$ across all separations and adding live $100$–$250$ kAU wide-field degrouping against 1,221,272 Gaia DR4 field stars (Step 038, $N = 6{,}240$ six-channel-degrouped binaries) raises the outer-to-inner RMS ratio to $1.190$ ($1.174$ at $<250$ kAU) while yielding $1.145$ on the tail-immune Huber M-estimator, $1.153$ on the $25\%$–$75\%$ interquartile mean, and $1.086$ inside the strict $\tilde{v} < 1.25$ bound core—directly closing the Boufourou (2026) long-period ($6$–$1{,}000$ yr) triple $\times$ eccentricity-gradient pseudo-signal mechanism (maximum Huber ratio $1.059$ across all 20 grid cells; minimum 5-statistic $\chi^2_{\rm cov} = 38.94$, $p < 2.5 \times 10^{-7}$).

### 7.2 Distinguishing TEP from MOND + Galactic External Field Effect (Chae 2023, 2024; Hernandez 2023)

Although both MOND+EFE and TEP predict an acceleration-dependent velocity boost near $g_N \sim 10^{-10}\,\mathrm{m\,s^{-2}}$ (explaining why low- and high-mass binaries collapse onto one curve in $g_N$, $\chi^2_3 = 0.96$, $p = 0.811$), Gaia DR4 separates the two frameworks along three independent axes:

- Solar-System-safe interpolating functions: Smooth MOND interpolating functions (Simple $\nu$) violate planetary ephemeris constraints in the Solar System (Cassini Saturn perihelion precession), leaving sharper interpolating functions such as Standard $\nu$ as the Solar-System-safe benchmark. In Gaia DR4, Standard-$\nu$ MOND+EFE predicts an outer boost of only $1.029$–$1.030$ and is disfavored in both the 2,798-binary strictly disjoint 9-bin comparison ($\chi^2 = 26.85$, $p = 0.0015$, $\Delta\mathrm{AIC} = +20.9$; $\chi^2 = 18.05$, $p = 0.035$ inside $d < 450$ pc) and the enlarged 3,973+4,700 five-channel-vetoed 9-bin comparison ($\chi^2 = 40.22$, $p = 6.9 \times 10^{-6}$, $\Delta\mathrm{AIC} = +28.2$). Even the empirical McGaugh RAR interpolating function underpredicts the outer amplitude ($1.116$–$1.120$ versus $1.176$–$1.190$), trailing 1-parameter 3D-Galactic TEP by $\Delta\mathrm{AIC} = +3.8$ in Step 035, $\Delta\mathrm{AIC} = +5.3$ ($\chi^2 = 17.30$, $p = 0.044$) in Step 036, and reaching $\chi^2_9 = 27.01$ ($p = 0.00140$, $\Delta\mathrm{AIC}_9 = +18.2$; 15-bin 2D $\Delta\mathrm{AIC}_{15} = +8.3$) once Step 038's uniform $G_{\max} < 14.5$ all-separation expansion ($N = 6{,}240$ six-channel-degrouped plus $4{,}608$ disjoint environmental binaries) populates the $1$–$10$ kAU transition curve with $4{,}058$ pairs (alongside $\Delta\chi^2 = +540$ in the 341,315-system DR3 profile, Table 4.1).
- Opposite-sign vertical Galactic-$|Z|$ dependence: Under MOND+EFE, screening is controlled by the total external gravitational field $g_{\rm ext}(|Z|) = \sqrt{g_R^2 + K_z(|Z|)^2}$. Because the vertical disk force $K_z(|Z|)$ increases away from the midplane $Z = 0$, $g_{\rm ext}$ rises slightly between $|Z| < 100$ pc and $|Z| > 150$ pc, so MOND+EFE predicts a near-zero or slightly negative vertical shift ($\Delta\tilde{v}_{\rm rms} = -0.010$ to $-0.000$). Under TEP, screening tracks the local baryonic density $\rho_b(|Z|)$, which falls by a factor of $\sim 3$ over the same height interval, predicting a positive vertical shift ($+0.038$ to $+0.066$). The strictly disjoint environmental DiD ($+0.055, +0.079, +0.088$ across $2$–$16$ kAU, $\chi^2_3 = 1.00$–$2.17$ for TEP versus $5.11$–$6.60$ for MOND+EFE RAR), the equal-distance six-channel-degrouped RVS-spectroscopic diagnostics ($+0.119 \pm 0.051$, $p_{\rm 1s} = 0.0083$ in $180$–$450$ pc; $+0.122 \pm 0.054$, $p_{\rm 1s} = 0.0118$ in $200$–$450$ pc), the exact 1:1 $(\ln d, \ln M, \ln s)$ caliper-matched contrasts ($+0.130 \pm 0.065$, $p_{\rm 1s} = 0.0227$ all-$\tilde{v}$ Huber; $+0.114 \pm 0.056$, $p_{\rm 1s} = 0.0187$ bound core), the mass-model-free Kepler velocity invariant ($+0.038 \pm 0.023\,\mathrm{km\,s^{-1}}$, $p_{\rm 1s} = 0.0512$), and the spectroscopic metallicity split (metal-poor thicker-disk $1.255$ versus metal-rich thin-disk $1.143$) all exhibit the positive environmental ordering predicted by TEP.
- Cross-scale Solar System and exoplanet consistency: Gaia DR4 independently verifies deep screening at $g \sim 10^{-6}$–$10^{-1}\,\mathrm{m\,s^{-2}}$ across 194,141 Solar System transits ($G$-detrended ratio $0.96$–$1.03$, $|a_{\rm anom}| \le 8.43 \times 10^{-12}\,\mathrm{m\,s^{-2}}$ out to $96.2$ AU, excluding naive $n = 2$ inward extrapolation of $4.34 \times 10^{-10}\,\mathrm{m\,s^{-2}}$ by $>50\times$ and corroborating Paper 36's localization of the outer Solar System domain boundary beyond $r \gtrsim 150$–$250$ AU) and 4,177 astrometric exoplanet orbits (no detected matched-$|Z|$ GOF excess, $p = 0.297$). Explicit 6-element Keplerian force-injection recovery across ten Solar System benchmarks ($2.6$–$96.2$ AU, Step 037) confirms that even after $92.7\%$–$99.0\%$ orbital-element absorption, Gaia DR4 sets a formal 95% confidence upper limit $|a_{\rm anom}| < 2.12 \times 10^{-12}\,\mathrm{m\,s^{-2}}$ (excluding naive $n = 2$ inward extrapolation by $204\times$).

### 7.3 Reconciling DR3 and DR4 Amplitudes and Ambient Shear Calibration

Two quantitative calibration points deserve explicit discussion. First, the DR3 Paper 13 headline linear median excess ($\tilde{v}_{\rm sat} = 1 + \alpha_{\rm sat} = 1.366$) is larger than the DR4 bright RV-confirmed `mass_flame_spec` RMS ratio ($1.176$ overall; $1.113$ for $d < 450$ pc). As documented in Section 4.4, these numbers are not contradictory: Paper 13 normalized medians over $50$–$270$ AU for lower-mass stars ($M \approx 1.2\,M_\odot$) without RV confirmation, whereas Steps 033 and 035 normalize over $s < 1$ kAU for higher-mass RVS stars ($M_{\rm spec} \approx 2.1\,M_\odot$) with scale-free RV confirmation and 3D perspective subtraction. Second, in the two-branch embedded PDE operator, the uncalibrated Paper 0/13 Solar-circle ambient value ($u_0 = 0.1629$, $k = 0$) fits the deeper `strat50k` sample ($\chi^2_{\rm cov} = 5.33$, Table 4.3) but overpredicts the denser bright midplane sample ($1.302$ versus $1.176$, Table 4.6). Introducing a single calibrated midplane normalization $u_{\rm mid} = 0.35$ at $|Z| = 47$ pc with the Paper 13 DR3 vertical exponent $p = 1/2$ fixed ($k = 1$) brings the strictly disjoint 9-bin comparison to $\chi^2 = 3.95$ ($p = 0.862$) and $7.48$ ($p = 0.485$) inside $d < 450$ pc; evaluated at thicker-disk heights ($|Z| \approx 180$–$250$ pc), $u_0(|Z|) = 0.35\,[\rho_b(|Z|)/\rho_b(47\,\mathrm{pc})]^{1/2}$ drops naturally to $\sim 0.16$–$0.20$, bridging the deeper `strat50k` sample and the bright midplane sample under one field. Step 037 confirms this transfer directly out of sample: calibrating $\hat{u}_{\rm mid} = 0.315$ solely on local midplane binaries ($|Z| < 100$ pc, $d < 200$ pc) predicts all three disjoint held-out $|Z|$ strata with $k = 0$ free parameters ($\chi^2_3 = 0.02$, $p = 0.999$ versus Newtonian $\chi^2_3 = 18.15$, $p = 4.1 \times 10^{-4}$) and predicts $1.255$ (observed $1.255$) on the independent `strat50k` RV sample. Step 038 unifies both limits analytically via the coupled Milky Way quadrature screening law $u_{\rm eff}(|Z|) = [u_{\rm kin}^2 + u_\rho^2\,\rho_b(|Z|)/\rho_b(0)]^{1/2}$ ($u_{\rm kin} = 0.16291$ fixed from Paper 0/13's radial Galactic kinetic flux equation and $\hat{u}_\rho = 0.450$ cross-validated between Northern and Southern Galactic hemispheres), achieving $\chi^2_9 = 6.85$ ($p = 0.553$) and 15-bin 2D $\chi^2_{14} = 12.11$ ($p = 0.597$) while recovering the exact Paper 0/13 floor $u_{\rm kin} = 0.1629$ as $\rho_b \to 0$. Note explicitly that this formulation couples the embedded binary two-branch PDE solution to an empirical Galactic baryonic-density prescription; deriving the exact local midplane normalization from a fully self-consistent 3D Milky Way baryonic-plus-halo scalar-field solver (e.g., extending Llinares, Mota & Winther 2014) remains a clear theoretical next step.

### 7.4 Limitations and Remaining Observational Priorities

Three clear frontiers define the next-stage observational programme. First, bulk per-transit downloads from the ESA DataLink `EPOCH_ASTROMETRY` service remain subject to post-release HTTP 500 errors and timeouts; consequently, transit-level epoch analysis (Section 5) is currently validated on the 12-source prerelease fixture, and Step 014 shows that full-archive orbital searches will require joint 2D $(\alpha^*, \delta)$ Keplerian plus shear fits rather than 1D AL periodograms. Second, while DPAC's `nss_acceleration_astro` catalog targets bright stars ($G \lesssim 18$) with a $14.1\,\mu\mathrm{as\,yr^{-2}}$ floor ($4.8 \times 10^4\times$ above wide-binary orbital curvature), extending our 1,884-QSO proper-motion-derived acceleration sensitivity ($3.30\,\mu\mathrm{as\,yr^{-2}}$) across the full $G < 20$ quasar catalog and performing direct epoch-level acceleration fits across multi-decade Gaia+DR5 baselines will push time-domain sensitivity toward individual wide-binary orbital curvature. Third, while Gaia DR4 confirms deep solar screening out to Eris ($r = 96.2$ AU) and Sedna ($r = 85.3$ AU, $a = 488$ AU) and rules out naive $n = 2$ inward extrapolation by $204\times$ even after 6-element orbital absorption, directly sampling the predicted $r \sim 300$–$1{,}500$ AU outer-heliospheric onset window requires deeper trans-Neptunian discovery surveys (Rubin/LSST) combined with Gaia DR4-anchored stellar occultation astrometry.

### 7.5 Systematic Controls Matrix

Table 7.1 summarizes the primary Gaia DR4 and frozen DR3 systematic controls executed across the analysis pipeline.

| Control | Systematic Tested | Observed Outcome |
| --- | --- | --- |
| DR4 RV confirmation + 200-repeat sky shuffle (Steps 028, 033) | $R_{\rm chance\_align}$ circularity & chance pairs | $\ge 99.1\%$ / $\ge 96.5\%$ purity; intermediate-$R$ contrast $+0.344$ ($p < 0.0005$) |
| DR4 `mass_flame_spec` evolutionary masses (Steps 033, 035) | Empirical photometric MLR prior | $\beta_{\rm MLR} = 0.484 \pm 0.009$ ($N = 9{,}302$); RMS ratio $1.184$ raw / $1.176$ 3D persp.-corr. |
| Exact 3D spherical perspective subtraction (Step 035) | Geometric radial-velocity projection | Reduces raw $1.203$ to $1.176$ ($p < 0.0003$) |
| Explicit distance shells (Step 035) | Distance-mismatch bias ($d < 450$ vs $\ge 450$ pc) | $1.115$ ($d < 200$ pc, $p = 0.007$); $1.084$ ($200$–$450$ pc); $1.113$ ($d < 450$ pc, $p < 0.0003$) |
| Full 4-table DR4 NSS veto (Step 035) | Unresolved inner multiples & $4''$ triples | $1.176$ all $d$ ($p < 0.0003$); $1.118$ for $d < 450$ pc ($p = 0.0020$); 7-cut purity $1.199$ |
| Truncated low-velocity core $\tilde{v} < 1.5$ + 30-model triple grid (Steps 035, 037) | High-velocity tail & undetected triples | Obs $1.119$–$1.132$ vs Newton $1.002$, max triple grid $1.018$ ($\chi^2_5 = 34.20$, $p = 2.2\times 10^{-6}$) |
| Radial vs. tangential conservation & $\gamma$ angle (Step 035) | Unbound flybys / tidal stripping | $R_{\rm rad} = 1.177$, $R_{\rm tan} = 1.174$ ($R_{\rm rad}/R_{\rm tan} = 1.003$, $\gamma$ KS $p = 0.478$) |
| Fixed angular separation $\theta \in [20'', 80'']$ (Step 035) | Gaia scan-law / angular-scale artifacts | RMS ratio $1.165$ ($p = 0.0037$) at matched $\theta$ |
| Mass-split $g_N$ collapse (Step 035) | Separation-only vs acceleration-scale transition | $s_{\rm trans}$ shifts $6.5 \to 8.6$ kAU; common $g_N$ curve $\chi^2_3 = 0.96$ ($p = 0.811$) |
| Symmetric Hwang et al. (2022) eccentricity gradient (Step 033) | Inner thermal $\to$ outer superthermal orbits | Worsens Newton ($\chi^2_{\rm cov} = 42.10$); improves TEP ($\chi^2_{\rm cov} = 12.34$) |
| Strictly `source_id`-disjoint 9-bin joint fit (Step 035) | Cross-channel overlap & MOND+EFE | TEP ($k=1$) $\chi^2 = 3.95$ ($p = 0.862$) vs Newton $35.64$, MOND Std $26.85$, RAR $9.78$ |
| Equal-distance ($200$–$450$ pc) RV $\|Z\|$ diagnostic (Steps 035, 036) | Opposite-sign MOND+EFE vs TEP & midplane dust | 5-ch RVS-spec $+0.120 \pm 0.053$ ($p = 0.0147$); mass-free $\Delta v\sqrt{s}$ $+0.037\,\mathrm{km\,s^{-1}}$ ($p=0.055$) |
| Deep `ap_xp` FLAME & 5-ch multiplicity/SB2 veto (Step 036) | RVS brightness cut, $<4''$ triples, SB2s, & triple rate | $N=4{,}354$; mult $10.17\%$ in vs $8.17\%$ out ($p=0.143$); vetoed $1.185$ (12-fold $1.196$, bound core $1.132$) |
| Hemisphere, main-sequence, & metallicity consistency (Step 036) | Scan-law, stellar evolution, & $[\mathrm{M/H}]$ bias | N/S $1.163$/$1.206$; MS-only $1.158$; rich/poor $1.143$/$1.255$; 9-bin TEP $\chi^2=10.03$ ($p=0.263$) vs Newton $54.79$ ($\Delta\mathrm{AIC}=+42.8$) |
| Out-of-sample $u_{\rm mid}$ transfer & star independence (Step 037) | Parameter overfitting & star overlap $S_1\cap S_2$ | Midplane $\hat{u}_{\rm mid}=0.315 \to k=0$ held-out $\chi^2_3=0.02$ ($p=0.999$) vs Newton $18.15$; $\|S_1\cap S_2\|=0$ stars |
| Uniform $G<14.5$ & live $100$–$250$ kAU 6-ch degrouping (Step 038) | Magnitude cut asymmetry & wide-field triples/groups | $N=6{,}240$ ($<100$ kAU) RMS $1.190$; $<250$ kAU Jacobi $1.174$; 6-ch mult $14.64\%$ in vs $12.16\%$ out ($p=0.119$) |
| Tail-immune core & 20-cell triple $\times e(s)$ forensics (Step 038) | Boufourou (2026) eccentricity-triple pseudo-signal | Huber $1.145$, IQM $1.153$, $\tilde{v}<1.25$ $1.086$ vs 20-cell max Huber $1.059$ ($\chi^2_{\rm cov}\ge 38.94$) |
| 1:1 caliper $\|Z\|$ & 10,848-system 9/15-bin 2D fit (Step 038) | Covariate mismatch & RAR MOND+EFE degeneracy | $180$–$450$ pc $\|Z\|$ $+0.119\pm 0.051$ ($p_{\rm 1s}=0.0083$); caliper $+0.130$/$+0.114$; Quadrature TEP $\chi^2_9=6.85$ vs RAR $27.01$ ($p=0.0014$, $\Delta\mathrm{AIC}_9=+18.2$) |
| Bright QSO proper-motion census (Step 034) | Coherent extragalactic shear artifact | $3.30\,\mu\mathrm{as\,yr^{-2}}$ across 1,884 QSOs; $\|b\|$ Spearman $p = 0.703$; $0.0292\%$ accel in 5.37M `qso_candidates` |
| Solar System + exoplanet screened controls (Steps 015–018) | High-$g$ screening & Paper 36 boundary | SSO $G$-ratio $0.96$–$1.03$ ($\|a_{\rm anom}\| \le 8.43\times 10^{-12}$, naive $n=2$ excluded $>50\times$); exoplanet GOF $p = 0.297$ |
| Frozen DR3 baseline scrambles & covariance refits (Paper 13) | Catalog noise & bin autocorrelation | 10,000 scrambles $p = 10^{-4}$; AR(1)/GP $\chi^2_\nu = 0.97$–$1.01$; 5-bin $\|Z\|$ $p = 0.50 \pm 0.03$ |

## 8. Conclusion

Applying 66-month Gaia DR4 astrometry, radial velocities, spectroscopically informed FLAME evolutionary masses, and five-channel non-single-star catalogs to the wide-binary transition establishes a coherent weak-field empirical pattern. Confirming physical binaries solely via scale-free DR4 radial velocities and parallaxes (calibrated by 200-repeat local sky-shuffle controls to $\ge 96.5\%$–$99.1\%$ purity) breaks proper-motion selection circularity and shows directly that intermediate-$R_{\rm chance\_align}$ outer pairs carry genuine high-velocity wide binaries ($+0.344$ RMS contrast, $p < 0.0005$). Across 3,973 five-channel-vetoed RV-confirmed binaries with exact 3D spherical perspective subtraction and FLAME masses (Step 036), outer wide binaries ($s \ge 10$ kAU) exceed inner pairs ($s < 1$ kAU) by an RMS velocity ratio of $1.185$ ($p < 0.0003$; $1.196$ under twelve simultaneous purity cuts; $1.132$ in the $\tilde{v} < 1.5$ low-velocity core). The excess is isotropic between radial and tangential sky-plane components ($R_{\rm rad}/R_{\rm tan} = 1.003$, $\gamma$-angle KS $p = 0.478$), persists at fixed angular separation ($\theta \in [20'', 80'']$: $1.165$, $p = 0.0037$) and within narrow distance shells ($1.135$ at $d < 200$ pc; $1.125$ at $200$–$450$ pc), shows statistical consistency across Galactic hemispheres, main-sequence cuts, and metallicity splits, and collapses across low- and high-mass binaries onto a single transition in internal acceleration $g_N = GM/s^2$ ($\chi^2_3 = 0.96$, $p = 0.811$) near $g_t = 3.40 \times 10^{-10}\,\mathrm{m\,s^{-2}}$. Empirical 66-month five-channel multiplicity is not elevated in wide binaries ($10.17\%$ inner versus $8.17\%$ outer, Fisher $p = 0.143$), and expanding uniformly to $G_{\max} < 14.5$ across all separations with live $100$–$250$ kAU wide-field degrouping against 1,221,272 Gaia DR4 field stars (Step 038, $N = 6{,}240$ six-channel-degrouped binaries; combined six-channel incidence $14.64\%$ inner versus $12.16\%$ outer, $p = 0.119$) raises the outer-to-inner RMS ratio to $1.190$ ($1.174$ at $<250$ kAU; Huber M-estimator $1.145$; interquartile mean $1.153$; $\tilde{v} < 1.25$ bound core $1.086$). Neither a 30-model hidden-triple completeness grid marginalized over Gaia DR4's detection floors ($\max R_{\rm core} = 1.018$ versus observed $1.132 \pm 0.026$, $\chi^2_5 = 34.20$, $p = 2.2 \times 10^{-6}$; Step 037) nor a 20-model Boufourou (2026) long-period ($6$–$1{,}000$ yr) triple $\times$ eccentricity-gradient evasion grid (maximum Huber ratio $1.059$ versus $1.145$ observed, $\chi^2_{\rm cov} \ge 38.94$, $p < 2.5 \times 10^{-7}$; Step 038) can reproduce the observed core distribution.

Joint model selection and out-of-sample cross-prediction distinguish the TEP environmental screening operator from both Newtonian gravity and tested MOND+EFE prescriptions. In the strictly star-disjoint ($|S_1 \cap S_2| = 0$ shared stars) 9-bin comparison combining the 6-bin $g_N$ curve with the 3-bin matched Galactic-$|Z|$ environmental differential ($8{,}673$ systems, Step 036), the 1-parameter 3D-Galactic TEP PDE ($u_{\rm mid} = 0.35$, DR3-fixed $p = 1/2$) yields $\chi^2 = 10.03$ ($8$ dof, $p = 0.263$, $\Delta\mathrm{AIC} = 0.0$), outperforming Newtonian gravity ($\chi^2 = 54.79$, $\Delta\mathrm{AIC} = +42.8$), Standard-$\nu$ MOND+EFE ($\chi^2 = 40.22$, $\Delta\mathrm{AIC} = +28.2$), Newtonian plus 20% triples ($\chi^2 = 27.20$, $\Delta\mathrm{AIC} = +17.2$), and McGaugh RAR MOND+EFE ($\chi^2 = 17.30$, $\Delta\mathrm{AIC} = +5.3$). Crucially, calibrating the ambient shear solely on the local midplane ($\hat{u}_{\rm mid} = 0.315$ at $|Z| < 100$ pc, $d < 200$ pc; Step 037) predicts three strictly disjoint held-out $|Z|$ strata with $k = 0$ free parameters at $\chi^2_3 = 0.02$ ($p = 0.999$) versus Newtonian $\chi^2_3 = 18.15$ ($p = 4.1 \times 10^{-4}$), transfers directly to the independent deep `strat50k` RV sample ($1.255$ predicted versus $1.255$ observed), and matches the positive equal-distance and 1:1 $(\ln d, \ln M, \ln s)$ caliper-matched six-channel-degrouped vertical $|Z|$ shifts ($+0.119 \pm 0.051$, $p_{\rm 1s} = 0.0083$ in $180$–$450$ pc; $+0.120 \pm 0.053$, two-sided $p = 0.0295$ in $200$–$450$ pc five-channel RVS; caliper Huber $+0.130 \pm 0.065$, $p_{\rm 1s} = 0.0227$; bound-core caliper $+0.114 \pm 0.056$, $p_{\rm 1s} = 0.0187$; mass-free Kepler invariant $+0.038 \pm 0.023\,\mathrm{km\,s^{-1}}$), opposite in sign to MOND+EFE. Across the enlarged 10,848-system strictly disjoint dataset ($6{,}240$ six-channel-degrouped plus $4{,}608$ zero-overlap environmental binaries, Step 038), 1-parameter coupled Milky Way quadrature TEP ($u_{\rm eff}(|Z|) = [u_{\rm kin}^2 + u_\rho^2\rho_b(|Z|)/\rho_b(0)]^{1/2}$ with fixed Paper 0/13 $u_{\rm kin} = 0.1629$ and split-hemisphere cross-validated $\hat{u}_\rho = 0.450$) achieves 9-bin $\chi^2 = 6.85$ ($8$ dof, $p = 0.553$; $7.18$, $p = 0.518$ for DR3 $p = 1/2$ TEP) and 15-bin 2D $(g_N \times |Z|)$ $\chi^2 = 12.11$ ($14$ dof, $p = 0.597$), strongly favored over Newtonian gravity ($\chi^2_9 = 74.00$, $\Delta\mathrm{AIC}_9 = +65.1$), Standard-$\nu$ MOND+EFE ($\chi^2_9 = 58.26$, $\Delta\mathrm{AIC}_9 = +49.4$), Newtonian plus 20% triples ($\Delta\mathrm{AIC}_9 = +12.6$, $\Delta\mathrm{AIC}_{15} = +20.2$), and McGaugh RAR MOND+EFE ($\chi^2_9 = 27.01$, $p = 0.00140$, $\Delta\mathrm{AIC}_9 = +18.2$; $\Delta\mathrm{AIC}_{15} = +8.3$).

Orthogonal Gaia DR4 controls confirm the screened high-acceleration and extragalactic limits across six orders of magnitude in $g_N$: 1,884 clean bright quasars yield an inferred proper-motion-derived acceleration sensitivity of $3.30\,\mu\mathrm{as\,yr^{-2}}$ with no Galactic-latitude trend; 194,141 per-transit orbital residuals across 752 Solar System bodies out to Eris ($r = 96.2$ AU) and Sedna ($a = 488$ AU, observed at $r = 85.3$ AU) remain flat at $G$-detrended ratios of $0.96$–$1.03$ with an orbital-absorption-corrected 95% upper limit of $|a_{\rm anom}| < 2.12 \times 10^{-12}\,\mathrm{m\,s^{-2}}$ (excluding naive $n = 2$ inward extrapolation by $204\times$, with no intrusion of the Paper 36 domain boundary inside $100$ AU); and 4,177 astrometric exoplanet orbits ($0.2$–$3$ AU) show no detected matched Galactic-$|Z|$ goodness-of-fit excess ($p = 0.297$). Extending the validated 12-source stellar epoch-astrometry pipeline (Section 5) to full-archive 2D Keplerian fits once bulk DataLink `EPOCH_ASTROMETRY` access stabilizes—alongside a fully self-consistent 3D Milky Way scalar-field solver—will provide direct per-transit orbital-phase tests of this four-channel Gaia DR4 framework.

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

## Data Availability & Reproducibility

            This work follows open-science practices. All results are fully reproducible from raw data
            using the documented pipeline. All numerical results, figures, and statistics are generated by deterministic
            Python scripts processing real observational data from the Gaia DR4 archive, with manuscript claims injected directly from pipeline outputs.

            *Note:* Gaia DR4 was publicly released on 2 December 2026. The stratified Gaia DR4 wide-binary
            validation pipeline (Steps 000–002 and Block Ib Steps 026–032), the expanded bright RV-confirmed and
            spectroscopic-mass validation (Step 033, 21,924 pairs joined with `gaiadr4.ap_rvs` and
            `gaiadr4.nss_acceleration_astro`, `nss_two_body_orbit`,
            `nss_non_linear_spectro`, and `nss_resolved_pair`), the multi-model
            acceleration-domain and conservation validation (Step 035, 2,798 RV-confirmed
            `mass_flame_spec` binaries with exact 3D perspective subtraction and strictly
            deduplicated cross-channel covariance), the deep FLAME-mass expansion and partner-matched five-channel
            66-month multiplicity/SB2 audit (Step 036, 4,354 RV-confirmed binaries; 3,973 five-channel-vetoed, joined with
            `gaiadr4.ap_xp`, `gaiadr4.nss_resolved_pair`, `gaiadr4.rvs_two_body_orbit`, and
            `gaiadr4.all_source_rvs`), the predictive-closure, star-level independence,
            30-model hidden-triple completeness, continuous $\rho_b$ versus $|g_{\rm ext}|$, and Solar System
            6-element orbital-absorption injection suite (Step 037), the uniform $G_{\max} < 14.5$ all-separation
            expansion, live 100–250 kAU wide-field degrouping across 1,221,272 Gaia DR4 field stars ($N = 6{,}240$
            six-channel-degrouped binaries; $10{,}848$ disjoint systems), coupled Milky Way quadrature screening 15-bin
            2D $(g_N \times |Z|)$ surface fit, and 20-model estimator-forensics control (Step 038), the live 66-month extragalactic QSO proper-motion census
            and DPAC selection audit (Step 034, 1,884 clean bright QSOs and 1,966,371 `vari_agn`
            sources), and the live Solar System and exoplanet screening
            pipelines (Block III Steps 015–019, covering 276,921 fitted SSOs, 194,141 per-transit residuals, and
            9,581 DR4 exoplanet candidate hosts) have been executed end-to-end on real 66-month Gaia DR4 archive
            data using vendored frozen PDE response tables (`data/theory/`), while the per-transit
            stellar epoch-astrometry code path (Steps 010–014) is validated on the 12-source June 2026 prerelease
            fixture pending ESA DataLink stability. No data is fabricated or synthesised.

### Repository & Code

        **GitHub Repository:** github.com/matthewsmawfield/TEP-DR4

        The repository contains a deterministic, version-controlled analysis pipeline for Gaia DR4 wide-binary
        kinematics, extragalactic proper-motion bounds, prerelease epoch-astrometry validation, Solar System
        residuals, and exoplanet orbital controls.

#### Repository Structure

TEP-DR4/
├── data/                  # Gaia DR4 catalogs, processed data, vendored PDE tables
│   ├── raw/               # Original Gaia data (auto-downloaded via ADQL)
│   ├── interim/           # Intermediate processing outputs
│   ├── processed/         # Cleaned binary samples and epoch time series
│   └── theory/            # Vendored frozen PDE response tables + SHA256 MANIFEST
├── logs/                  # Execution logs
├── results/
│   ├── outputs/           # JSON/CSV analytical outputs
│   └── figures/           # PNG figures
├── scripts/
│   ├── steps/             # Sequential analysis pipeline (39 steps)
│   │   ├── step_000_catalog_ingestion.py
│   │   ├── step_001_sample_selection.py
│   │   ├── step_002_kinematic_analysis.py
│   │   ├── step_003_screening_test.py
│   │   ├── step_004_sample_characterization.py
│   │   ├── step_005_environment_test.py
│   │   ├── step_006_audit_analysis.py
│   │   ├── step_007_supplemental_controls.py
│   │   ├── step_008_injection_recovery.py
│   │   ├── step_009_advanced_diagnostics.py
│   │   ├── step_010_epoch_ingestion.py
│   │   ├── step_011_epoch_residual_analysis.py
│   │   ├── step_012_epoch_coherence_test.py
│   │   ├── step_013_epoch_proper_time_test.py
│   │   ├── step_014_epoch_diagnostics.py
│   │   ├── step_015_solar_system_ingestion.py
│   │   ├── step_016_solar_system_screening.py
│   │   ├── step_017_exoplanet_ingestion.py
│   │   ├── step_018_exoplanet_timing_test.py
│   │   ├── step_019_solar_system_diagnostics.py
│   │   ├── step_020_referee_hardening.py
│   │   ├── step_021_mond_comparison.py
│   │   ├── step_022_newtonian_forward_model.py
│   │   ├── step_023_claim_consistency_audit.py
│   │   ├── step_024_manuscript_figures.py
│   │   ├── step_025_mixture_bias_simulation.py
│   │   ├── step_026_selection_function_correction.py
│   │   ├── step_027_second_moment_screening.py
│   │   ├── step_028_rv_confirmation.py
│   │   ├── step_029_matched_environmental_onset.py
│   │   ├── step_030_orbital_forward_control.py
│   │   ├── step_031_embedded_response_forward.py
│   │   ├── step_032_environmental_forward_control.py
│   │   ├── step_033_expanded_rv_and_spectroscopic_calibration.py
│   │   ├── step_034_dr4_epoch_acceleration_census.py
│   │   ├── step_035_multimodel_dr4_validation.py
│   │   ├── step_036_deep_dr4_apxp_multiplicity_and_z_test.py
│   │   ├── step_037_predictive_closure_and_completeness.py
│   │   ├── step_038_decisive_dr4_degrouping_and_2d_test.py
│   │   └── run_all_steps.py       # Master pipeline runner
│   └── utils/                     # Shared analysis utilities
├── site/
│   └── components/                # HTML manuscript source
└── requirements.txt               # Python dependencies

### Data Provenance

| Data Source | Provider | Access Method | Release Date | DOI/URL |
| --- | --- | --- | --- | --- |
| Gaia DR4 (full release) | ESA/Gaia/DPAC | Gaia Archive ADQL | 2 December 2026 | Gaia DR4 |
| Gaia DR4 epoch astrometry | ESA/Gaia/DPAC | Gaia Archive ADQL | 2 December 2026 | DR4 epoch data |
| Gaia DR4 radial velocities | ESA/Gaia/DPAC | Gaia Archive ADQL | 2 December 2026 | DR4 RVs |
| DR4 epoch prerelease (12 sources) | ESA/Gaia/DPAC | ESA FTP (VOTable BINARY2) | 26 June 2026 | DR4 prerelease |
| Spectroscopic metallicities & masses | ESA/Gaia/DPAC (`gaiadr4.ap_rvs`) | Gaia Archive ADQL (Step 033) | 2 December 2026 | DR4 RVS APs |
| XP FLAME masses & evolutionary stages | ESA/Gaia/DPAC (`gaiadr4.ap_xp`) | Gaia Archive ADQL (Step 036) | 2 December 2026 | DR4 XP APs |
| RVS two-body orbits & SB2 flags | ESA/Gaia/DPAC (`gaiadr4.rvs_two_body_orbit`, `gaiadr4.all_source_rvs`) | Gaia Archive ADQL (Step 036) | 2 December 2026 | DR4 RVS & NSS |

        **Note:** The pipeline downloads real Gaia DR4 archive tables automatically via IVOA TAP/ADQL queries during Steps 000, 015, 017, 033, 034, 035, 036, and 038, caching parquet files locally under `data/raw/` and `data/processed/` for deterministic offline reruns.

#### DR4 Prerelease Validation

        The DR4 epoch astrometry prerelease (12 sources, 26 June 2026) is automatically downloaded
        and ingested by Step 010 as a pipeline validation fixture. The prerelease data is stored
        locally in `data/raw/dr4_prerelease/` and processed to
        `data/processed/dr4_prerelease_epoch_astrometry.parquet`. The epoch analysis
        chain (Steps 010-014) runs end-to-end on this fixture, performing:

- 5-parameter astrometric model fitting using Gaia scan geometry (Step 011)
- Cross-source coherence testing for TEP temporal shear signatures (Step 012)
- Quadratic drift (temporal shear) measurement with screening environment comparison (Step 013)
- Orbit-system Lomb-Scargle periodogram for shear-induced secular drift (Step 014)

The 12-source sample is a pipeline validation fixture, not a scientifically representative
        sample. Fitted parallaxes match ESA catalog values to within 6%, confirming the model
        implementation is correct. The full DR4 release provides approximately $10^6$ QSOs and
        $2 \times 10^9$ sources for statistically powerful TEP tests.

### Reproduction Instructions

#### Quick Start (Full Reproduction)

# 1. Clone repository
git clone https://github.com/matthewsmawfield/TEP-DR4.git
cd TEP-DR4

# 2. Install dependencies
pip install -r requirements.txt
npm install --prefix site

# 3. Run complete pipeline (requires Gaia DR4 data)
python scripts/steps/run_all_steps.py

# 4. Build manuscript
npm run build:markdown --prefix site

#### Running Individual Blocks

python scripts/steps/run_all_steps.py --block ingestion             # Block 0: Ingestion
python scripts/steps/run_all_steps.py --block widebinary            # Block I: Wide binaries
python scripts/steps/run_all_steps.py --block stratified_validation # Block Ib: Steps 026-038
python scripts/steps/run_all_steps.py --block epoch                 # Block II: Epoch & QSOs
python scripts/steps/run_all_steps.py --block solarsystem           # Block III: SSO & exoplanets
python scripts/steps/run_all_steps.py --block hardening             # Block IV: Hardening
python scripts/steps/run_all_steps.py --step 031                    # Single step
python scripts/steps/run_all_steps.py --continue-on-error           # Continue on error

#### System Requirements

| Component | Minimum | Recommended |
| --- | --- | --- |
| CPU | 8 cores | 14+ cores |
| RAM | 16 GB | 32+ GB |
| Storage | 20 GB | 50+ GB (epoch astrometry) |
| Runtime | ~15–45 minutes end-to-end (live Gaia DR4 TAP ingestion + Monte Carlo forward controls; <3 minutes from cached parquet tables) |  |

### Software Versions

- **Python** 3.11+ (tested with 3.13)
- **NumPy** 1.24+
- **SciPy** 1.10+
- **Pandas** 2.0+
- **Astropy** 5.0+
- **Astroquery** 0.4.6+ (Gaia Archive ADQL access)
- **Matplotlib** 3.7+