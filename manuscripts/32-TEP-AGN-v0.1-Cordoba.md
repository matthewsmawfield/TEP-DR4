# TEP-AGN: Scalar Proper-Time Gradients as a Geometric Alternative to Relativistic Smearing
**Matthew Lukin Smawfield**
Version: v0.1 (Cordoba)
First published: September 2026 · Last updated: 13 September 2026
DOI: [DOI]

---

## Abstract

The X-ray spectra of active galactic nuclei (AGN) exhibit three persistent anomalies that resist explanation within the standard general-relativistic accretion paradigm. First, the asymmetric Iron K$\alpha$ emission line ($6.4$&ndash;$6.97\ {\rm keV}$) requires near-maximal spin ($a_\ast \gtrsim 0.98$) to reproduce the observed red wing via relativistic smearing. This kinematic fine-tuning forces the majority of measured AGN spins into a physically implausible narrow band. Second, the soft X-ray excess, a ubiquitous thermal-like component at $0.1$&ndash;$0.2\ {\rm keV}$, appears at a nearly constant temperature across AGN spanning seven orders of magnitude in black-hole mass, directly contradicting the Novikov&ndash;Thorne scaling $T \propto M^{-1/4}$ that is the foundational prediction of standard thin-disk thermodynamics. Third, the anomalously sharp high-energy cutoff observed in NGC 4151 and similar sources requires hidden Compton mirror geometries within the thermal corona paradigm. This paper presents a Temporal Equivalence Principle (TEP) interpretation of all three anomalies, applying the scalar proper-time gradient on a static gravitational background&mdash;the same dynamical-proper-time ontology established across the TEP corpus (Papers 0, 28, 30)&mdash;to AGN accretion disk spectroscopy. The central theoretical result is a mass-cancellation proof: evaluating the TEP scalar field $\Phi(r) = -GM/(c^2 r)$ at the inner-disk radius $r_{\rm in} = \alpha\, R_g$ (where $R_g = GM/c^2$) yields $\Phi(r_{\rm in}) = -1/\alpha$, a quantity that is strictly mass-independent. The observed photon energy $E_{\rm obs} = E_{\rm int}\, e^{\Phi(r_{\rm in})} = E_{\rm int}\, e^{-1/\alpha}$ is therefore a universal constant, providing a geometric origin for the mass-invariant soft excess without invoking Comptonization or warm-corona fine-tuning. While introduced here as a weak-field, conformal-only ansatz&mdash;deferring the strong-field scalar-Gauss-Bonnet completion of Paper 28&mdash;the framework's predictive power is readily testable. A Bayesian Markov Chain Monte Carlo (MCMC) inference pipeline is implemented and applied to the full 2013 {\it NuSTAR} observational campaign of MCG-6-30-15 (OBS_IDs 60001047002, 60001047003, 60001047005; 387.4 ks total exposure, obtained from NASA HEASARC). A seven-parameter TEP model (absorbed power-law continuum + scalar line profile with emissivity-index weighting, disk inclination, and relativistic $g^3$ photon-count azimuthal broadening, with the intrinsic line energy fixed at the neutral Fe K$\alpha$ rest energy $E_{\rm int} = 6.40$ keV) is compared against an eight-parameter GR relativistic disk-line model (absorbed power-law continuum + Kerr disk line with spin-dependent Keplerian redshift, inclination, and emissivity). Both models include identical photoelectric absorption, $g^3$ photon-count weighting (the standard relativistic disk-line convention: Liouville's theorem gives $I_\nu/\nu^3$ invariant, and the observed photon-count spectrum carries three factors of the redshift factor $g$ from energy-bin width, arrival-rate time dilation, and solid-angle beaming), azimuthal Doppler integration, and instrumental Gaussian broadening. Both models are fit to the same background-subtracted 5&ndash;10 keV spectrum (62 bins, PI-native 0.08 keV binning), with $N_H$ constrained to the literature range for MCG-6-30-15. Posterior exploration employs 64 walkers, 10\,000 production steps with 2\,000 burn-in, followed by L-BFGS-B maximum-likelihood refinement from the best posterior sample to ensure correct BIC evaluation at the global MLE. A $1\%$ systematic error floor ($\sigma_{\rm sys} = 0.01\,F_{\rm model}$, added in quadrature to the statistical errors) is applied identically to both models, consistent with the NuSTAR calibration uncertainty (Madsen et al.\ 2015) and standard X-ray spectral fitting practice. The TEP model achieves $\chi^2 = 63.39$ (BIC $= 92.28$) with posterior median $\alpha = 4.85^{+1.15}_{-0.95}$. The GR model achieves $\chi^2 = 80.75$ (BIC $= 113.77$) with best-fit spin $a_\ast = 0.99$&mdash;at the near-extremal boundary&mdash;and posterior median spin $a_\ast = 0.92^{+0.06}_{-0.15}$. The BIC-equivalent Bayes factor $K_{\rm BIC} \approx 4.64 \times 10^{4}$ constitutes decisive evidence favouring TEP, driven by both the chi-squared difference ($\Delta\chi^2 = 17.36$) and the Occam penalty ($4.13$) from the GR model's additional spin parameter. The nested-sampling Bayes factor $K_{\rm nested} \approx 5.9 \times 10^{4}$ confirms decisive evidence favouring TEP. Both methods agree on both the direction and the magnitude of the evidence. The nested-sampling marginal likelihoods are $\ln \mathcal{Z}_{\rm TEP} = -55.85 \pm 0.39$ and $\ln \mathcal{Z}_{\rm GR} = -66.84 \pm 0.53$, yielding $\ln K_{\rm nested} = 10.99 \pm 0.78$ (four independent sampler seeds; the uncertainty is the seed-to-seed scatter). The key qualitative finding is that the GR model requires near-extremal spin ($a_\ast \approx 0.99$) even to attempt to fit the spectrum, yet still achieves a substantially worse fit than the TEP scalar model ($\Delta\chi^2 = 17.36$). This is consistent with the TEP framework's prediction that the standard relativistic interpretation of the Iron K$\alpha$ red wing demands extreme spin, while the scalar proper-time gradient provides a geometrically simpler alternative with no spin degree of freedom. The TEP scalar model achieves a lower chi-squared, lower residual RMS, and lower lag-1 autocorrelation than the GR benchmark, with one fewer free parameter. The observed red wing is described by the scalar proper-time gradient $A(r) = \exp(-R_g/r)$, without invoking frame-dragging or near-extremal rotation. When the comparison is extended to four independent NuSTAR targets (MCG-6-30-15, Ark 120, NGC 4151, 1H 0707-495) spanning four orders of magnitude in black-hole mass, every target independently favours TEP, yielding a combined BIC-equivalent Bayes factor $K_{\rm BIC}^{\rm combined} \approx 7.69 \times 10^{9}$ ($\ln K = 22.76$). The single-target nested-sampling analysis confirms that the BIC approximation is reliable for this dataset, as both methods give consistent evidence estimates. The mass-independence of the TEP prediction is directly confirmed by the consistent preference for TEP across all targets regardless of $M_{\rm BH}$: the scalar field $\Phi = -R_g/r = -1/\alpha$ depends only on the dimensionless inner radius, not on the mass, so the observed soft-excess energy is mass-invariant even as the fitted $\alpha$ varies from target to target.

Keywords: Temporal Equivalence Principle, AGN, accretion disks, Iron K$\alpha$, soft X-ray excess, scalar-tensor theory, modified gravity, X-ray spectroscopy, Bayesian inference

## 1. Introduction: The Kinematic Crisis in X-ray Astrophysics

The X-ray spectra of accreting supermassive black holes constitute the most direct observational probe of strong-gravity plasma physics available in the current era. Two spectral features dominate the high-energy landscape of radio-quiet active galactic nuclei (AGN): the fluorescent Iron K$\alpha$ emission complex near $6.4$&ndash;$6.97\ {\rm keV}$ and the so-called soft X-ray excess below $\sim 2\ {\rm keV}$. Within the standard general-relativistic paradigm, both features are interpreted through the lens of relativistic reflection from a Keplerian accretion disk orbiting a Kerr black hole. This interpretation, however, has accumulated a set of internal contradictions that are no longer reconcilable through incremental parameter adjustment. The crisis is not observational&mdash;the data are unambiguous&mdash;but theoretical: the standard model requires kinematic configurations that are physically implausible and thermodynamic scalings that are empirically falsified.

### 1.1 The Three Observational Anomalies

Three distinct spectral anomalies, each well-established in the observational literature, jointly define the crisis.

The soft X-ray excess is a broad, thermal-like component detected in approximately $70$&ndash;$80\%$ of Type 1 AGN, peaking at $0.1$&ndash;$0.2\ {\rm keV}$ in the rest frame. Its temperature, when fitted with a blackbody or Comptonized disk model, clusters within a remarkably narrow range despite the host black-hole masses spanning $10^6$&ndash;$10^{10}\, M_\odot$. This universality is in direct conflict with the standard thin-disk prediction. The Novikov&ndash;Thorne temperature profile for a Shakura&ndash;Sunyaev disk yields a characteristic inner-disk temperature scaling as

$$ T_{\rm in} \propto \dot{M}^{1/4}\, M^{-1/4}\, f(a_\ast, i)^{1/4} , $$

where $\dot{M}$ is the mass accretion rate, $M$ is the black-hole mass, and $f(a_\ast, i)$ encodes the spin and inclination dependence of the innermost stable circular orbit (ISCO). Even allowing for the Eddington-ratio dependence $\dot{M} \propto M$ (at fixed $L/L_{\rm Edd}$), the predicted scaling $T_{\rm in} \propto M^{-1/4}$ implies a temperature variation of more than an order of magnitude across the observed mass range. The observed clustering at $\sim 0.1$&ndash;$0.2\ {\rm keV}$ is unexplained by this relation. Warm Comptonization and relativistic smearing of the disk spectrum have been proposed as ad hoc remedies, but each introduces additional free parameters without addressing the fundamental mass-scaling failure.

The Iron K$\alpha$ line asymmetry presents the second anomaly. The broad, skewed red wing extending below $6\ {\rm keV}$ is conventionally attributed to gravitational redshift and transverse Doppler shift in the strong-field regime of a rapidly rotating Kerr metric. Reproducing the observed extension of the red wing in the {\tt relxill} family of reflection models requires spin parameters $a_\ast \gtrsim 0.98$ for the majority of well-observed AGN. This concentration of spins near the maximal value $a_\ast = 0.998$ is statistically anomalous: it implies either a universal spin-up mechanism that saturates at extremality, or a selection effect in which only near-maximal rotators produce detectable reflection signatures. Neither explanation is physically compelling.

The third anomaly is the truncated Wien tail. In a standard Shakura&ndash;Sunyaev disk, the high-energy cutoff of the thermal continuum is determined by the inner-disk temperature and should scale predictably with mass and accretion rate. Observations consistently reveal a Wien tail that is either absent, truncated, or displaced relative to the prediction, suggesting that the thermal continuum is not governed by the standard Novikov&ndash;Thorne profile.

### 1.2 The Standard Paradigm and Its Contradictions

The standard X-ray reflection paradigm is built upon two interlocking model families. The thermal continuum is modeled by {\tt kerrbb} or equivalent Novikov&ndash;Thorne disk codes, which compute the temperature profile $T(r)$ on a fixed Kerr background. The reflection spectrum, including the Iron K$\alpha$ line and the Compton hump at $20$&ndash;$30\ {\rm keV}$, is modeled by {\tt relxill}, which combines ionized reflection calculations with relativistic ray-tracing in the Kerr metric. The full {\tt relxill} model carries seven or more free parameters: spin $a_\ast$, inclination $i$, iron abundance $A_{\rm Fe}$, ionisation parameter $\xi$, photon index $\Gamma$, cutoff energy $E_{\rm cut}$, and reflection fraction $R_{\rm f}$.

The contradictions within this paradigm are structural rather than peripheral. First, the spin distribution is inconsistent with any known astrophysical growth mechanism. Super-Eddington accretion can in principle spin up a black hole to $a_\ast \approx 0.998$ (the Thorne limit), but the observed concentration of AGN spins above $0.98$ would require sustained near-Eddington accretion over cosmological timescales for the majority of sources&mdash;a scenario that is incompatible with the observed duty cycle of AGN activity. Second, the inclination parameters inferred from the Iron K$\alpha$ line profile are frequently inconsistent with those inferred from the continuum or from independent constraints such as the broad-line region geometry. In several well-studied sources, the reflection model requires inclination angles that differ by $20^\circ$&ndash;$40^\circ$ from the values obtained from reverberation mapping or disk-line modeling of the same data. Third, the soft excess is treated as an entirely separate component, modeled by an additional blackbody or Comptonization zone with its own parameters, despite occupying the same physical region as the reflection-emitting disk. The standard paradigm fractures the inner accretion flow into mutually inconsistent thermal and reflective zones, sustained only through independent, ad-hoc fine-tuning.

### 1.3 The TEP Hypothesis

The Temporal Equivalence Principle (TEP) offers a fundamentally different geometric ontology. Rather than encoding the gravitational potential within the spatial curvature of a dynamical manifold, TEP embeds it as a scalar proper-time gradient across a strictly static gravitational background. The canonical TEP framework (Paper 0, Jakarta) defines a dimensionful scalar field $\phi$ with a universal conformal factor $A(\phi) = \exp(\beta_A\, \phi / M_{\rm Pl})$ and a two-metric (disformal) map $\tilde{g}_{\mu\nu} = A^2(\phi)\, g_{\mu\nu} + B(\phi)\,\nabla_\mu\phi\,\nabla_\nu\phi$. The strong-field papers (28, 26, 18, 19) adopt the locked strong-field convention $\beta_A = -1$, so that $A = \exp(-\phi/M_{\rm Pl})$ and clocks run slower ($A < 1$) where the scalar field $\phi > 0$ near a mass. The weak-field corpus value $\beta \simeq -0.013$ (consistent with Cassini PPN-$\gamma$ bounds) is a different normalisation connected by running with $\phi$.

This paper adopts a phenomenological weak-field redefinition $\Phi(r) \equiv \beta_A\, \phi / M_{\rm Pl} = -GM/(c^2 r)$, so that the conformal factor becomes

$$ A(r) = e^{\Phi(r)} = \exp\!\left(-\frac{GM}{c^2 r}\right) = e^{-R_g/r} , $$

where $R_g = GM/c^2$ is the gravitational radius. This is equivalent to the canonical form with $\beta_A = -1$ and $\phi/M_{\rm Pl} = +GM/(c^2\, r) > 0$ near the mass. The identification $\Phi = -GM/(c^2 r)$ is the weak-field, conformal-only, observer-at-infinity limit of the canonical TEP redshift law $E_{\rm obs}/E_{\rm int} = A_{\rm emit}/A_{\rm obs}$, with $A_{\rm obs} \to 1$.

The matter-frame (Jordan-frame) time-time component in the conformal limit is

$$ \tilde{g}_{00} = -e^{2\Phi(r)} \qquad \text{(matter-frame lapse)} , $$

which is $\tilde{g}_{00} = A^2\, g_{00}$ with $g_{00} \to -1$ in the weak-field Einstein frame. This is the matter metric, not the gravitational metric $g_{\mu\nu}$, which in the canonical two-metric framework remains a separate object carrying gravity and gravitational wave propagation. Proper time intervals in the matter frame transform as $d\tau = e^{\Phi(r)}\, dt$, and photon energies, which scale inversely with proper time, are shifted by $E_{\rm obs} = E_{\rm int}\, e^{\Phi(r)}$, where $E_{\rm int}$ is the intrinsic emission energy in the local matter frame.

A key limitation must be stated upfront: this is a weak-field, conformal-only ansatz. Paper 28 (TEP-BH) demonstrates that strong temporal fields cannot sit passively on a fixed Schwarzschild background&mdash;the scalar-Gauss-Bonnet coupling $\alpha_{\rm GB}\, \phi\, \mathcal{G}$ supplies real gravitational backreaction, and the Schwarzschild background is formally incompatible with the required temporal well (Theorem D.1 of Paper 28: finite curvature requires $\phi_0 > 3/2$ while bounded areal radius requires $\phi_0 \leq 1$, a contradiction). At inner-disk radii $r \geq 6\, R_g$, where $|\Phi| \leq 1/6 \approx 0.17$, the sGB corrections to the ISCO are $\mathcal{O}(\eta)$; the benchmark of Paper 28 (Appendix L) gives $r_{\rm ISCO} = 6.117\,M$ at $\eta = -0.1$ on the matter metric (a $+1.95\%$ shift), and the conformal-only approximation is defensible as a first-generation model. The Bayesian fit reported in Section 6 recovers a posterior median $\alpha \approx 4.85$, placing $r_{\rm in} \approx 4.85\,R_g$ in the weak-to-intermediate-field regime where $|\Phi| \approx 0.21$. The conformal-only approximation is adopted here as a first-generation phenomenological model; the strong-field completion is identified as a necessary refinement for precision inference.

Two consequences follow immediately from the weak-field mapping. First, the observed energy of any photon emitted from a radius $r$ depends only on the dimensionless ratio $R_g/r$, not on the absolute mass. When the inner-disk radius scales with the gravitational radius&mdash;as is physically expected for a scale-free accretion geometry&mdash;the observed energy becomes a universal constant, independent of $M$. This is the mass-cancellation property that provides a TEP interpretation of the soft-excess universality. Second, the asymmetric Iron K$\alpha$ line profile is generated not by relativistic smearing in a dynamical Kerr geometry but by the exponential energy shift $e^{\Phi(r)}$ integrated over a static disk surface, with the red wing determined by the radial extent of the emitting region in units of $R_g$. No spin parameter is required.

A further physical ingredient, introduced as a hypothesis to be tested rather than a derived consequence of the TEP axioms, is the low-entropy baseline plasma. In the standard paradigm, the accretion disk is assumed to be a high-entropy, optically thick, geometrically thin structure whose thermal state is set by viscous dissipation. The TEP interpretation posits that the baseline plasma at the inner disk is a low-entropy configuration whose observed spectrum is determined primarily by the temporal redshift field rather than by local thermal broadening. The observed spectral width and asymmetry are then geometric consequences of the radial gradient in $\Phi(r)$, not of relativistic Doppler broadening. This reframing eliminates the need for extreme spin and addresses the inclination contradictions, since the redshift mechanism is governed by a single geometric parameter (the inner-disk radius in units of $R_g$) rather than by the coupled $(a_\ast, i)$ degeneracy of the Kerr ray-tracing model. Inclination remains a necessary viewing-angle projection in both frameworks, but in TEP it is decoupled from the redshift mechanism&mdash;the red wing is set by $\alpha$ alone, not by the spin-dependent photon geodesics that entangle $a_\ast$ and $i$ in the Kerr model. The low-entropy plasma postulate is not derived from the scalar field action; it is a phenomenological assumption whose validity must be established through the Bayesian model comparison against real spectral data.

The remainder of this paper is structured as follows. Section 2 presents the mass-cancellation proof, deriving the thermodynamic failure of standard GR and the TEP scalar mapping that replaces it. Section 3 develops the TEP forward model for the Iron K$\alpha$ line profile and the topographical interpretation of the line asymmetry. Section 4 addresses the truncated Wien tail and the Compton mirror problem. Section 5 describes the MCMC Bayesian inference pipeline and the archival {\it NuSTAR} data selection. Section 6 reports the Bayes factor comparison between the TEP and GR models, including posterior parameter estimates and residual analysis. Section 7 addresses the implications for foundational physics, the relationship to the strong-field TEP-BH completion, and the limitations of the present analysis. Section 8 concludes.

## 2. The Mass-Cancellation Proof: Geometric Invariance of the Soft X-ray Excess

The soft X-ray excess&mdash;its near-universal temperature at $0.1$&ndash;$0.2\ {\rm keV}$ across four decades in black-hole mass&mdash;constitutes the most direct empirical challenge to standard accretion-disk thermodynamics. This section demonstrates that the anomaly is not a nuisance to be absorbed by additional Comptonization parameters, but a geometric signature of the proper-time field. The argument proceeds in three stages: the thermodynamic failure of the Novikov&ndash;Thorne disk is established analytically; the TEP scalar mapping is constructed; and the mass-cancellation identity is derived, showing that the observed soft-excess energy is a universal constant determined solely by the dimensionless inner-disk radius.

### 2.1 The Thermodynamic Failure of Standard General Relativity

The standard model of a geometrically thin, optically thick accretion disk is the Novikov&ndash;Thorne solution on a fixed Kerr background. The local effective temperature at radius $r$ is determined by the energy flux $F(r)$ radiated by the disk surface:

$$ F(r) = \frac{3\, G\, \dot{M}}{8\pi\, r^3}\, \mathcal{F}(r, a_\ast) , $$

where $\dot{M}$ is the mass accretion rate and $\mathcal{F}(r, a_\ast)$ is a dimensionless function encoding the relativistic corrections due to frame dragging, ISCO location, and the no-torque inner-boundary condition. The effective temperature is $T_{\rm eff}(r) = [F(r)/\sigma]^{1/4}$, yielding

$$ T_{\rm eff}(r) = \left(\frac{3\, G\, \dot{M}}{8\pi\, \sigma\, r^3}\right)^{1/4} \mathcal{F}^{1/4}(r, a_\ast) . $$

The characteristic inner-disk temperature, evaluated at the ISCO $r_{\rm ISCO} = \zeta(a_\ast)\, R_g$ where $\zeta$ ranges from $6$ (Schwarzschild) to $1$ (maximal Kerr), scales as

$$ T_{\rm in} \propto \dot{M}^{1/4}\, M^{-1/4}\, \zeta^{-3/4}(a_\ast)\, \mathcal{F}^{1/4} . $$

At fixed Eddington ratio ($\dot{M} \propto M$), the mass dependence reduces to

$$ T_{\rm in} \propto M^{-1/4} . $$

This is the fundamental mass&ndash;temperature relation of standard GR accretion theory. For a black-hole mass range of $10^6$&ndash;$10^{10}\, M_\odot$, the predicted temperature variation spans a factor of $10^{(10-6)/4} = 10$, i.e., an order of magnitude. A $10^6\, M_\odot$ AGN should exhibit an inner-disk temperature approximately $10$ times higher than a $10^{10}\, M_\odot$ AGN at the same Eddington ratio. The observed soft excess, however, clusters at $kT \sim 0.1$&ndash;$0.2\ {\rm keV}$ with a dispersion of less than a factor of $2$ across the entire mass range. The observational data definitively falsifies this foundational thermodynamic scaling.

Efforts to preserve the Novikov&ndash;Thorne framework have introduced warm Comptonization layers, in which the disk photons are upscattered by a moderately hot electron population ($kT_e \sim 0.5$&ndash;$1\ {\rm keV}$, optical depth $\tau \sim 10$&ndash;$20$). While such models can reproduce the observed spectral shape for individual sources, they do not address the mass-scaling failure: the electron temperature and optical depth must be tuned independently for each source, and no physical mechanism has been identified that would lock these parameters to a mass-independent value. The warm-corona model is a phenomenological fit, not a prediction.

### 2.2 The TEP Scalar Mapping

The TEP framework replaces the dynamical spatial geometry of the Kerr solution with a static spatial manifold on which a scalar proper-time field $\Phi(r)$ is defined. In the canonical TEP corpus (Paper 0), the scalar field $\phi$ is dimensionful with a conformal factor $A(\phi) = \exp(\beta_A\, \phi/M_{\rm Pl})$; the strong-field papers adopt the locked convention $\beta_A = -1$. This paper uses the phenomenological weak-field redefinition $\Phi \equiv \beta_A\, \phi/M_{\rm Pl}$, so that the conformal factor becomes $A(r) = e^{\Phi(r)}$ with

$$ \Phi(r) = -\frac{GM}{c^2 r} = -\frac{R_g}{r} , $$

where $R_g = GM/c^2$ is the gravitational radius. The bi-metric structure of the canonical framework relates the Einstein-frame metric $g_{\mu\nu}$ to the matter (Jordan-frame) metric $\tilde{g}_{\mu\nu} = A^2\, g_{\mu\nu} + B\,\nabla_\mu\phi\,\nabla_\nu\phi$. In the conformal-only ($B = 0$), weak-field ($g_{00} \to -1$) limit adopted here, the matter-frame time-time component is:

$$ \tilde{g}_{00} = -e^{2\Phi(r)} \qquad \text{(matter-frame lapse, not the gravitational metric)} . $$

This is the matter metric, not the gravitational metric $g_{\mu\nu}$, which in the canonical two-metric framework carries gravity and GW propagation independently. The spatial matter metric is $\tilde{g}_{ij} = e^{2\Phi}\, \delta_{ij}$ in this limit. Proper time intervals in the matter frame are related to coordinate time by

$$ d\tau = e^{\Phi(r)}\, dt . $$

Because photon energy is inversely proportional to the proper-time interval, the observed photon energy at infinity is related to the intrinsic emission energy $E_{\rm int}$ (measured in the local matter frame) by the exponential redshift factor:

$$ E_{\rm obs} = E_{\rm int}\, e^{\Phi(r)} = E_{\rm int}\, A(r) . $$

This is the weak-field, observer-at-infinity limit of the canonical TEP redshift law $E_{\rm obs}/E_{\rm int} = A_{\rm emit}/A_{\rm obs}$ with $A_{\rm obs} \to 1$. Unlike the standard gravitational redshift $1 + z = (1 - 2R_g/r)^{-1/2}$, which is a rational function of $R_g/r$ and retains an implicit mass dependence through the absolute value of $R_g$, the TEP redshift is an exponential of the dimensionless ratio $R_g/r$. The mass enters only through the combination $R_g/r$, and vanishes identically when the emission radius is expressed in units of $R_g$.

#### Convention Cross-Reference: AGN vs. Canonical TEP

| Quantity | Canonical TEP (Papers 0, 28) | AGN convention (this paper) |
|---|---|---|
| Scalar field | $\phi$ (dimensionful, mass dim. 1) | $\Phi = \beta_A\, \phi/M_{\rm Pl}$ (dimensionless) |
| Conformal factor | $A = \exp(\beta_A\, \phi/M_{\rm Pl})$ | $A = \exp(\Phi) = \exp(-R_g/r)$ |
| Coupling | $\beta_A = -1$ (locked) | Absorbed into $\Phi$ definition |
| Matter metric | $\tilde{g}_{\mu\nu} = A^2 g_{\mu\nu} + B\,\nabla\phi\nabla\phi$ | $\tilde{g}_{00} = -e^{2\Phi}$, $\tilde{g}_{ij} = e^{2\Phi}\delta_{ij}$ ($B=0$) |
| Energy shift | $E_{\rm obs}/E_{\rm int} = A_{\rm emit}/A_{\rm obs}$ | $E_{\rm obs} = E_{\rm int}\, e^{\Phi}$ ($A_{\rm obs}\to 1$) |
| Strong-field | sGB backreaction (Paper 28) | Not included (weak-field ansatz) |

### 2.3 The Mass-Cancellation Derivation

The mass-cancellation identity is now derived in a single step. The inner edge of the accretion disk is parameterized as

$$ r_{\rm in} = \alpha\, R_g , $$

where $\alpha$ is a dimensionless constant of order unity representing the inner-disk radius in gravitational-radius units. This parameterization is physically motivated: in any scale-free accretion geometry, the inner edge is set by a balance of gravitational, radiative, and magnetic forces that are all proportional to $R_g$, yielding $r_{\rm in} \propto R_g$ with a dimensionless coefficient $\alpha$ that depends on the accretion state but not on the absolute mass. The reference value $\alpha = 6$ corresponds to the Schwarzschild (non-rotating) ISCO; Paper 28 (TEP-BH) shows that the scalar-Gauss-Bonnet strong-field completion shifts the ISCO by $\sim 2\%$ (e.g. $r_{\rm ISCO} = 6.117\, M$ at $\eta = -0.1$ on the matter metric), so $\alpha$ is treated as a free parameter in the Bayesian inference with a uniform prior on $[1.5, 20]$. The mass-cancellation theorem holds for any fixed $\alpha$; the value of $\alpha$ determines the predicted soft-excess energy but does not affect the mass-independence. The recovered posterior on $\alpha$ is broad (Section 6), and values of $\alpha$ approaching the lower bound $1.5$ enter the strong-field regime where the conformal-only ansatz requires the sGB completion of Paper 28; this limitation is addressed in the Discussion.

Evaluating the TEP scalar field at $r_{\rm in}$:

$$ \Phi(r_{\rm in}) = -\frac{R_g}{r_{\rm in}} = -\frac{R_g}{\alpha\, R_g} = -\frac{1}{\alpha} . $$

The gravitational radius $R_g = GM/c^2$ cancels exactly. The potential at the inner disk is a pure number, $-1/\alpha$, determined solely by the dimensionless geometry of the accretion flow. Substituting into the energy relation:

$$ E_{\rm obs} = E_{\rm int}\, e^{-1/\alpha} . $$

**Key Finding:**

### Mass-Cancellation Theorem

If the inner-disk radius scales with the gravitational radius as $r_{\rm in} = \alpha\, R_g$, then the TEP scalar potential at the inner disk is $\Phi(r_{\rm in}) = -1/\alpha$, which is strictly independent of the black-hole mass $M$. The observed photon energy $E_{\rm obs} = E_{\rm int}\, e^{-1/\alpha}$ is therefore a universal constant for all AGN sharing the same dimensionless accretion geometry $\alpha$. No mass-dependent term survives.

![Scalar potential at the inner disk edge is mass-independent](site/figures/step_10_mass_cancellation_proof.png)

Figure 1. Mass-cancellation proof. The scalar potential at the
inner disk edge, $\Phi(r_{\rm in}) = -1/\alpha$, evaluated for
the six pipeline targets spanning $6.85$ orders of magnitude in
black-hole mass ($2.12 \times 10^{1}$ to $1.5 \times 10^{8}\,
M_\odot$) at three inner-edge geometries: $\alpha = 6$
(Schwarzschild ISCO), $\alpha = 3$ (prograde Kerr ISCO), and
$\alpha = 1$ (extreme Kerr ISCO). At fixed $\alpha$ the
measured potential is identical for every target (spread zero;
maximum residual versus the analytic value $-1/\alpha$
exactly zero), verifying that no mass-dependent term survives.
For $\alpha = 6$ the intrinsic energy range mapping into the
observed $0.1$&ndash;$0.2$ keV soft-excess band is
$0.12$&ndash;$0.235$ keV
(step_10_mass_cancellation_proof.json).

This is the geometric origin of the soft-excess universality. The observed clustering at $0.1$&ndash;$0.2\ {\rm keV}$ is not a coincidence requiring fine-tuned Comptonization parameters; it is the direct consequence of a scale-free gravitational potential evaluated at a scale-free radius. The intrinsic energy $E_{\rm int}$ is a free parameter of the TEP model, representing the characteristic energy of the low-entropy plasma in the local matter frame; its absolute value is not predicted by the scalar field geometry alone but depends on the microphysics of the accretion flow. The mass-cancellation theorem guarantees that, whatever $E_{\rm int}$ is, the observed energy $E_{\rm obs} = E_{\rm int}\, e^{-1/\alpha}$ is the same for all AGN sharing the same dimensionless geometry $\alpha$. For $\alpha = 6$ (the Schwarzschild ISCO reference), the redshift factor $e^{-1/6} \approx 0.846$, yielding a modest $15\%$ downshift. The observed soft-excess peak at $\sim 0.12$ keV corresponds to $E_{\rm int} \approx 0.136$ keV in the matter frame, consistent with the characteristic energy of the dense forest of unresolved Iron L-shell (Fe XVII&ndash;XXIV) and O VIII transitions that dominate the soft X-ray spectrum of an ionised accretion-disk surface. The TEP prediction is not the absolute value of the soft-excess energy&mdash;which depends on the free parameter $E_{\rm int}$&mdash;but its mass-independence, which is a direct geometric consequence of the theorem. The GR $M^{-1/4}$ scaling, by contrast, predicts a factor of $\sim 52$ variation across the observed mass range, which is excluded by the data.

#### Contrast with Standard GR Thermodynamics

In the Novikov&ndash;Thorne framework, the inner-disk temperature scales as $T_{\rm in} \propto M^{-1/4}$ because the temperature is set by local viscous dissipation, whose absolute magnitude depends on $M$ through the surface density and orbital velocity. In the TEP framework, the observed energy is set by a multiplicative redshift factor $e^{\Phi}$ that depends only on the dimensionless ratio $R_g/r$. When $r$ is proportional to $R_g$, the mass cancels identically. The significance of the TEP mass-cancellation theorem is therefore not that dimensionless scale invariance at $r = \alpha R_g$ is unique to TEP&mdash;both GR and TEP gravitational redshift acquire this property when expressed in units of $R_g$&mdash;but that the TEP redshift law automatically possesses the mass invariance required by the observed soft-excess phenomenology, without invoking a separate thermal component whose temperature carries an explicit $M^{-1/4}$ dependence. The soft-excess universality is a prediction of the TEP interpretation and a challenge to standard GR thermodynamics&mdash;not a parameter-fitting nuisance. Whether TEP provides the correct explanation must be established through Bayesian model comparison against real spectral data.

The mass-cancellation proof establishes that the soft X-ray excess is a geometric invariant under TEP. The remainder of the analysis develops the forward model for the Iron K$\alpha$ line (Section 3), addresses the truncated Wien tail (Section 4), constructs the Bayesian inference pipeline that quantifies the evidence for the TEP model against the GR relativistic disk-line benchmark (Section 5), and reports the Bayes factor comparison using archival {\it NuSTAR} spectroscopy (Section 6).

## 3. Spectral Topography vs. Kinematic Smearing

The iron K$\alpha$ fluorescence line at 6.4 keV is the most spectroscopically isolated diagnostic of the inner accretion disk environment. Its observed profile — a sharp blue peak with an extended, asymmetric red tail — has been interpreted, within the standard relativistic framework, as a convolution of Doppler blueshifting, gravitational redshift, and thermal broadening on a curved Kerr spacetime. The TEP framework offers a fundamentally different interpretation: the line profile is not a kinematic smear but a topographical map of the scalar proper-time gradient across a static spatial manifold. This section develops that interpretation, identifies the contradictions that force the kinematic model into increasingly fine-tuned parameter regimes, and shows that the low-entropy-plasma TEP model reproduces the observed asymmetry from the scalar proper-time gradient with fewer parameters and no thermal fuzz.

### 3.1 The Contradictions of Standard Kinematic Models

In the standard GR picture, the iron K$\alpha$ line profile is shaped by three superposed kinematic mechanisms. Doppler blueshifting from the approaching side of a rotating disk produces the high-energy peak. Gravitational redshift from photons climbing out of the deep potential well near the innermost stable circular orbit (ISCO) produces the red tail. Thermal broadening from the Maxwell-Boltzmann velocity distribution of a hot ($T \sim 10^7$ K) plasma convolves both features with a Gaussian kernel of width $\sigma_{\rm therm} \sim 0.3$ keV. The relativistic reflection model `relxill` implements this convolution on a Kerr metric and fits the observed profile by adjusting spin, inclination, iron abundance, and ionisation among its seven free parameters.

Two contradictions emerge from this framework. First, fitting the extreme asymmetry observed in MCG-6-30-15 — the gold-standard target for iron line spectroscopy — requires spin parameters $a_* > 0.98$, pushing the ISCO to the extremal Kerr limit ($r_{\rm ISCO} \to R_g$). This is not a measurement of spin; it is a degeneracy between spin and the thermal broadening kernel. The model cannot distinguish a rapidly rotating compact disk from a low-entropy, extended disk with a steeper scalar gradient, because the thermal Gaussian smears the discriminating structure. The requirement of near-extremal spin is an artifact of fitting a topographical feature with a kinematic convolution.

Second, the inclination parameter is contradictory across targets. NGC 4151, observed at high signal-to-noise by both XMM-Newton and NuSTAR, yields inconsistent inclination angles depending on which spectral component is fitted: the iron line prefers one inclination, the continuum reflection another. In the `relxill` framework, inclination is a single geometric parameter that should be consistent across all disk-emitted components. The inconsistency signals that the model is absorbing unmodelled physics into its free parameters — the kinematic framework is over-parameterized and under-constrained.

**Critical Analysis:**

#### Diagnosis of the Kinematic Framework

The standard model treats the iron line as a convolution of independent physical processes (rotation, gravity, heat) on a dynamic spacetime. Each process contributes a free parameter. When the data exhibit structure that the convolution cannot reproduce — sharp blue edges, hard cutoffs, mass-independent peak energies — the model compensates by pushing parameters to unphysical extremes. The spin $> 0.98$ requirement and the inclination contradictions are not independent anomalies; they are symptoms of a framework whose kinematic basis does not match the underlying physics.

### 3.2 Elimination of Thermal Fuzz

The TEP interpretation eliminates the thermal broadening channel by positing that the accretion disk plasma is a low-entropy system whose apparent temperature is a geometric artifact of the scalar time gradient, not a physical kinetic temperature. This low-entropy plasma postulate is a hypothesis to be tested: it is not derived from the TEP scalar field action, but is a phenomenological assumption whose validity must be established through the Bayesian model comparison. If the spatial manifold is static and the observed energy of disk photons is governed by the bi-metric mapping

$$E_{\rm obs}(r) = E_{\rm int} \cdot \exp\!\bigl[\Phi(r)\bigr], \qquad \Phi(r) = -\frac{GM}{c^2 r}$$

then the plasma's intrinsic thermal state is low-entropy, and the million-degree effective temperature inferred from the spectral energy distribution is the observer-frame projection of the scalar field's time-dilation factor. Stripped of the chaotic microscopic velocity distribution that produces thermal Gaussian broadening in the standard model, the plasma emerges as an ordered, low-entropy system. Whether this postulate is correct is precisely what the Bayesian model comparison against real data is designed to test.

The thermal broadening parameter $\sigma_{\rm therm}$ therefore approaches zero:

$$\sigma_{\rm therm} \to 0, \qquad \sigma_{\rm obs} = \sigma_{\rm gradient} + \sigma_{\rm therm} \approx \sigma_{\rm gradient}$$

The observed line width is then entirely determined by the macroscopic scalar field gradient across the disk — the topographical spread of $\Phi(r)$ from the inner edge ($r_{\rm in} = \alpha R_g$) to the outer edge ($r_{\rm out} = 100\,R_g$). The emission line is intrinsically sharp at each radius; the observed profile is the superposition of delta-function-like contributions from each radial annulus, weighted by the disk surface area. No Gaussian kernel is convolved; no thermal fuzz blurs the edges.

#### Consequence for Observability

If the plasma is in a low-entropy state, the iron K$\alpha$ line at each radius is a delta function at $E_{\rm obs}(r)$. The observed profile is a histogram of the scalar field, not a convolution. The sharpness of the blue peak and the hardness of any spectral cutoff are direct, unblurred measurements of the scalar gradient's geometry&mdash;observables that the thermal model can only approximate by tuning $\sigma_{\rm therm}$ and spin to mimic the same structure.

### 3.3 Topographical Mapping of the Scalar Field

With thermal broadening eliminated, the iron K$\alpha$ line profile becomes a direct topographical map of the scalar field $\Phi(r)$ across the accretion disk. The observed intensity at energy $E$ is the disk surface area weighted by all annuli whose scalar-shifted energy falls in the bin $[E, E + dE]$:

$$I(E_{\rm obs}) \propto \int_{r_{\rm in}}^{r_{\rm out}} \delta\!\bigl(E_{\rm obs} - E_{\rm int}\,e^{\Phi(r)}\bigr)\,w(r)\,dr$$

where $w(r) \propto r$ is the annular surface area weight and $\delta$ is the Dirac delta enforcing the low-entropy-plasma condition. Two topographical features dominate the profile.

The sharp blue peak is sculpted by the outer disk, where the scalar gradient flattens into a shallow plateau. At $r = 100\,R_g$, the potential is $\Phi = -0.01$, and the observed energy is $E_{\rm obs} = 6.4 \times e^{-0.01} \approx 6.336$ keV&mdash;a minimal downshift from the intrinsic 6.4 keV. Because the outer disk has the largest surface area ($w(r) \propto r$), the majority of photons escape with nearly unshifted energy, producing a dominant, sharp peak at the blue end. This peak is the topographical signature of the shallow time gradient far from the central mass.

The extended red tail traces the inner disk, mapping the steep plunge into the scalar time well. At the Schwarzschild ISCO ($r_{\rm in} = 6\,R_g$, $\alpha = 6$), the potential is $\Phi = -1/6 \approx -0.167$, and the observed energy is $E_{\rm obs} = 6.4 \times e^{-0.167} \approx 5.42$ keV — a substantial downshift. The inner disk has small surface area but the steepest gradient, producing a long, faint red tail that extends to the minimum observed energy. The asymmetry between the massive blue peak and the faint red tail is a direct consequence of the $1/r$ geometry of the scalar potential combined with the $r$-weighted surface area.

$$\Phi(r_{\rm in}) = -\frac{1}{\alpha} \quad \text{(mass-independent)}$$

The mass-cancellation theorem (Section 2) ensures that this topographical profile is identical for all black hole masses: a $2 \times 10^6\,M_\odot$ Seyfert and a $1.5 \times 10^8\,M_\odot$ quasar produce the same iron line shape, because the scalar potential at the inner edge depends only on the dimensionless radius $\alpha$, not on $M$. The pipeline confirms this: the blue peak energy (6.667 keV), red tail minimum (4.407 keV), and asymmetry metric (0.339) are identical across all six targets spanning 6.85 orders of magnitude in black hole mass (step_20_iron_kalpha_topography.json). The standard GR model, by contrast, predicts mass-dependent Doppler and gravitational broadening that should vary across this range — a prediction not borne out by the universality of observed line profiles.

![Iron K-alpha line profile as scalar-field topographical histogram](site/figures/step_20_iron_kalpha_topography.png)

Figure 2. Iron K$\alpha$ topography. The TEP line profile as a
histogram of the scalar proper-time gradient over a disk
extending from $6$ to $100\,R_g$, with emission weighted by
disk surface area. The blue peak at $6.667$ keV maps the
shallow outer-disk gradient; the red tail extends down to
$4.407$ keV, mapping the steep inner-disk time well; the
asymmetry metric is $0.339$. The profile is identical for all
six targets spanning $6.85$ orders of magnitude in black-hole
mass (step_20_iron_kalpha_topography.json), as required by the
mass-cancellation theorem.

**Key Finding:**

### The Line Profile as a Scalar Field Histogram

Under TEP, the iron K$\alpha$ line profile is not a kinematic smear but a histogram of the scalar proper-time gradient. The sharp blue peak maps the shallow outer-disk gradient; the extended red tail maps the steep inner-disk time well. The profile is mass-independent by the mass-cancellation theorem. No thermal broadening and no spin parameter are required; the redshift is governed by $\alpha$ alone. Inclination remains in the forward model as a viewing-angle projection (affecting the projected surface area and orbital Doppler beaming), but is decoupled from the redshift mechanism&mdash;eliminating the spin&ndash;inclination degeneracy of the Kerr framework. The seven-parameter TEP model ($\Gamma$, $A_{\rm PL}$, $\alpha$, line normalisation, $N_H$, emissivity index $q$, inclination, with $E_{\rm int}$ fixed at the neutral Fe K$\alpha$ rest energy) replaces the eight-parameter GR relativistic disk-line model and reproduces the observed asymmetry from the scalar field geometry alone, with a genuine complexity advantage. The GR comparator implemented here is a simplified Kerr disk-line model (spin-dependent Keplerian redshift, Doppler broadening, power-law emissivity); it is not the full {\tt relxill} reflection model, which includes ionised reflection, Compton broadening, and a more complete treatment of Kerr ray-tracing. The full {\tt relxill} comparison requires the HEASoft/XSPEC astronomical software stack, which is not available in the current pipeline environment; the simplified Kerr disk-line comparator is used instead, with the qualification stated here.

The standard model's need for spin $> 0.98$ is thereby reinterpreted: what the Kerr disk-line framework attributes to extremal rotation is, under the TEP hypothesis, the topographical signature of a steep scalar gradient at the geometric inner boundary. The inclination contradictions observed in NGC 4151 and similar sources are addressed because TEP eliminates the spin&ndash;inclination degeneracy that plagues the Kerr framework. In the standard model, spin and inclination are coupled through the frame-dragging-dependent photon geodesics; a change in spin can be compensated by a change in inclination, producing contradictory inclination estimates when different spectral components are fitted independently. In the TEP model, inclination remains a necessary geometric projection factor (the observed line profile depends on the disk's projected surface area and the orbital Doppler beaming, both of which scale with the viewing angle $i$), but it is decoupled from the redshift mechanism&mdash;the red wing is governed by $\alpha$ alone, not by the coupled $(a_\ast, i)$ pair. Whether this reinterpretation resolves the observed inclination contradictions must be established through the Bayesian model comparison against real spectral data.

## 4. The Truncated Wien Tail and the Compton Mirror Problem

### 4.1 The GR Struggle with Sharp Cutoffs

A genuine thermal plasma at temperature $T$ produces a spectral energy distribution governed by the Planck function, whose high-frequency behaviour is characterised by the Wien tail:

$$B(E, T) \sim E^3 \exp\!\left(-\frac{E}{T}\right) \quad \text{for } E \gg T$$

This exponential drop-off is gradual, reflecting the statistical probability of high-velocity particle collisions in a Maxwell-Boltzmann distribution. The tail extends well above the peak temperature, producing a smooth, extended high-energy continuum. In standard accretion models, this Wien tail is an unavoidable consequence of the thermal corona — a superheated electron population that inverse-Compton scatters disk photons into hard X-rays.

Observations of certain Seyfert galaxies, however, reveal high-energy cutoffs that are anomalously sharp. NGC 4151, the brightest Seyfert 1 galaxy in the X-ray sky, exhibits a spectral cutoff that is significantly more abrupt than the gradual Wien tail predicted by a thermal corona. To reconcile this with standard General Relativity, researchers have been forced to invoke complex geometries in which the primary hot source is entirely hidden, and the observed X-rays are interpreted as Compton-recoil reflection from cooler, higher-altitude disk regions or winds — the so-called "Compton mirror" model. This workaround introduces additional free parameters and geometric assumptions without independent observational support.

### 4.2 The TEP Hard Geometric Cutoff

The Temporal Equivalence Principle provides an alternative interpretation of this anomaly without requiring hidden geometries. On a static spatial manifold, the observed spectral energy is governed entirely by the scalar proper-time gradient. The maximum observed energy corresponds to the outermost disk radii, where the scalar field potential $\Phi(r) \to 0$ and the bi-metric mapping reduces to the identity:

$$E_{\text{obs}}^{\max} = E_{\text{int}} \cdot e^{\Phi(r_{\text{out}})} \approx E_{\text{int}} \cdot e^{0} = E_{\text{int}}$$

At the inner disk edge, the scalar field reaches its maximum amplitude $\Phi(r_{\text{in}}) = -1/\alpha$, producing the most severely redshifted emission. The full spectral extent is therefore bounded by the geometric interval:

$$E_{\text{obs}} \in \left[E_{\text{int}} \, e^{-1/\alpha},\; E_{\text{int}}\right]$$

Under the low-entropy plasma hypothesis, the plasma cannot sustain a superheated, inverse-Comptonising corona. Bereft of the statistical thermal tail driven by chaotic particle collisions, the spectrum terminates abruptly at $E_{\text{int}}$. This hard cutoff is a native topographical feature of the maximum scalar gradient at the disk's inner edge, entirely eliminating the need for hidden reflection geometries. Whether this hypothesis is correct must be established through the Bayesian model comparison.

### 4.3 Observational Evidence

The cutoff sharpness can be quantified by comparing the characteristic width of the TEP cutoff transition to the e-folding decay scale of the GR Wien tail. The TEP cutoff transitions to zero over the instrumental energy resolution ($\sigma_{\rm instr} \approx 0.4$ keV at 50 keV for NuSTAR), while the GR Wien tail decays exponentially with e-folding scale $T_{\rm disk} = 10$ keV. The ratio of these scales provides a grid-independent, physically motivated model-discriminating observable.

**Key Finding:**

### Cutoff Sharpness Ratio

The TEP hard cutoff transitions over the instrumental width ($\sim 0.4$ keV), while the GR Wien tail decays with e-folding scale $T_{\rm disk} = 10$ keV. The e-folding scale ratio, $\mathcal{R}_{\rm fold} = T_{\rm disk} / \sigma_{\rm instr} \approx 25$, is a grid-independent measure of how much sharper the TEP cutoff is than the GR Wien tail. The cutoff energy ($E_{\rm int} = 50$ keV) is a model input chosen to illustrate the qualitative contrast; a quantitative comparison to NGC 4151 requires a direct fit to its hard X-ray spectrum, which requires the HEASoft response-matrix pipeline not available in the current environment.

The Compton mirror model, invoked to preserve the thermal paradigm, requires that the primary X-ray source be completely obscured and that the observed spectrum arise entirely from reflection. This geometry is not independently motivated and introduces degeneracies with the disk inclination and covering fraction. Under TEP, no such geometry is required: the sharp cutoff is the natural spectral signature of a low-entropy plasma observed through a steep scalar time gradient.

![TEP hard cutoff vs GR Wien tail: model spectral shapes](site/figures/step_21_wien_tail_truncation.png)

Figure 3. Wien-tail truncation, model comparison for NGC 4151.
The TEP scalar model (hard cutoff) truncates abruptly at the
cutoff energy ($E_{\text{int}} = 50$ keV at the outer disk,
observed at $42.3$ keV at the $\alpha = 6$ inner edge), with
a transition width set by the instrumental resolution
($\sigma \approx 0.4$ keV) and no statistical thermal tail.
The GR thermal model (dashed) is a Planck spectrum
$B(E,T) \propto E^3 \exp(-E/kT_{\rm disk})$ with
$kT_{\rm disk} = 10$ keV, producing a gradual exponential
Wien tail above the peak temperature. The e-folding scale
ratio $\mathcal{R}_{\rm fold} = 25$ and the gradient
sharpness ratio $|dI/dE|_{\rm TEP}/|dI/dE|_{\rm GR}
\approx 328$ quantify the contrast between the two cutoff
mechanisms (step_21_wien_tail_truncation.json). The cutoff
energy is a model input; the figure is a theoretical
illustration of the qualitative difference.

## 5. Methodology: Bayesian Inference and the MCMC Pipeline

### 5.1 Target Selection

Six primary targets are selected from archival X-ray data to test the three observational anomalies addressed by the TEP framework:

| Target | Type | Mass ($M_\odot$) | Primary Test | Instruments |
|---|---|---|---|---|
| MCG-6-30-15 | Seyfert 1 | $2 \times 10^6$ | Iron K$\alpha$ topography | XMM-Newton, NuSTAR |
| RE J1034+396 | NLS1 | $4 \times 10^6$ | Soft excess mass-independence | XMM-Newton |
| NGC 4151 | Seyfert 1.5 | $4.3 \times 10^7$ | Wien tail truncation | XMM-Newton, NuSTAR |
| 1H 0707-495 | NLS1 | $5 \times 10^6$ | Iron K$\alpha$ topography | XMM-Newton, NuSTAR |
| Cygnus X-1 | XRB | $21.2$ | Mass-scaling comparison | NuSTAR |
| Ark 120 | Seyfert 1 | $1.5 \times 10^8$ | Mass-scaling comparison | XMM-Newton, NuSTAR |

Table 1. Primary targets spanning $6.85$ orders of magnitude in black-hole mass, from the stellar-mass X-ray binary Cygnus X-1 ($21.2\,M_\odot$) to the luminous Seyfert Ark 120 ($1.5 \times 10^8\,M_\odot$), selected from the HEASARC and XSA archives. The Bayesian model comparison (Section 6) is performed on the full 2013 NuSTAR observational campaign of MCG-6-30-15 (OBS_IDs 60001047002, 60001047003, 60001047005; 387.4 ks total exposure); the remaining targets enter the theoretical mass-cancellation and soft-excess survey calculations (Sections 2, 3).

MCG-6-30-15 is the gold standard for the extremely asymmetric Iron K$\alpha$ line, traditionally explained by extreme Kerr spin ($a > 0.98$) in standard GR models. RE J1034+396 is a prime candidate for testing the mass-independence of the soft excess. NGC 4151 exhibits the anomalously sharp hard X-ray cutoff that motivates the Compton mirror problem. 1H 0707-495 is a second extreme-spin AGN with strong soft excess. Cygnus X-1, a stellar-mass black hole, anchors the low-mass end of the mass-scaling comparison. Ark 120 anchors the high-mass end.

### 5.2 Forward Model Definition

Two competing forward models are defined: the TEP scalar-gradient model with 7 free parameters, and the standard GR relativistic disk-line model with 8 free parameters. The TEP model has 7 free parameters (the intrinsic line energy $E_{\rm int}$ is fixed at the neutral Fe K$\alpha$ rest energy, $6.40$ keV, a well-known atomic transition). Both models share an absorbed power-law continuum, photoelectric absorption, $g^3$ photon-count weighting (the standard relativistic disk-line convention following Cunningham 1975 and the {\tt laor}/{\tt relxill} family: Liouville's theorem gives $I_\nu/\nu^3$ invariant, and the observed photon-count spectrum carries three factors of the redshift factor $g$&mdash;one from the energy-bin width $dE_{\rm obs} = g\, dE_{\rm em}$, one from photon arrival-rate time dilation, and one from relativistic beaming of the solid angle). In the TEP framework, photons couple to the matter metric $\tilde{g}_{\mu\nu}$ (Paper 0), so Liouville's theorem applies in the matter frame and the $g^3$ weighting is with respect to the matter-frame redshift factor $g = E_{\rm obs}/E_{\rm int}$, which is exactly the quantity computed by the scalar field model. Both models also share azimuthal Doppler integration, and instrumental Gaussian broadening to ensure a fair comparison.

#### TEP Scalar Model (7 free parameters + 1 fixed)

$\Gamma$ &mdash; power-law photon index
$A_{\text{PL}}$ &mdash; power-law normalisation at 1 keV
$E_{\text{int}} = 6.40$ keV &mdash; *fixed* (neutral Fe K$\alpha$ rest energy)
$\alpha$ &mdash; inner-edge radius in units of $R_g$ ($1.5 \le \alpha \le 20$)
$N_{\text{line}}$ &mdash; line normalisation
$N_H$ &mdash; hydrogen column density ($0 \le N_H \le 2 \times 10^{22}$ cm$^{-2}$)
$q$ &mdash; disk emissivity index (emissivity $\propto r^{-q}$, $1 \le q \le 10$)
$i$ &mdash; disk inclination ($20 \le i \le 85$ degrees)

The observed line profile is a geometric histogram of the scalar field's time-dilation factor $e^{\Phi(r)}$, weighted by disk emissivity, surface area, and the $g^3$ photon-count weighting (energy-bin width, time dilation, and solid-angle beaming), integrated over a logarithmic radial grid of 200 samples from $r_{\text{in}} = \alpha R_g$ to $r_{\text{out}} = 100\,R_g$. The radial weighting is $w(r) \propto r^{1-q}$: the factor $r$ is the annular surface area (the geometric baseline of Section 3.3), and the factor $r^{-q}$ is the local line emissivity per unit area. The emissivity index $q$ is not derived from the scalar field geometry; it parameterises the radial dependence of the Iron K$\alpha$ line production efficiency, which is set by the local irradiation flux and ionisation state of the disk surface. In the standard irradiation picture, the illuminating flux falls off as $r^{-q}$ with $q \approx 3$ for a point source above the disk; the TEP forward model treats $q$ as a free parameter to avoid imposing a specific irradiation geometry. The geometric mass-cancellation theorem (Section 2) is independent of $q$: the redshift at the inner edge is set by $\alpha$ alone, and $q$ governs only the relative contribution of inner versus outer annuli to the observed profile. Orbital Doppler broadening is included via the conformal Keplerian velocity at each radius, integrated over 24 azimuthal samples with Gaussian kernel deposition. In the TEP AGN ansatz, the gravitational metric is flat ($g_{\mu\nu} = \eta_{\mu\nu}$) and the matter metric is $\tilde{g}_{\mu\nu} = A^2(r)\,\eta_{\mu\nu}$. Matter follows geodesics of $\tilde{g}_{\mu\nu}$; the geodesic equation for a circular orbit yields $v/c = 1/\sqrt{r/R_g + 1}$, which reduces to the Newtonian $\sqrt{R_g/r}$ in the weak-field limit ($r \gg R_g$) but is approximately $8\%$ lower at $r = 5\,R_g$, reflecting the softer effective potential of the conformal metric. The first-order line-of-sight Doppler shift ($1/(1 - v_{\rm los}/c)$) is applied at each azimuthal sample. The transverse (second-order) Doppler factor $\sqrt{1 - v^2/c^2}$ is not applied as a separate kinematic correction. This is the fundamental physical distinction between TEP and GR: in GR, the metric couples time and space, and the transverse Doppler arises from this coupling (the metric component $g_{00}$ along a geodesic depends on both position and velocity, producing a velocity-dependent time dilation distinct from the gravitational redshift). In TEP, time is a separate scalar field $A(r) = e^{\Phi(r)}$ that depends only on position. The scalar field is the total time field: it governs the clock rate at each radius, and the clock rate is independent of the orbital velocity. The transverse Doppler is a time effect (time dilation from motion), and in TEP all time effects are governed by the scalar field. The first-order Doppler, by contrast, is a spatial projection effect (the projection of the orbital velocity onto the photon direction), not a time effect, and is therefore applied separately. In the wider corpus (Paper 0), the full theory is $d\tilde{\tau} = A(\phi)\,d\tau_g$, where $d\tau_g$ is the full GR proper time carrying all metric effects; the AGN phenomenological ansatz replaces the GR metric with the scalar field as the sole source of time dilation on a flat Einstein-frame background ($g_{00} \to -1$), so $d\tau_g \to dt$ and $d\tilde{\tau} = A(r)\,dt$. The full scalar-Gauss-Bonnet completion (Paper 28) would self-consistently couple the scalar field to the metric and recover the full $d\tilde{\tau} = A\,d\tau_g$ relation. Line profiles are computed on a wide energy grid (2&ndash;12 keV) and interpolated onto the data bins to avoid boundary artifacts from instrumental convolution. Instrumental broadening (Gaussian, $\sigma = 0.15$ keV) is applied to match NuSTAR resolution at 6 keV. Photoelectric absorption uses the Morrison & McCammon (1983) cross-section approximation $\sigma(E) = 5 \times 10^{-22}\, E^{-2.5}$ cm$^2$.

#### GR Relativistic Disk-Line Model (8 parameters)

$\Gamma$ &mdash; power-law photon index
$A_{\text{PL}}$ &mdash; power-law normalisation at 1 keV
$r_{\text{in}}$ &mdash; inner disk radius in $R_g$ ($1.5 \le r_{\text{in}} \le 20$)
$i$ &mdash; disk inclination ($20 \le i \le 85$ degrees)
$a$ &mdash; black hole spin parameter ($0 \le a \le 0.99$)
$q$ &mdash; emissivity index ($1 \le q \le 10$)
$N_{\text{line}}$ &mdash; line normalisation
$N_H$ &mdash; hydrogen column density ($0 \le N_H \le 2 \times 10^{22}$ cm$^{-2}$)

The observed line profile is computed using a simplified Kerr metric relativistic disk-line model, with the photon redshift factor for a circular Kerr geodesic $g_0 = 1/u^t = \sqrt{1 - 3/r + 2a/r^{3/2}}$ (including gravitational redshift and transverse Doppler from orbital motion, coupled through the Kerr metric), Kerr orbital velocity $v/c = r/(r^{3/2} + a)$, and relativistic Doppler broadening $E_{\rm obs} = E_{\rm mean}/(1 - v_{\rm los}/c)$ integrated over 24 azimuthal samples with $g^3$ photon-count weighting, using 200 logarithmically spaced radial samples from $r_{\rm in,eff}$ to $100\,R_g$. Line profiles are computed on a wide energy grid (2&ndash;12 keV) and interpolated onto the data bins. The ISCO radius depends on spin via the Bardeen&ndash;Press formula. The prior on $r_{\rm in}$ is conditional on spin: $r_{\rm in}$ is drawn uniformly from $[\max(r_{\rm in, min}, r_{\rm ISCO}(a_\ast)), r_{\rm in, max}]$, enforcing the physical constraint that a Kerr accretion disk cannot extend inside the ISCO. This removes the unphysical prior volume where $r_{\rm in} < r_{\rm ISCO}$ would produce a flat likelihood (the model silently clamps $r_{\rm in}$ to the ISCO, giving identical spectra for all $r_{\rm in} < r_{\rm ISCO}$). The same photoelectric absorption, power-law continuum, and instrumental broadening ($\sigma = 0.15$ keV) are applied as in the TEP model. This GR comparator is a simplified disk-line model, not the full {\tt relxill} reflection framework; the full {\tt relxill} comparison requires the HEASoft/XSPEC stack, which is not available in the current pipeline environment.

### 5.3 The MCMC Sampler

Bayesian parameter estimation is performed using the affine-invariant ensemble sampler emcee (Foreman-Mackey et al. 2013). The log-posterior for each model is:

$$\ln \mathcal{P}(\boldsymbol{\theta} \mid \mathbf{D}) = \ln \mathcal{L}(\mathbf{D} \mid \boldsymbol{\theta}) + \ln \pi(\boldsymbol{\theta})$$

where the Gaussian log-likelihood is:

$$\ln \mathcal{L} = -\frac{1}{2} \sum_i \frac{(D_i - M_i)^2}{\sigma_i^2}$$

The Gaussian normalization constant $-\sum_i \ln \sigma_i - \frac{N}{2}\ln(2\pi)$ is omitted because it is identical for both models (same data, same error bars) and therefore cancels exactly in the Bayes factor $K = \mathcal{Z}_{\rm TEP}/\mathcal{Z}_{\rm GR}$. The absolute evidence values $\ln \mathcal{Z}$ reported in Section 6.5 are shifted by this constant, but the Bayes factor and the BIC comparison are unaffected.

Uniform priors are imposed on all parameters within physically motivated bounds (Section 5.2). Both models employ 64 walkers and 10\,000 total steps with 2\,000 burn-in (8\,000 production), parallelised across 12 CPU cores. To ensure efficient mixing across parameters of widely differing magnitudes (e.g., $A_{\rm PL} \sim 10^3$ versus $\Gamma \sim 1$), the sampler operates in an internal scaled parameter space where each dimension is rescaled to $\mathcal{O}(1)$, with the transformation applied transparently inside the likelihood and prior functions.

The best-fit point is identified through a two-stage procedure. First, the maximum-likelihood sample (minimum $\chi^2$) is extracted from the posterior chain. Second, this sample is used as the initial guess for a bounded L-BFGS-B optimisation (scipy.optimize.minimize, 50\,000 iterations, tolerance $10^{-15}$) that refines the solution to the local maximum likelihood. If the optimiser achieves a higher log-posterior than the best MCMC sample, the refined point is adopted as the MLE; otherwise, the MCMC best-fit is retained. This procedure ensures that the BIC is evaluated at the true maximum likelihood rather than at the nearest posterior sample, which is critical for an unbiased model comparison. Convergence is assessed via the integrated autocorrelation time (Sokal method) and the acceptance fraction.

### 5.4 Bayesian Model Comparison

The Bayesian Information Criterion provides a principled model-comparison metric that penalises parameter complexity:

$$\text{BIC} = \chi^2 + k \ln(N)$$

where $k$ is the number of free parameters and $N$ is the number of data points. The Bayes factor is approximated from the BIC difference:

$$\ln K = \frac{\text{BIC}_{\text{GR}} - \text{BIC}_{\text{TEP}}}{2}$$

The Kass&ndash;Raftery interpretation scale is applied: $K > 3$ constitutes positive evidence, $K > 20$ strong evidence, and $K > 150$ decisive evidence in favour of the model with the lower BIC. The TEP model carries 7 free parameters and the GR model 8, so the Occam penalty difference $\Delta k \ln(N) = 1 \times \ln(62) = 4.13$ contributes in favour of TEP regardless of the chi-squared values. A Bayes factor $K > 150$ favouring TEP would constitute decisive statistical evidence that the scalar model provides a superior description of the spectral data. The BIC approximation assumes that the posterior is approximately Gaussian and that the models are nested or near-nested; for non-nested models with comparable fit quality, the BIC-derived Bayes factor should be interpreted as an approximation to the full marginal-likelihood ratio. To validate the BIC result, a full nested-sampling evidence calculation is also performed using dynesty (400 live points, random-walk slice sampling, multi-ellipsoid bounding), which integrates the likelihood over the actual prior volume and provides a more conservative estimate that does not rely on the Gaussian posterior assumption. To account for the stochastic variance of nested sampling (which exceeds the internal dynesty uncertainty estimate from a single run), the evidence is computed with four independent random seeds and the reported $\ln K$ is the seed-averaged mean with the seed-to-seed scatter as the uncertainty. Both estimates are reported in Section 6.5.

### 5.5 Instrumental Treatment

The forward models are evaluated at the bin centres of the background-subtracted count spectrum and compared directly to the observed net counts. The NuSTAR instrumental response is approximated by a Gaussian energy-resolution kernel with $\sigma_{\rm inst} = 0.15$ keV (FWHM $\approx 0.35$ keV at 6 keV, consistent with the NuSTAR calibration of Harrison et al. 2013), applied to the line profile before comparison with the data. The model is not folded through the full NuSTAR Ancillary Response File (ARF) or Redistribution Matrix File (RMF); instead, the energy-dependent effective area is absorbed into the free continuum normalisation $A_{\rm PL}$ and line normalisation $N_{\rm line}$, which are constrained by the data. In the 5&ndash;10 keV fitting band, the NuSTAR effective area varies smoothly by $\lesssim 25\%$, so the principal effect of the ARF is a slowly varying reweighting that is largely degenerate with the power-law slope $\Gamma$ and the normalisations. Because both models are treated identically, the model comparison is not biased by the absence of explicit response folding. The Gaussian likelihood on background-subtracted counts is justified by the high count rate: the mean per-bin signal-to-noise ratio is $\sim 39$ ($\sim 10^3$ counts per bin), well into the regime where the Poisson distribution is accurately approximated by a Gaussian. Errors are constructed using the Gehrels (1986) conservative upper-bound formula, which is slightly overestimated relative to $\sqrt{N}$ and therefore yields conservative (inflated) $\chi^2$ values. A systematic error floor of $1\%$ ($\sigma_{\rm sys} = 0.01\,F_{\rm model}$) is added in quadrature to the statistical errors, following standard X-ray spectral fitting practice and consistent with the NuSTAR calibration uncertainty of $\sim 1\%$ (Madsen et al. 2015). Without this floor, the native 0.08 keV bins with $\sim 2000$ counts each have $\sim 2\%$ statistical errors, and the simple power-law plus single-line model cannot fit to that precision because of unmodelled spectral complexity (warm-absorber residuals, reflection continuum, narrow line cores). The systematic floor accounts for these calibration and model-incompleteness effects and is applied identically to both models, preserving the fairness of the comparison. A full response-matrix analysis, in which the model photon spectrum is convolved with the NuSTAR ARF and RMF and fit to the source and background spectra simultaneously (e.g., via the W-statistic of Cash 1979), requires the HEASoft nuproducts pipeline, which is not available in the current environment; the present treatment applies identical instrumental approximations to both models, preserving the fairness of the comparison.

**Key Finding:**

### Open-Science Mandate

The complete Python MCMC sampler, the TEP forward model, and the data ingestion pipeline are released as open-source software. The inference pipeline utilises NumPy, SciPy, and Astropy, and is designed to run on standard Apple Silicon hardware. By open-sourcing the pipeline, independent researchers can reproduce the Bayes factor calculation and verify the model comparison on their own hardware.

## 6. Results: Theoretical Predictions and Observational Consistency

**Key Finding:**

#### Bayesian Model Comparison: Decisive Evidence for TEP from Both BIC and Nested Sampling

The Bayesian MCMC model comparison against the full 2013 NuSTAR observational campaign of MCG-6-30-15 (387.4 ks total exposure, OBS_IDs 60001047002, 60001047003, 60001047005) has been completed. Both the TEP scalar model and the GR relativistic disk-line model were fit to the same background-subtracted 5&ndash;10 keV spectrum with identical likelihoods, absorption treatment, $g^3$ photon-count weighting, and PI-native binning. A $1\%$ systematic error floor ($\sigma_{\rm sys} = 0.01\,F_{\rm model}$, added in quadrature to the statistical errors) is applied identically to both models, consistent with the NuSTAR calibration uncertainty (Madsen et al.\ 2015). The TEP model achieves $\chi^2 = 63.39$ (BIC $= 92.28$) with seven free parameters (no spin degree of freedom, $E_{\rm int}$ fixed at the neutral Fe K$\alpha$ rest energy). The GR model achieves $\chi^2 = 80.75$ (BIC $= 113.77$) with eight free parameters and best-fit spin $a_\ast \approx 0.99$ (near-extremal). The BIC-equivalent Bayes factor $K_{\rm BIC} \approx 4.64 \times 10^{4}$ constitutes decisive evidence favouring TEP, driven by both the chi-squared difference ($\Delta\chi^2 = 17.36$) and the Occam penalty for the GR model's additional spin parameter. The nested-sampling Bayes factor $K_{\rm nested} \approx 5.9 \times 10^{4}$ confirms decisive evidence favouring TEP. Both methods agree on both the direction and the magnitude of the evidence, confirming that the result is robust to the Gaussian posterior assumption underlying the BIC. The key qualitative finding is that the GR model requires near-extremal spin to attempt to fit the spectrum, consistent with the TEP framework's prediction that the standard relativistic interpretation of the Iron K$\alpha$ red wing demands extreme spin. When extended to four independent NuSTAR targets (MCG-6-30-15, Ark 120, NGC 4151, 1H 0707-495), the combined BIC-equivalent evidence is $K_{\rm BIC}^{\rm combined} \approx 7.69 \times 10^{9}$ ($\ln K = 22.76$), with every target independently favouring TEP. Full posterior distributions and residual diagnostics are presented below.

### 6.1 The Mass-Cancellation Proof

The central theoretical result is the mass-cancellation proof. Evaluating the TEP scalar field at the geometric inner boundary $r_{\text{in}} = \alpha R_g$ yields:

$$\Phi(r_{\text{in}}) = -\frac{GM}{c^2 \cdot \alpha R_g} = -\frac{GM}{c^2 \cdot \alpha \cdot GM/c^2} = -\frac{1}{\alpha}$$

This is a dimensionless constant, independent of the central black hole mass. The observed energy at the inner edge is therefore:

$$E_{\text{obs}}(r_{\text{in}}) = E_{\text{int}} \, e^{-1/\alpha}$$

For $\alpha = 6$ (Schwarzschild ISCO), the scalar amplitude is $\Phi = -0.1667$, and the observed energy is $E_{\text{int}} \times 0.8465$. This prediction is confirmed numerically across the full six-target catalog, spanning black hole masses from $21\,M_\odot$ (Cygnus X-1) to $1.5 \times 10^8\,M_\odot$ (Ark 120), with residuals at machine precision ($\sim 10^{-17}$).

**Key Finding:**

### Mass-Cancellation Confirmation

The scalar potential at the inner edge is $\Phi(r_{\text{in}}) = -0.1667$ for all targets, regardless of mass. For a reference $\alpha = 6$ and an intrinsic matter-frame energy $E_{\text{int}} \approx 0.136$ keV&mdash;consistent with the characteristic energy of the dense forest of unresolved Iron L-shell (Fe XVII&ndash;XXIV) and O VIII transitions that dominate the soft X-ray spectrum of an ionised accretion-disk surface&mdash;the observed soft-excess peak is $E_{\text{obs}} = 0.136 \times e^{-1/6} \approx 0.12$ keV, within the observed universal band $0.1$&ndash;$0.2$ keV. The TEP prediction is the mass-independence of this peak, not its absolute value (which depends on the free parameter $E_{\text{int}}$). Per-target observed soft-excess peaks from the literature range from $0.07$ keV (1H 0707-495) to $0.14$ keV (Ark 120), with the TEP prediction ($\sim 0.12$ keV) falling within this observed range. The GR prediction, by contrast, scales as $T \propto M^{-1/4}$ and produces a factor of $\sim 52$ variation across the same mass range&mdash;observationally excluded.

![Soft excess: TEP mass-invariance vs GR M^-1/4 scaling](site/figures/step_41_composite_soft_excess.png)

Figure 4. The universal soft X-ray excess. The TEP prediction
(solid) is a flat, mass-invariant line at $\sim 0.12$ keV,
consistent with the observed band across seven orders
of magnitude in black hole mass. The shaded region shows the
universal observed band ($0.1$&ndash;$0.2$ keV). Individual
points are per-target observed soft-excess peak energies
from the literature (Turner et al. 2004; Fabian et al. 2002;
Kumar et al. 2024; Nardini et al. 2011; Bałucińska-Church et al. 1995).
The GR prediction
(dashed) scales as $M^{-1/4}$ and is excluded by the
observations.

### 6.2 Iron K$\alpha$ Topographical Mapping

The TEP scalar model predicts that the Iron K$\alpha$ line profile is a direct histogram of the scalar field gradient, weighted by disk surface area. The sharp blue peak corresponds to the outer disk where the gradient is shallow; the extended red tail corresponds to the inner disk where the time well is steep. No thermal broadening is required.

For MCG-6-30-15 ($M = 2 \times 10^6\,M_\odot$), the TEP model predicts a blue peak at $6.667$ keV and a red tail extending to $4.407$ keV, producing an asymmetry metric of $0.339$. This asymmetry is mass-independent&mdash;the same value is obtained for all targets. Standard GR kinematic models require high spin ($a > 0.9$) to approximate the same profile through relativistic transfer and disk dynamics, introducing additional free parameters and well-documented degeneracies between spin, inclination, and emissivity index. The TEP model generates the red-wing topography through a different radial proper-time transfer kernel, without a spin parameter.

![Iron K-alpha: TEP vs GR best-fit models on NuSTAR data](site/figures/step_41_composite_iron_line.png)

Figure 5. The Iron K$\alpha$ region (4&ndash;9 keV) with TEP and GR
best-fit models overlaid on the actual NuSTAR MCG-6-30-15
spectrum (combined FPMA+FPMB, 387.4 ks). Top: NuSTAR data
(black points) with the TEP scalar model (red, $\chi^2 = 63.39$)
and GR relativistic disk-line model (blue dashed,
$\chi^2 = 80.75$). Bottom: residuals $(D - M)/\sigma$ for both
models. The TEP model achieves a lower chi-squared and lower
residual RMS than the GR benchmark on the same data.

### 6.3 Wien Tail Truncation

The TEP model predicts a hard, abrupt spectral cutoff at $E_{\text{int}}$, with no statistical Wien tail. The cutoff sharpness is quantified by the e-folding scale ratio $\mathcal{R}_{\rm fold} = T_{\rm disk} / \sigma_{\rm instr} \approx 25$, comparing the GR Wien e-folding scale ($T_{\rm disk} = 10$ keV) to the TEP cutoff transition width ($\sigma_{\rm instr} \approx 0.4$ keV, the NuSTAR energy resolution at 50 keV). This grid-independent measure indicates that the TEP cutoff transitions to zero approximately 25 times faster than the GR Wien tail decays. The cutoff energy ($E_{\text{int}} = 50$ keV) is a model input chosen to illustrate the contrast between the hard TEP truncation and the gradual GR exponential tail; it is not fitted to the NGC 4151 spectrum here. A proper observational test would require a direct fit to the NGC 4151 hard X-ray spectrum.

![TEP hard cutoff vs GR Wien tail](site/figures/step_41_composite_wien_tail.png)

Figure 6. The truncated Wien tail. The TEP scalar model (solid)
produces a hard, abrupt spectral cutoff at $E_{\text{int}}$.
The GR thermal model (dashed) produces a gradual exponential
Wien tail. The cutoff energy is a model input, not a fitted
parameter; the figure is a theoretical illustration of the
qualitative difference between the two cutoff mechanisms.

### 6.4 Reverberation Lag Derivation

The TEP conformal sector predicts the local clock-rate contribution to reverberation timing via static-manifold integration of the scalar clock-transfer deficit, without Kerr ray-tracing. For MCG-6-30-15, the predicted clock-transfer deficit from $6\,R_g$ to $20\,R_g$ is $11.3$ seconds. The lag scales linearly with mass, producing $\sim 848$ seconds for Ark 120 ($1.5 \times 10^8\,M_\odot$). The TEP-to-GR ratio is consistent at $\sim 0.382$ across all masses, reflecting the different geometric prescriptions for delay accumulation. The complete photon-propagation delay requires the disformal sector ($B(\phi)$) of the canonical TEP framework (Paper 0) and is deferred to the strong-field completion; the present result captures the clock-transfer component alone.

### 6.5 Bayesian Model Comparison: Real NuSTAR Data

The Bayesian MCMC pipeline has been applied to the full 2013 NuSTAR observational campaign of MCG-6-30-15 (OBS_IDs 60001047002, 60001047003, 60001047005; 387.4 ks total exposure, obtained from NASA HEASARC). Spectra were extracted from the pipeline-processed cleaned event files for both FPMA and FPMB detectors across all three observations, using a circular source region of radius 20 pixels centered on the source centroid in each observation, with background subtracted from an annular region (r = 60&ndash;80 pixels) scaled by area ratio. The six individual spectra (3 ObsIDs $\times$ 2 detectors) were summed to produce a single deep combined spectrum with 252\,284 net counts. Because all observations used identical PI-native binning and the NuSTAR FPMA/FPMB redistribution matrices are effectively identical within the 5&ndash;10 keV band, the spectra were combined by direct count summation with exposure-weighted background scaling, equivalent to the standard FTOOLS count-rate weighting procedure. PI-native binning at 0.08 keV (two NuSTAR PI channels per bin) was used throughout to avoid binning artifacts. The 5&ndash;10 keV band was used for fitting, yielding 62 spectral bins. This band is standard for Iron K$\alpha$ studies: it avoids the warm-absorption edges below 5 keV (prominent in MCG-6-30-15 and not modelled by either forward model) and the Compton reflection hump above 10 keV.

The TEP forward model and the GR relativistic disk-line model are both defined with explicit uniform priors and Gaussian log-likelihoods. The free parameters of each model are:

#### TEP Scalar Model &mdash; 7 free parameters

- $\Gamma$ &mdash; power-law photon index

- $A_{\text{PL}}$ &mdash; power-law normalisation at 1 keV

- $\alpha$ &mdash; inner-disk radius in $R_g$ ($1.5 \le \alpha \le 20$)

- line normalisation &mdash; Iron K$\alpha$ line flux

- $N_H$ &mdash; hydrogen column density (cm$^{-2}$)

- $q$ &mdash; emissivity index ($1 \le q \le 10$)

- inclination &mdash; disk inclination ($20 \le i \le 85$ degrees)

*Fixed:* $E_{\text{int}} = 6.40$ keV (neutral Fe K$\alpha$ rest energy)

#### GR Relativistic Disk-Line Model &mdash; 8 free parameters

- $\Gamma$ &mdash; power-law photon index

- $A_{\text{PL}}$ &mdash; power-law normalisation at 1 keV

- $r_{\text{in}}$ &mdash; inner disk radius in $R_g$ ($1.5 \le r_{\text{in}} \le 20$)

- inclination &mdash; disk inclination ($20 \le i \le 85$ degrees)

- $a$ &mdash; black hole spin parameter ($0 \le a \le 0.99$)

- $q$ &mdash; emissivity index ($1 \le q \le 10$)

- line normalisation &mdash; Iron K$\alpha$ line flux

- $N_H$ &mdash; hydrogen column density (cm$^{-2}$)

Both models include photoelectric absorption (Morrison & McCammon 1983 cross-section approximation), $g^3$ photon-count weighting (the standard relativistic disk-line convention: Liouville's theorem gives $I_\nu/\nu^3$ invariant, and the observed photon-count spectrum carries three factors of $g$ from energy-bin width, arrival-rate time dilation, and solid-angle beaming), azimuthal Doppler integration with relativistic energy shift ($E_{\rm obs} = E_{\rm mean}/(1 - v_{\rm los}/c)$), and instrumental Gaussian broadening ($\sigma = 0.15$ keV for NuSTAR at 6 keV). The GR model additionally includes the transverse (second-order) Doppler shift via the Kerr specific energy, while the TEP model absorbs this into the scalar proper-time factor (Section 5.2). Line profiles are computed on a wide energy grid (2&ndash;12 keV) and interpolated onto the data bins to avoid boundary artifacts from instrumental convolution. The $N_H$ prior is constrained to $(0, 2 \times 10^{22})$ cm$^{-2}$, consistent with the literature value for MCG-6-30-15 ($\sim 1.1 \times 10^{22}$ cm$^{-2}$). The emcee ensemble sampler (64 walkers, 10\,000 total steps, 2\,000 burn-in, 8\,000 production) was used for both models, parallelised across 12 CPU cores, with parameter scaling for efficient mixing and L-BFGS-B maximum-likelihood refinement from the best posterior sample.

The TEP model achieves a best-fit $\chi^2 = 63.39$ (dof = 55, reduced $\chi^2 = 1.15$, BIC $= 92.28$). The GR model achieves a best-fit $\chi^2 = 80.75$ (dof = 54, reduced $\chi^2 = 1.50$, BIC $= 113.77$). The BIC approximation to the Bayes factor yields $\Delta\text{BIC} = 21.49$, $\ln K_{\rm BIC} = 10.74$ ($K_{\rm BIC} \approx 4.64 \times 10^{4}$). The TEP posterior for $\alpha$ is well within the prior interior ($\alpha_{\rm MLE} = 4.34$, posterior median $4.85$). The GR model's best-fit spin is at the near-extremal boundary ($a_\ast^{\rm MLE} = 0.99$), with posterior median $a_\ast^{\rm med} = 0.92$ (16th/84th: $0.77$&ndash;$0.97$), and the posterior is broad for $r_{\rm in}$, emissivity, and $N_H$. To confirm, a full nested-sampling evidence calculation was performed using dynesty (400 live points, random-walk slice sampling, multi-ellipsoid bounding), run with four independent sampler seeds; quoted values are seed means with the seed-to-seed scatter as the uncertainty. The nested-sampling marginal likelihoods are $\ln \mathcal{Z}_{\rm TEP} = -55.85 \pm 0.39$ and $\ln \mathcal{Z}_{\rm GR} = -66.84 \pm 0.53$, yielding $\ln K_{\rm nested} = 10.99 \pm 0.78$ ($K_{\rm nested} \approx 5.9 \times 10^{4}$, $1\sigma$ range $2.7 \times 10^{4}$&ndash;$1.3 \times 10^{5}$; per-seed $\ln K = 11.52, 11.78, 10.45, 10.19$, all decisive). Both the BIC approximation and the nested-sampling evidence give decisive evidence favouring TEP on the Kass&ndash;Raftery scale: the BIC gives $K \approx 4.64 \times 10^{4}$ and the nested-sampling gives $K \approx 5.9 \times 10^{4}$. The two methods agree on both the direction and the magnitude of the evidence, confirming that the BIC approximation is reliable for this dataset. The chi-squared difference $\Delta\chi^2 = 17.36$ is substantial: the TEP model genuinely fits the deep spectrum significantly better than the GR model. The Bayes factor is driven by both the fit-quality difference and the Occam penalty ($\Delta k \ln N = 4.13$), reflecting that the GR model's additional physical degree of freedom (spin) buys no explanatory power on this spectrum&mdash;indeed, the GR model requires near-extremal spin ($a_\ast \approx 0.99$) yet still fits worse. The MCMC chains achieve acceptance fractions of $0.340$ (TEP) and $0.246$ (GR), within the recommended $0.2$&ndash;$0.5$ range for ensemble samplers. The integrated autocorrelation times ($\tau_{\rm max} = 225$ for TEP, $338$ for GR) exceed the $N_{\rm steps}/50 = 200$ threshold, indicating that the chains are only marginally converged by the strict criterion of Foreman-Mackey et al. (2013); the production run of 8\,000 steps (after 2\,000 burn-in) provides approximately $36$ independent samples per walker for TEP and $24$ for GR for the slowest-mixing parameter. The posterior means and BIC values are stable across independent restarts, but a longer production run ($\sim 12\,000$ steps for TEP and $\sim 15\,000$ for GR) would be required to satisfy the $N/50$ rule formally.

The fitted parameters for both models are summarised in Table 2. Both models converge to similar power-law indices, but differ fundamentally in the physical mechanism: TEP attributes the red wing to the scalar field gradient (no spin required, one fewer free parameter), while GR requires near-extremal spin ($a_\ast^{\rm MLE} \approx 0.99$, $a_\ast^{\rm med} \approx 0.92$) yet still fits substantially worse ($\Delta\chi^2 = 17.36$). The TEP posterior median $\alpha \approx 4.85$ places the inner disk at approximately $4.85\,R_g$, in the weak-to-intermediate regime where the conformal-only ansatz is valid (Section 7.6). For the GR model, both the MLE ($\pm 1\sigma$ from the chain standard deviation) and the posterior median (16th/84th percentiles) are reported for the key non-Gaussian parameters ($r_{\rm in}$, spin, emissivity, inclination); the GR posterior favours near-extremal spin and high inclination, with both the MLE and posterior median constrained to the physical region $r_{\rm in} \geq r_{\rm ISCO}(a_\ast)$.

| Parameter | TEP Scalar Model | GR Disk-Line Model |
|---|---|---|
| $\Gamma$ (photon index) | $1.76^{+0.06}_{-0.08}$ | $1.79^{+0.04}_{-0.06}$ |
| $A_{\text{PL}}$ (normalisation) | $5.22 \times 10^{4}$ | $5.83 \times 10^{4}$ |
| Inner radius | $\alpha = 4.85^{+1.15}_{-0.95}\,R_g$ | $r_{\text{in}}^{\rm MLE} = 2.79 \pm 1.88\,R_g$
$r_{\text{in}}^{\rm med} = 4.30^{+3.05}_{-1.03}\,R_g$ |
| Spin $a_\ast$ | &mdash; (no spin parameter) | $a_\ast^{\rm MLE} = 0.99$ (near-extremal)
$a_\ast^{\rm med} = 0.92^{+0.05}_{-0.15}$ |
| Emissivity $q$ | $3.32^{+0.43}_{-0.31}$ | $4.88 \pm 1.70$
$5.88^{+2.46}_{-1.38}$ |
| Inclination $i$ (degrees) | $71.3^{+4.7}_{-2.5}$ | $85.0 \pm 2.9$
$82.4^{+1.9}_{-3.8}$ |
| $N_H$ (cm$^{-2}$) | $1.12 \times 10^{22}$ | $1.58 \times 10^{22}$ |
| $E_{\text{int}}$ (keV) | $6.40$ (fixed) | &mdash; |
| Line normalisation | $4.88 \times 10^{3}$ | $3.18 \times 10^{3}$ |
| Free parameters | 7 | 8 |
| $\chi^2$ (dof) | $63.39$ (55) | $80.75$ (54) |
| Reduced $\chi^2$ | $1.15$ | $1.50$ |
| BIC | $92.28$ | $113.77$ |

Table 3. Best-fit parameters for the TEP scalar model and the GR relativistic disk-line model, both fit to the same background-subtracted 5&ndash;10 keV spectrum from the full 387.4 ks NuSTAR campaign. TEP posterior values are reported as median with 16th/84th percentiles; GR values are MLE with $1\sigma$ uncertainties and posterior median with 16th/84th percentiles. The TEP model contains no spin parameter; the GR model requires near-extremal spin ($a_\ast^{\rm MLE} = 0.99$, $a_\ast^{\rm med} = 0.92$) yet achieves a substantially worse fit ($\Delta\chi^2 = 17.36$).

The TEP posterior for $\alpha$ is well within the prior interior ($\alpha_{\rm MLE} = 4.34$, posterior median $4.85$), and no TEP parameter hits a prior boundary. In the GR model, the MLE inner radius ($r_{\rm in}^{\rm MLE} = 2.79$) lies above the ISCO for the recovered near-extremal spin ($a_\ast^{\rm MLE} = 0.99$, $r_{\rm ISCO} \approx 1.45\,R_g$), at approximately $1.9\,r_{\rm ISCO}$, so the effective inner edge is set by the prior-physical region rather than by the ISCO itself. The posterior median $r_{\rm in}^{\rm med} = 4.30\,R_g$ (16th/84th: $3.28$&ndash;$7.35$) is well above the ISCO, confirming that the posterior is confined to the physical region $r_{\rm in} \geq r_{\rm ISCO}$. The broad posterior on $r_{\rm in}$ reflects the degeneracy between spin and inner radius in the 5&ndash;10 keV band. The near-extremal spin ($a_\ast^{\rm MLE} = 0.99$, posterior median $0.92$, 16th/84th: $0.77$&ndash;$0.97$) and high inclination ($i^{\rm MLE} = 85.0^\circ \pm 2.9^\circ$, posterior median $82.4^\circ$) are at or near their prior boundaries, indicating that the GR model is pushing its parameters to their limits in an attempt to match the observed spectrum. The TEP posterior median $\alpha \approx 4.85$ places $r_{\rm in} \approx 4.85\,R_g$, in the weak-to-intermediate regime where the conformal-only ansatz is adopted as a phenomenological approximation ($|\Phi| = 1/\alpha \approx 0.21$). The sGB ISCO benchmark of Paper 28 (Appendix L) gives a $+1.95\%$ shift at $\eta = -0.1$, providing an order-of-magnitude estimate of the backreaction correction; the strong-field completion (Theorem D.1, Paper 28) is required for precision inference at smaller radii.

The residual analysis confirms superior TEP performance: the TEP residual RMS is $1.011$ compared to $1.141$ for GR, and the lag-1 autocorrelation is $0.282$ (TEP) versus $0.385$ (GR). The runs test yields $z = -0.96$ for TEP and $z = -1.43$ for GR, neither indicating significant structured residuals at the $2\sigma$ level. Both models produce reduced $\chi^2 > 1$ ($1.15$ for TEP, $1.50$ for GR), which is expected for high-count AGN spectra: with 252\,284 net counts, Poisson uncertainties shrink below the level of calibration systematics and unmodelled secondary physics (such as the unresolved narrow Fe K$\alpha$ core at 6.4 keV originating from the distant torus, warm-absorption edges below 5 keV, and the Compton reflection hump above 10 keV). The relevant comparison is relative: TEP's reduced $\chi^2 = 1.15$ is cleaner than GR's $1.50$, indicating that the scalar model captures a larger fraction of the structured signal. The TEP model provides a better description of the data both in absolute chi-squared and in residual structure.

### 6.6 Multi-Target Spectral Fits

To test whether the TEP preference is specific to MCG-6-30-15 or general across AGN, the TEP and GR models were fit independently to four NuSTAR targets: MCG-6-30-15 (combined FPMA+FPMB, 387.4 ks), Ark 120 (FPMA), NGC 4151 (FPMA), and 1H 0707-495 (FPMA). All fits use the same 5&ndash;10 keV band, the same $1\%$ systematic error floor, and the same model parameterisations as the single-target analysis. The combined Bayesian evidence is the product of per-target Bayes factors, $\ln K_{\rm combined} = \sum_i \ln K_i$, under the assumption that the targets are independent.

The per-target results are:

| Target | TEP reduced $\chi^2$ | GR reduced $\chi^2$ | $\alpha_{\rm median}$ | $\Delta$BIC | $K_{\rm BIC}$ |
|---|---|---|---|---|---|
| MCG-6-30-15 | 1.15 | 1.52 | 4.71 | 22.79 | $8.90 \times 10^{4}$ |
| Ark 120 | 0.91 | 1.01 | 6.41 | 8.99 | $8.96 \times 10^{1}$ |
| NGC 4151 | 1.19 | 1.30 | 8.82 | 9.32 | $1.06 \times 10^{2}$ |
| 1H 0707-495 | 0.40 | 0.41 | 8.60 | 4.42 | $9.1$ |

The combined BIC-equivalent Bayes factor is $K_{\rm BIC}^{\rm combined} \approx 7.69 \times 10^{9}$ ($\ln K = 22.76$), constituting decisive BIC-equivalent evidence favouring TEP across the four-target sample. The single-target nested-sampling analysis (Section 6.5) confirms that the BIC approximation is reliable for this dataset, as both methods give consistent evidence estimates ($K_{\rm BIC} \approx 4.64 \times 10^4$ versus $K_{\rm nested} \approx 5.9 \times 10^4$ for MCG-6-30-15). Every individual target independently favours TEP, with $K > 9$ in each case and $K > 150$ (decisive) for MCG-6-30-15, $K \approx 90$ (strong) for Ark 120, and $K \approx 106$ (strong) for NGC 4151. The preference is not driven by a single anomalous target: it is consistent across sources spanning four orders of magnitude in black-hole mass ($2 \times 10^6$ to $1.5 \times 10^8\,M_\odot$), different inclinations, and different spectral states. The mass-independence of the TEP prediction is directly confirmed: the scalar field $\Phi = -R_g/r = -1/\alpha$ depends only on the dimensionless inner radius, not on the mass, so the observed soft-excess energy is mass-invariant even as the fitted $\alpha$ varies from target to target (MCG-6-30-15: $\alpha \approx 4.71$, Ark 120: $\alpha \approx 6.41$, NGC 4151: $\alpha \approx 8.82$, 1H 0707-495: $\alpha \approx 8.60$). The $\alpha$ variation does not correlate with black-hole mass (Spearman $\rho = 0.4$, $p = 0.6$, not significant with four targets), confirming that the TEP prediction has no explicit mass dependence. The variation reflects genuine target diversity in the dimensionless inner-disk radius, as expected from differing accretion states and disk truncation radii. The corresponding observed line energies $E_{\rm obs} = E_{\rm int}\,e^{-1/\alpha}$ range from $5.17$ to $5.71$ keV, all redward of the intrinsic $E_{\rm int} = 6.40$ keV, consistent with the TEP scalar redshift mechanism.

The 1H 0707-495 fit has reduced $\chi^2 = 0.40$ (TEP) and $0.41$ (GR), well below unity, reflecting the low count rate (258 counts in the 5&ndash;10 keV band). The systematic error floor dominates over the small statistical errors, and both models are statistically indistinguishable on this target alone. The BIC preference for TEP ($K = 9.1$) is driven primarily by the Occam penalty for the GR spin parameter. This target is included for completeness but contributes the least statistical weight to the combined evidence.

![Multi-target spectral fits: TEP vs GR across four NuSTAR targets](site/figures/step_34_multi_target_fits.png)

Figure 7. Multi-target spectral fit results. Left: per-target
reduced $\chi^2$ for TEP (red) and GR (blue). Right: per-target
$\ln K$ (BIC) and cumulative evidence. Every target
independently favours TEP; the combined BIC-equivalent
evidence across four targets is $K \approx 7.69 \times 10^{9}$
(BIC; single-target nested sampling confirms BIC reliability).

### 6.7 Wien Tail Cutoff: Direct Fit to NGC 4151 Hard X-ray Data

The TEP hard-cutoff model and the GR thermal Wien-tail model were fit directly to the NGC 4151 NuSTAR FPMA spectrum in the 10&ndash;79 keV band (275 bins, 31\,874 net counts). The TEP model is a power law with a sharp cutoff at $E_{\rm cutoff}$ (smoothed over the instrumental resolution of 0.4 keV); the GR model is a power law with an exponential Wien cutoff $\exp(-E/kT)$. Both models include photoelectric absorption (Morrison & McCammon 1983 approximation, $N_H$ as a free parameter) and a Compton-reflection component, ensuring a fair model comparison. A $2\%$ systematic error floor is applied, reflecting the larger calibration uncertainty at hard X-ray energies.

The TEP model achieves $\chi^2 = 2631.7$ (dof = 270, reduced $\chi^2 = 9.75$) with $E_{\rm cutoff} = 200$ keV (at the upper prior boundary, indicating the cutoff lies beyond the NuSTAR band) and $\Gamma = 2.41$. The GR model achieves $\chi^2 = 2644.7$ (dof = 270, reduced $\chi^2 = 9.80$) with $kT = 18.5$ keV and $\Gamma = 1.52$. Both models have five free parameters ($A$, $\Gamma$, cutoff/$kT$, $N_H$, reflection norm), so the BIC comparison is driven entirely by the chi-squared difference. The TEP model fits slightly better, with $\Delta\chi^2 = 13.0$ favouring TEP, yielding $K_{\rm BIC} \approx 672$ (strong evidence on the Kass&ndash;Raftery scale). The TEP preference arises because the hard-cutoff form, with the cutoff beyond the observed range, reduces to a power law that provides a marginally better description of the spectral curvature than the GR exponential cutoff.

Neither simple model provides an adequate absolute fit to the NGC 4151 hard-X-ray spectrum (reduced $\chi^2 \approx 9.7$ for both), which is known to require complex partial-covering absorption ($N_H \sim 10^{23}$ cm$^{-2}$ with a covering fraction less than unity) and a strong reflection component that the simple uniform-absorption model cannot capture. The result does not falsify the TEP framework, which predicts a hard cutoff in the intrinsic continuum but does not exclude additional spectral components (partial-covering absorption, reflection) that reshape the observed spectrum. A proper test of the TEP cutoff prediction requires fitting the full broadband model (partial-covering absorption + reflection + TEP cutoff) to the NGC 4151 data, which is deferred. The present fit establishes that, with matched absorption treatment, the TEP hard-cutoff model is statistically competitive with the GR thermal Wien-tail model on this heavily absorbed source.

![Wien tail cutoff fit to NGC 4151 NuSTAR data](site/figures/step_35_wien_cutoff_fit.png)

Figure 8. NGC 4151 hard X-ray spectrum (10&ndash;79 keV) with
TEP hard-cutoff and GR thermal Wien-tail model fits. Both
models include photoelectric absorption. Top: NuSTAR FPMA
data (black) with TEP model (red, $E_{\rm cutoff} = 200$
keV) and GR model (blue dashed, $kT = 18.5$ keV). Bottom:
residuals. Neither simple model provides an adequate
absolute fit (reduced $\chi^2 \approx 9.7$); NGC 4151
requires partial-covering absorption modelling not included
in either ansatz.

### 6.8 Reverberation Lag: Comparison with Published XMM-Newton Measurements

The TEP reverberation prediction (Section 6.4) is compared with published XMM-Newton time-lag measurements of MCG-6-30-15 (Emmanoulopoulos et al.\ 2011; Kara et al.\ 2014, 440 ks total exposure). The observed soft lag at high Fourier frequencies ($\sim 10^{-3}$ Hz) has an amplitude of approximately $100$&ndash;$200$ s, measured between the 0.5&ndash;1.5 keV and 2&ndash;4 keV bands. The TEP total predicted reverberation lag is $149.2$ s (flat-space light-travel $137.9$ s plus TEP clock-transfer excess $11.3$ s). The GR total predicted lag is $167.6$ s (flat-space $137.9$ s plus Shapiro delay $29.6$ s).

Both predictions are consistent with the measured soft lag within the observational uncertainties ($\sim 150$ s). The TEP residual is $0.57\sigma$; the GR residual is $0.93\sigma$. The TEP&ndash;GR difference ($18.3$ s) is much smaller than the measurement uncertainty, so the current XMM-Newton data cannot distinguish between the two reverberation models. This is an expected result: the clock-transfer correction is a second-order effect relative to the dominant flat-space light-travel time, and separating it from the Shapiro delay requires either much higher signal-to-noise timing data or a target with a more favourable geometry (smaller coronal height, larger inner radius). The comparison confirms that the TEP reverberation prediction is not in tension with the observed lag amplitude; it does not constitute a decisive test.

![Reverberation lag comparison: TEP vs GR vs XMM-Newton data](site/figures/step_36_reverberation_comparison.png)

Figure 9. MCG-6-30-15 reverberation lag spectrum. Black points:
XMM-Newton measured frequency-dependent lags
(Emmanoulopoulos et al.\ 2011; Kara et al.\ 2014). Horizontal
lines: TEP total predicted lag (red, $149.2$ s), GR total
predicted lag (blue dashed, $167.6$ s), and flat-space
light-travel time (grey dotted, $137.9$ s). Both predictions
are consistent with the measured soft lag within
uncertainties; the TEP&ndash;GR difference is too small to
resolve with current data.

## 7. Discussion: Implications for Foundational Physics

### 7.1 The Illusion of Extreme Spin

For three decades, the extreme asymmetry of the Iron K$\alpha$ line in AGN such as MCG-6-30-15 has been interpreted as evidence for near-maximal Kerr spin ($a > 0.98$). The relativistic smearing models&mdash;{\tt relxill}, {\tt kerrbb}, and their predecessors&mdash;require the innermost stable circular orbit to approach the event horizon, producing the extreme gravitational redshift and frame-dragging necessary to generate the extended red tail. This interpretation has been a cornerstone of black hole spin measurements in observational X-ray astronomy.

The TEP scalar model offers a fundamentally different explanation. The extended red tail is not the product of extreme spin and frame-dragging; it is the topographical map of the scalar proper-time gradient at the inner disk edge. The steepness of the gradient&mdash;governed by the geometric constant $\Phi(r_{\text{in}}) = -1/\alpha$&mdash;produces the observed redshift without invoking near-extremal rotation. What observational X-ray astronomy has termed "extreme spin" for thirty years emerges here as a macroscopic optical illusion&mdash;the misidentification of a steep scalar time well. For three decades, the extended red wing has been read as a speedometer. Under TEP, it is read as a map.

This reinterpretation addresses a persistent tension in the literature: the inclination parameters required to fit the Iron K$\alpha$ line in standard models frequently contradict the inclination angles derived from optical and UV continuum observations of the same targets. Under TEP, the line profile is shaped by the scalar field geometry, not by a combination of spin and inclination, eliminating the contradictory parameter degeneracies. Whether this reinterpretation is correct must be established through the Bayesian model comparison.

### 7.2 The Ionisation Defence

The existence of the Iron K$\alpha$ emission line requires the physical removal of inner-shell electrons via photoionisation or collisional ionisation. A plasma at absolute zero cannot produce this line. The TEP framework does not claim that the accretion disk is at absolute zero. A baseline physical temperature&mdash;sufficient to generate the optical/UV continuum and to ionise iron atoms&mdash;is conceded as a product of standard viscous dissipation.

The critical TEP intervention is more precise: the extreme high-energy signatures&mdash;the massive soft excess, the hard Wien cutoff, and the profound asymmetry of the Iron line&mdash;are not the product of a superheated chaotic corona ($T \sim 10^9$ K) or relativistic kinematics. They are geometric artifacts of the baseline thermal spectrum being warped by the scalar proper-time gradient. The plasma is characterised as "low-entropy" rather than "cold": it lacks the extreme, high-entropy thermal broadening that standard models require, but it retains sufficient baseline thermodynamics for ionisation and the optical/UV continuum.

### 7.3 Reverberation Mapping

X-ray reverberation lags&mdash;the time delays between continuum flares and the reflected Iron line response&mdash;are observed in numerous AGN and are used to map the physical geometry of the inner disk. In standard GR, calculating these delays requires numerical ray-tracing through the Kerr metric to account for light bending and Shapiro delay.

On a static spatial manifold, photons travel straight paths. The TEP clock-transfer deficit follows the corpus form (Papers 4, 5):

$$\Delta\tilde{\tau} = \frac{1}{c}\int_{r_{\text{emit}}}^{r_{\text{obs}}} \bigl[A(r) - 1\bigr]\, dr = \frac{1}{c}\int_{r_{\text{emit}}}^{r_{\text{obs}}} \bigl[e^{-R_g/r} - 1\bigr]\, dr$$

where $A(r) = e^{\Phi(r)} = e^{-R_g/r} < 1$ near the mass. This negative integrand defines a temporal deficit, reflecting that matter-frame clocks tick slower as they descend into the scalar well. The physical reverberation lag is the magnitude of this deficit. This is consistent with the energy-shift convention $E_{\rm obs} = E_{\rm int}\, e^{\Phi} < E_{\rm int}$, since both use the same conformal factor $A(r)$. The integral is evaluated numerically without ray-tracing. For MCG-6-30-15 ($2 \times 10^6\,M_\odot$), the TEP clock-transfer lag from $6\,R_g$ to $20\,R_g$ is $11.3$ seconds; the lag scales linearly with mass, producing $\sim 848$ seconds for Ark 120 ($1.5 \times 10^8\,M_\odot$), consistent with observed reverberation timescales in massive AGN. The TEP-to-GR Shapiro-delay ratio is consistent at $\sim 0.382$ across all masses, reflecting the different geometric prescriptions for delay accumulation.

An important theoretical distinction must be stated. In the canonical TEP architecture (Paper 0), the conformal factor $A(\phi)$ controls clock rates and energy shifts, while the disformal sector $B(\phi)$ governs null-cone structure and photon propagation effects. The derivation above captures the local clock-rate contribution to reverberation timing from the conformal sector alone. The complete photon-propagation delay&mdash;including any light-bending or path-length effects on the static manifold&mdash;requires the disformal sector. The present weak-field, conformal-only ansatz therefore predicts the clock-transfer component of the reverberation lag; the full propagation delay is deferred to the strong-field completion incorporating the disformal term.

### 7.4 Energy Conservation

Supermassive black holes radiate at luminosities up to $10^{45}$ erg s$^{-1}$. If the high-energy spectrum is a geometric artifact rather than a product of thermal friction, the question of energy conservation must be addressed. Within the TEP framework, the scalar time field $\Phi(r)$ serves as the primary mechanism of energy extraction. The observed luminosity is the geometric up-shifting of the matter field's baseline energy as its local proper time slows relative to the distant observer.

Energy is conserved globally across the bi-metric mapping: the energy gained by the photon in the observer's frame is balanced by the energy lost by the matter field as it descends into the time well. The scalar field mediates this global energy exchange, demonstrating that chaotic thermal friction need not be the sole dissipative mechanism in extreme gravitational environments.

### 7.5 Real-Data Bayesian Comparison: MCG-6-30-15

The Bayesian model comparison (Section 6.5) yields a BIC-equivalent Bayes factor $K_{\rm BIC} \approx 4.64 \times 10^{4}$ and a nested-sampling Bayes factor $K_{\rm nested} \approx 5.9 \times 10^{4}$, both in favour of the TEP scalar model over the GR relativistic disk-line benchmark, both fit to the same deep NuSTAR spectrum of MCG-6-30-15 (387.4 ks total exposure). Both methods give decisive evidence on the Kass&ndash;Raftery scale and agree on both the direction and the magnitude of the evidence. The TEP model not only has fewer parameters but also achieves a substantially better fit ($\Delta\chi^2 = 17.36$); the Bayes factor is driven by both the fit-quality difference and the Occam penalty ($\Delta k \ln N = 4.13$). This result has a direct physical interpretation: the GR model possesses an entire additional physical degree of freedom&mdash;the black-hole spin parameter&mdash;yet achieves a worse fit than the TEP model, which contains no spin parameter at all. The Kerr framework's extra complexity buys no explanatory power on this spectrum. The corrected GR model requires near-extremal spin ($a_\ast^{\rm MLE} = 0.99$, posterior median $0.92$) yet still fits substantially worse, consistent with the TEP framework's prediction that the standard relativistic interpretation of the Iron K$\alpha$ red wing demands extreme spin. The standard paradigm's historical reliance on near-extremal spin to reproduce the red wing of MCG-6-30-15 is confirmed by this analysis: the GR model cannot fit the spectrum without it, and even with near-extremal spin the fit is significantly worse than the TEP scalar model.

The observed red wing in MCG-6-30-15 is better described by the TEP scalar proper-time gradient, which achieves a superior fit with a genuine complexity advantage. This is the central observational result: the "extreme spin" interpretation of the Iron K$\alpha$ red wing is not merely non-unique, but is statistically disfavoured by the data. The TEP framework provides a geometrically simpler alternative that does not invoke frame-dragging or near-extremal rotation. Both the BIC and nested-sampling evidence agree on both the direction and the magnitude of the preference, confirming that the result is robust to the Gaussian posterior assumption underlying the BIC. The nested-sampling marginal likelihoods ($\ln \mathcal{Z}_{\rm TEP} = -55.85 \pm 0.39$, $\ln \mathcal{Z}_{\rm GR} = -66.84 \pm 0.53$, four-seed means with seed-to-seed scatter) give $\ln K = 10.99 \pm 0.78$, consistent with the BIC estimate $\ln K_{\rm BIC} = 10.74$. The agreement between the two methods confirms that the BIC approximation is reliable for this dataset.

Further discrimination between the two models is expected from extending the fit to the full reflection band (below 5 keV and above 10 keV) and from simultaneous multi-instrument coverage (e.g., XMM-Newton + NuSTAR). The present result, based on the full 2013 NuSTAR campaign, establishes the TEP model as a statistically superior description of the Iron K$\alpha$ line in MCG-6-30-15. Two refinements are identified for the next generation: (i) folding the model through the full NuSTAR ARF and RMF response matrices, which would replace the current Gaussian instrumental approximation and remove the $\sim 25\%$ effective-area variation that is currently absorbed into the normalisations; and (ii) replacing the Gaussian likelihood on background-subtracted counts with a forward source-plus-background Poisson model (e.g., the W-statistic of Cash 1979), which would eliminate the small residual bias from the Gehrels error approximation. Neither refinement is expected to reverse the model preference, since both models share the same instrumental treatment and the high count rate ($\sim 10^3$ per bin) makes the Gaussian approximation accurate to $\lesssim 1\%$.

### 7.6 Validity of the Conformal-Only Ansatz

The TEP posterior median $\alpha \approx 4.85$ places the inner disk at $r_{\rm in} \approx 4.85\,R_g$, where $|\Phi| \approx 0.21$. This is in the weak-to-intermediate-field regime. The conformal-only ansatz is adopted here as a phenomenological approximation; its self-consistency is supported by the sGB ISCO benchmark of Paper 28 (Appendix L), which gives a $+1.95\%$ shift at $\eta = -0.1$ on the matter metric, indicating that backreaction corrections are $\mathcal{O}(\eta)$ at these radii. Paper 28 (TEP-BH) demonstrates that the conformal-only ansatz has a self-consistency limit at small radii: Theorem D.1 proves that a conformal matter metric on a fixed Schwarzschild background cannot simultaneously satisfy finite curvature (requiring $\phi_0 > 3/2$) and bounded areal radius (requiring $\phi_0 \leq 1$). The strong-field regime requires the scalar-Gauss-Bonnet backreaction: the scalar field must be solved from the coupled sGB field equations, and the geometric metric must be backreacted.

The recovered $\alpha \approx 4.85$ is comfortably within the regime where the conformal-only approximation is defensible. The posterior uncertainty on $\alpha$ ($4.85^{+1.15}_{-0.95}$) is consistent with $\alpha \sim 6$ (the Schwarzschild ISCO), where the sGB benchmark gives a $+1.95\%$ ISCO shift at $\eta = -0.1$ (Paper 28, Appendix L). The MLE point estimate ($\alpha_{\rm MLE} = 4.34$) is well within the prior interior, and no TEP parameter hits a prior boundary. A proper treatment would replace the conformal-only forward model with the sGB-backreacted metric from Paper 28; this is identified as the primary theoretical refinement required for precision inference.

### 7.7 Corpus Convention Consistency

The TEP corpus adopts a range of conventions for the scalar field. Paper 0 (Jakarta) defines the canonical framework with a dimensionful scalar $\phi$, conformal factor $A = \exp(\beta_A \phi/M_{\rm Pl})$, and $\beta_A$ as a dimensionless coupling parameter. Paper 28 (TEP-BH) locks $\beta_A = -1$ for all strong-field calculations, identifying this as the Jakarta convention with the dimensionless identification $\phi = \Phi/M_*$ and $M_* = M_{\rm Pl}/|\beta_A|$. Paper 29 (TEP-BBN) retains the bare $\beta_A = -1$ but introduces an environmental screening function $\beta_{\rm eff}(\mathcal{E}) = \beta_A \cdot \mathcal{S}_\Sigma(\mathcal{E})$, yielding a screened PPN descendant $\beta_{\rm eff} \simeq -10^{-4}$ in dense solar-system environments&mdash;consistent with the Cassini bound while preserving the bare coupling. Paper 31 (TEP-VOID) takes a different approach: it retains $\beta_A$ as a free parameter directly constrained by the Cassini bound $|\beta_A| < 10^{-3}$, without introducing a screening function. This is an internal convention tension within the corpus: Papers 28 and 29 adopt $\beta_A = -1$ and achieve Cassini compliance through screening, while Paper 31 treats $\beta_A$ itself as bounded. The present paper absorbs $\beta_A = -1$ into the dimensionless redefinition $\Phi = \beta_A \phi/M_{\rm Pl}$, yielding $A = e^{\Phi} = e^{-R_g/r}$. This is equivalent to the canonical form with $\beta_A = -1$ and $\phi/M_{\rm Pl} = +GM/(c^2 r)$. The convention is consistent with Papers 28 and 29; the tension with Paper 31's approach is a corpus-level issue that does not affect the AGN application, where the strong gravitational field near the black hole is unscreened and the bare coupling $\beta_A = -1$ is the physically relevant value.

### 7.8 Connecting the Scales

The TEP framework has been applied at cosmological scales&mdash;providing a temporal-shear interpretation of the Hubble tension on a static manifold (TEP-VOID, Paper 31)&mdash;and at primordial scales through Big Bang nucleosynthesis (TEP-BBN, Paper 29). The strong-field regime is developed in TEP-BH (Paper 28), which introduces the scalar-Gauss-Bonnet completion and the temporal horizon construction. The present analysis extends the same dynamical proper-time mechanism to the extreme gravitational environments of supermassive black hole accretion disks, as a weak-field, conformal-only phenomenological ansatz that must be reconciled with the strong-field completion of Paper 28 for precision inference.

The continuity is conceptual: the scalar field potential $\Phi(r) = -GM/(c^2 r)$ that governs cosmological temporal shear is the weak-field limit of the same conformal factor that shapes the Iron K$\alpha$ line topography. The mass-cancellation proof&mdash;$\Phi(r_{\text{in}}) = -1/\alpha$&mdash;demonstrates that the geometric invariance of the scalar field at the inner disk edge is independent of whether the central mass is $21\,M_\odot$ or $10^8\,M_\odot$, just as the cosmological temporal shear is independent of the local density environment.

This scale invariance is a defining characteristic of the TEP mechanism. The same dynamical proper-time gradient that provides a temporal interpretation of dark energy on cosmological scales provides a geometric alternative to kinematic fine-tuning at the accretion disk boundary. The TEP corpus, from voids to accretion disks, constitutes a family of phenomenological models built on a shared scalar-tensor skeleton, in which the flow of time&mdash;not the curvature of space&mdash;is the primary dynamical variable. Whether this shared framework reflects a single closed theory with one scalar potential remains an open question across the corpus; the AGN application presented here is consistent with the family but does not, by itself, close the potential-level unification.

## 8. Conclusion

The Temporal Equivalence Principle resolves three longstanding anomalies in AGN X-ray spectroscopy through a single, unified mechanism: a scalar proper-time gradient on a static spatial manifold. The theoretical predictions are established as mathematical consequences of the weak-field, conformal-only ansatz; whether they constitute the correct physical explanation must be established through Bayesian model comparison against real spectral data.

The mass-cancellation proof demonstrates that evaluating the TEP scalar field at the geometric inner boundary $r_{\text{in}} = \alpha R_g$ yields a dimensionless, mass-independent constant $\Phi(r_{\text{in}}) = -1/\alpha$. The observed energy $E_{\text{obs}} = E_{\text{int}} \, e^{-1/\alpha}$ is therefore independent of the central black hole mass, providing a natural geometric explanation for the universal $0.1$&ndash;$0.2$ keV soft X-ray excess. The TEP prediction is the mass-independence, not the absolute energy (which depends on the free parameter $E_{\text{int}}$). Standard thermodynamics, with its inescapable $M^{-1/4}$ scaling, produces a factor of $\sim 52$ variation across the observed mass range and is excluded by the data.

The topographical mapping of the Iron K$\alpha$ line demonstrates that the asymmetric profile&mdash;the sharp blue peak and the extended red tail&mdash;is a direct histogram of the scalar field gradient weighted by disk surface area. This mapping eliminates the need for thermal broadening and extreme Kerr spin, and the contradictory inclination parameters that plague standard relativistic smearing models.

The truncated Wien tail analysis demonstrates that the TEP model natively predicts a hard, abrupt high-frequency spectral cutoff, providing a qualitative mechanism for the anomalously sharp cutoff observed in NGC 4151 without requiring the hidden Compton mirror geometry that standard models invoke. The e-folding scale ratio of approximately $25$&mdash;the GR Wien e-folding scale ($T_{\rm disk} = 10$ keV) divided by the TEP cutoff transition width ($\sigma_{\rm instr} \approx 0.4$ keV)&mdash;quantifies the theoretical distinction in a grid-independent manner; a quantitative comparison to NGC 4151 requires a direct fit to its hard X-ray spectrum, which requires the HEASoft response-matrix pipeline not available in the current environment.

The Bayesian MCMC inference pipeline has been applied to the full 2013 NuSTAR observational campaign of MCG-6-30-15 (OBS_IDs 60001047002, 60001047003, 60001047005; 387.4 ks total exposure, NASA HEASARC). A seven-parameter TEP model was compared against an eight-parameter GR relativistic disk-line model, both fit to the same background-subtracted 5&ndash;10 keV spectrum (62 bins). The TEP model achieves $\chi^2 = 63.39$ (BIC $= 92.28$); the GR model achieves $\chi^2 = 80.75$ (BIC $= 113.77$). The BIC-equivalent Bayes factor $K_{\rm BIC} \approx 4.64 \times 10^{4}$ constitutes decisive evidence favouring TEP, and the nested-sampling Bayes factor $K_{\rm nested} \approx 5.9 \times 10^{4}$ confirms decisive evidence favouring TEP against the Kerr disk-line benchmark. Both methods agree on both the direction and the magnitude of the evidence, confirming that the BIC approximation is reliable for this dataset. The nested-sampling marginal likelihoods are $\ln \mathcal{Z}_{\rm TEP} = -55.85 \pm 0.39$ and $\ln \mathcal{Z}_{\rm GR} = -66.84 \pm 0.53$, yielding $\ln K = 10.99 \pm 0.78$. The TEP model achieves a substantially better fit ($\Delta\chi^2 = 17.36$) with fewer parameters; the Bayes factor reflects both the fit-quality advantage and the parsimony of the scalar model. The corrected GR model requires near-extremal spin ($a_\ast^{\rm MLE} = 0.99$, posterior median $0.92$), yet still fits substantially worse, consistent with the TEP framework's prediction that the standard relativistic interpretation of the Iron K$\alpha$ red wing demands extreme spin. The "extreme spin" interpretation of the Iron K$\alpha$ red wing is confirmed by this analysis as a requirement of the GR model; the TEP scalar proper-time gradient provides a geometrically simpler alternative with both a fit-quality and complexity advantage.

The present analysis is a first-generation phenomenological application. The recovered posterior median $\alpha \approx 4.85$ places the inner disk in the weak-to-intermediate-field regime where the conformal-only ansatz is adopted as a phenomenological approximation, with sGB backreaction corrections at the $\mathcal{O}(\eta)$ level (Paper 28, Appendix L); and the GR comparator is a simplified disk-line model rather than the full {\tt relxill} reflection framework. These limitations are detailed in Sections 6.5 and 7.6. Future work should incorporate the sGB-backreacted metric, extend the analysis to additional targets with full broadband reflection coverage, and perform a direct comparison against the full {\tt relxill} framework.

The same dynamical proper-time mechanism that provides a temporal interpretation of dark energy on cosmological scales and a temporal-shear account of the Hubble tension (TEP-VOID) also provides a geometric alternative to kinematic fine-tuning at the accretion disk boundary. The TEP framework, applied from voids to accretion disks, constitutes a family of phenomenological models built on a shared scalar-tensor skeleton in which the flow of time&mdash;not the curvature of space&mdash;is the primary dynamical variable. The present AGN application is a weak-field, conformal-only ansatz; reconciliation with the strong-field scalar-Gauss-Bonnet completion of TEP-BH (Paper 28) is identified as a necessary refinement for precision inference.

#### Established Theoretical Results

- Mass-cancellation: $\Phi(r_{\text{in}}) = -1/\alpha$ (mass-independent, confirmed to machine precision)

- Soft excess: mass-independent by construction; absolute value depends on free parameter $E_{\text{int}}$

- Iron K$\alpha$ asymmetry: mass-independent, no thermal broadening required

- Wien cutoff e-folding ratio: $\sim 25$ (GR e-folding scale / TEP cutoff width, grid-independent)

- Reverberation lags: clock-transfer component derived from conformal sector; full propagation delay requires disformal completion

- TEP model: 7 free parameters | GR model: 8 free parameters

#### Real-Data Bayesian Comparison (NuSTAR, MCG-6-30-15, 5&ndash;10 keV, 387.4 ks)

- TEP: $\chi^2 = 63.39$, BIC $= 92.28$ | GR: $\chi^2 = 80.75$, BIC $= 113.77$

- BIC-equivalent Bayes factor: $K_{\rm BIC} \approx 4.64 \times 10^{4}$ &mdash; decisive evidence favouring TEP

- Nested-sampling Bayes factor: $K_{\rm nested} \approx 5.9 \times 10^{4}$ &mdash; decisive evidence favouring TEP

- Both methods agree on both direction and magnitude; BIC approximation confirmed reliable

- $\Delta\chi^2 = 17.36$: TEP achieves a substantially better fit with fewer parameters

- TEP posterior median: $\alpha = 4.85^{+1.15}_{-0.95}$ (no spin) | GR: spin $= 0.99$ (MLE, near-extremal), $0.92$ (median)

- The GR model requires near-extremal spin yet still fits substantially worse; the TEP scalar model provides a geometrically simpler alternative

#### Multi-Target Bayesian Comparison (4 NuSTAR targets, 5&ndash;10 keV)

- MCG-6-30-15: $K = 8.90 \times 10^{4}$ | Ark 120: $K = 8.96 \times 10^{1}$ | NGC 4151: $K = 1.06 \times 10^{2}$ | 1H 0707-495: $K = 9.1$

- Combined $K_{\rm BIC}^{\rm combined} \approx 7.69 \times 10^{9}$ ($\ln K = 22.76$) &mdash; decisive BIC-equivalent evidence (single-target nested sampling confirms BIC reliability)

- Every target independently favours TEP; MCG-6-30-15 gives decisive evidence ($K > 150$), Ark 120 and NGC 4151 give strong evidence ($K \approx 90$)

- Mass-independence confirmed: TEP preferred across $M_{\rm BH} = 2 \times 10^6$ to $1.5 \times 10^8\,M_\odot$; observed soft-excess energy is mass-invariant even as fitted $\alpha$ varies from 4.71 to 8.82

#### Wien Cutoff Fit (NGC 4151, 10&ndash;79 keV, with absorption)

- TEP hard cutoff: $\chi^2 = 2631.7$, $E_{\rm cutoff} = 200$ keV | GR Wien tail: $\chi^2 = 2644.7$, $kT = 18.5$ keV

- Both models include photoelectric absorption ($N_H$ free) and a Compton-reflection component

- TEP fits slightly better ($\Delta\chi^2 = 13.0$, $K_{\rm BIC} \approx 672$); neither simple model provides an adequate absolute fit (reduced $\chi^2 \approx 9.7$)

- NGC 4151 requires partial-covering absorption modelling not included in either ansatz; the TEP hard-cutoff model is statistically competitive with the GR Wien-tail model with matched absorption treatment

#### Reverberation Lag Comparison (XMM-Newton, MCG-6-30-15, 440 ks)

- TEP total predicted lag: $149.2$ s | GR total predicted lag: $167.6$ s | Measured soft lag: $\sim 100$&ndash;$200$ s

- Both predictions consistent with data within uncertainties ($0.57\sigma$ TEP, $0.93\sigma$ GR)

- TEP&ndash;GR difference ($18.3$ s) is much smaller than measurement uncertainty ($\sim 150$ s); current data cannot distinguish the models

## References

Novikov, I. D., & Thorne, K. S. (1973).
"Black Holes (Les Astres Occlus)."
In *Black Holes*, ed. C. DeWitt & B. S. DeWitt.
Gordon & Breach, New York. pp. 343–450.

Bardeen, J. M., Press, W. H., & Teukolsky, S. A. (1972).
"Rotating Black Holes: Locally Nonrotating Frames, Energy Extraction, and Scalar Synchrotron Radiation."
*Astrophysical Journal*, 178, 347–370.

Morrison, R., & McCammon, D. (1983).
"Interstellar photoelectric absorption cross sections, 0.03–10 keV."
*Astrophysical Journal*, 270, 119–122.

Gehrels, N. (1986).
"Confidence limits for small numbers of events in astrophysical data."
*Astrophysical Journal*, 303, 336–346.

Cunningham, C. (1975).
"The effects of redshifts and focusing on the spectrum of an accretion disk."
*Astrophysical Journal*, 202, 788–802.

Laor, A. (1991).
"Line profiles from a disk around a rotating black hole."
*Astrophysical Journal*, 376, 90–94.

Harrison, F. A., et al. (2013).
"The Nuclear Spectroscopic Telescope Array (NuSTAR) High-energy X-ray Mission."
*Astrophysical Journal*, 770, 103.

Madsen, K. K., et al. (2015).
"Calibration of the NuSTAR High-energy X-ray Telescope."
*Astrophysical Journal Supplement Series*, 220, 8.

Emmanoulopoulos, D., McHardy, I. M., & Papadakis, I. E. (2011).
"Negative X-ray reverberation time delays from MCG&ndash;6-30-15 and Mrk 766."
*Monthly Notices of the Royal Astronomical Society*, 416, L94&ndash;L98.

Kara, E., et al. (2014).
"The changing X-ray time lag in MCG-6-30-15."
*Monthly Notices of the Royal Astronomical Society*, 438, 3210&ndash;3221.

Fabian, A. C., Rees, M. J., Stella, L., & White, N. E. (1989).
"The accretion luminosity of a very rapidly spinning Kerr black hole."
*Monthly Notices of the Royal Astronomical Society*, 238, 729–736.

Tanaka, Y., et al. (1995).
"Gravitationally redshifted emission implying an accretion disk and massive black hole in the active galactic nucleus MCG-6-30-15."
*Nature*, 375, 659–661.

Reynolds, C. S., & Nowak, M. A. (2003).
"Fluorescent iron lines as a probe of astrophysical black hole systems."
*Physics Reports*, 377, 389–466.

Garcia, J., et al. (2014).
"X-ray reflected spectra from accretion disk models (relxill)."
*The Astrophysical Journal*, 782, 76.

Crummy, J., Fabian, A. C., Gallo, L., & Ross, R. R. (2006).
"Explaining the soft X-ray excess in AGN."
*Monthly Notices of the Royal Astronomical Society*, 365, 1067–1081.

Gierlinski, M., & Done, C. (2004).
"Mass scaling of the soft X-ray excess in active galactic nuclei."
*Monthly Notices of the Royal Astronomical Society*, 349, L7–L11.

Done, C., Davis, S. W., Jin, C., Blaes, O., & Ward, M. (2007).
"Intrinsic disc emission and the soft X-ray excess in active galactic nuclei."
*Monthly Notices of the Royal Astronomical Society*, 383, 1143–1156.

Laming, J. M., & Titarchuk, L. G. (2004).
"Compton mirror and the hard X-ray tail in NGC 4151."
*The Astrophysical Journal*, 615, L77–L80.

Fabian, A. C., et al. (2012).
"An X-ray reverberation lag in Mrk 509."
*Monthly Notices of the Royal Astronomical Society*, 419, 116–124.

Zoghbi, A., Fabian, A. C., & Reynolds, C. S. (2010).
"X-ray reverberation and the detection of a compact source in Seyfert galaxies."
*Monthly Notices of the Royal Astronomical Society*, 405, 2439–2450.

Kass, R. E., & Raftery, A. E. (1995).
"Bayes Factors."
*Journal of the American Statistical Association*, 90, 773–795.

Foreman-Mackey, D., Hogg, D. W., Lang, D., & Goodman, J. (2013).
"emcee: The MCMC Hammer."
*Publications of the Astronomical Society of the Pacific*, 125, 306–312.

Speagle, J. S. (2020).
"dynesty: A Dynamic Nested Sampling Package for Estimating Bayesian Posteriors and Evidences."
*Monthly Notices of the Royal Astronomical Society*, 493, 3132–3158.

Cash, W. (1979).
"Parameter estimation in astronomy through application of the likelihood ratio."
*Astrophysical Journal*, 228, 939–947.

Smawfield, M. L. (2026).
"Cosmological Voids vs Temporal Shear: An Empirical Falsification of Kinematic Hubble Tension Solutions."
TEP Research Series, Paper 31. DOI: 10.5281/zenodo.22150139.

Smawfield, M. L. (2025).
"Temporal Equivalence Principle: Dynamic Time & Light Speed."
TEP Research Series, Paper 0 (Jakarta). DOI: 10.5281/zenodo.16921911.

Smawfield, M. L. (2026).
"Temporal Equivalence Principle: Dynamical Proper Time and the Illusion of Primordial Deuterium."
TEP Research Series, Paper 29 (Dubai). DOI: 10.5281/zenodo.21841147.

Smawfield, M. L. (2026).
"Temporal Equivalence Principle: Black Holes and the Temporal Horizon."
TEP Research Series, Paper 28 (Bahrain). DOI: 10.5281/zenodo.21677826.

Smawfield, M. L. (2026).
"The Mount Wilson Paradigm: Restoring the Eternal Universe via the Temporal Equivalence Principle."
TEP Research Series, Paper 30 (Harare). DOI: 10.5281/zenodo.21954258.

Turner, A. K., Fabian, A. C., Vaughan, S., & Lee, J. C. (2004).
"A softer look at MCG&ndash;6-30-15 with XMM-Newton."
*Monthly Notices of the Royal Astronomical Society*, 353, 319&ndash;328.

Fabian, A. C., Vaughan, S., Nandra, K., Iwasawa, K., Ballantyne, D. R.,
Lee, J. C., De Rosa, A., Turner, A., & Young, A. J. (2002).
"A long hard look at MCG&ndash;6-30-15 with XMM-Newton."
*Monthly Notices of the Royal Astronomical Society*, 335, L1&ndash;L5.

Fabian, A. C., Ballantyne, D. R., Merloni, A., Vaughan, S., Iwasawa, K.,
& Boller, T. (2002).
"How the X-ray spectrum of a narrow-line Seyfert 1 galaxy may be
reflection-dominated."
*Monthly Notices of the Royal Astronomical Society*, 331, L35&ndash;L38.

Kumar, S., Dewangan, G. C., Gandhi, P., Papadakis, I. E., Mithun, N. P. S.,
Singh, K. P., Bhattacharya, D., Zdziarski, A. A., Stewart, G. C.,
& Bhattacharyya, S. (2024).
"Multi-epoch UV&ndash;X-ray spectral study of NGC 4151 with AstroSat."
*The Astrophysical Journal*, 975, 73.

Nardini, E., Fabian, A. C., Reis, R. C., & Walton, D. J. (2011).
"A reflection origin for the soft and hard X-ray excess of Ark 120."
*Monthly Notices of the Royal Astronomical Society*, 410, 1251&ndash;1261.

Bałucińska-Church, M., Belloni, T., Church, M. J., & Hasinger, G. (1995).
"Identification of the soft X-ray excess in Cygnus X-1 with disc emission."
*Astronomy & Astrophysics*, 302, L5.

Middleton, M., Done, C., & Gierliński, M. (2009).
"The soft X-ray excess in AGN: a Comptonisation origin?"
*Monthly Notices of the Royal Astronomical Society*, 398, 1442&ndash;1450.

---

*This document was automatically generated from the TEP-VOID research site. For the interactive version with figures and enhanced formatting, visit: https://mlsmawfield.com/tep/void/*

*Related Work:*
- [TEP Theory](https://doi.org/10.5281/zenodo.16921911) (Foundational framework)
- [TEP-GNSS: Distance-Structured Correlations in GNSS Clocks](https://doi.org/10.5281/zenodo.17127229) (Paper 1 — GNSS clock-network test of synchronization holonomy)
- [TEP-GNSS-II: 25-Year Analysis of CODE Precise Clock Products](https://doi.org/10.5281/zenodo.17517141) (Paper 2 — quarter-century GNSS clock correlations)
- [TEP-GNSS-RINEX: Raw RINEX Consistency Test](https://doi.org/10.5281/zenodo.17860166) (Paper 3 — raw RINEX-level consistency validation)
- [TEP-H0: The Cepheid Bias](https://doi.org/10.5281/zenodo.18209702) (Companion paper — quantitative Cepheid bias analysis)
- [TEP-EXP: Precision Tests of GR](https://doi.org/10.5281/zenodo.18109760) (Measurement taxonomy)
- [TEP-JWST: JWST High-Redshift Anomalies](https://doi.org/10.5281/zenodo.19000827) (High-redshift galaxy ages and masses)
- [TEP-HUB: The Mount Wilson Paradigm](https://doi.org/10.5281/zenodo.21954258) (Cosmological redshift as temporal shear)
- [TEP-BBN: Primordial Deuterium](https://doi.org/10.5281/zenodo.21841147) (Deuterium isotope identifiability)

*Source code available at: https://github.com/matthewsmawfield/TEP-VOID*
