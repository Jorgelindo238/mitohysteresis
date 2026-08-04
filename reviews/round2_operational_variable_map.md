# Experimental operationalization of the model variables

## Purpose and evidentiary boundary

This document converts the central concern raised by the independent experimental-imaging reviewer into a concrete remediation plan for a PLOS Computational Biology manuscript. It is a design specification, not a claim that the reduced variables have already been identified in cells.

The current model is useful precisely because it separates a mathematical mechanism from its possible biological realizations. That separation must remain explicit:

- \(V\) and physical \(\Delta pH\) are biophysical states that can be estimated only after assay-specific calibration.
- \(P\), \(h\), and \(\chi_H\) are calculated from calibrated \(V\) and \(\Delta pH\); they are not independent measurements.
- \(G\) is a reduced morphology state. It can be linked to a preregistered multivariate imaging observable, but it is not identical to any single image feature.
- \(\rho\) and \(W\) are latent integrated states. Panels of biomarkers can inform them, but no biomarker should be relabeled as either state without an explicit, validated observation model.
- \(\sigma\) is a composite computational continuation coordinate. It is not a drug concentration, environmental dose, or experimentally identifiable “stress” variable.

The manuscript can make a strong prospective contribution if it states this hierarchy, replaces the experimental interpretation of \(\sigma\) with separable input axes, and defines a lineage-resolved matched-final-condition test that can reject the proposed mechanism.

## 1. Quantity ontology and model-to-experiment classification

### 1.1 Classification rules

The five requested classes are used as follows.

| Class | Meaning |
| --- | --- |
| Imposed input | A protocol variable specified independently of the model state. Its administered value and, where possible, intracellular exposure are recorded. |
| Integrated latent state | A dynamical state governed by an ODE. It may be physical or abstract, but it is not assumed to be directly measured. |
| Direct observable | A raw or segmented experimental quantity produced by an instrument or lineage annotation without first equating it to a model state. |
| Calibrated proxy | An observable transformed through a documented calibration or observation model to estimate a physical or latent quantity. |
| Derived readout | A deterministic algebraic function of imposed inputs, states, or calibrated proxies. It is not an additional independent measurement. |

These classes describe experimental status, not numerical availability. The simulator has exact access to every state, whereas an experiment does not.

### 1.2 Complete state and main-readout map

| Model quantity | Dynamical role | Experimental class | Operational definition | What must not be claimed |
| --- | --- | --- | --- | --- |
| \(t\) and observed phase \(\phi(t)\) | Independent variable and phase drive | Imposed input for the model; direct observable in cells | Clock time plus observed PIP-FUCCI/PCNA transitions and mitosis. Model trajectories should be driven or aligned by observed phase rather than a universal 24-h clock. | Elapsed time alone is not biological cell-cycle phase. |
| \(G_{sp}(t),R_c(t),D_c(t)\) | Prescribed morphology, respiration, and fragmentation programs | Imposed inputs | Computational reference functions. In an experiment, phase is observed; these functions are hypotheses to be confronted with morphology and respiratory measurements. | They are not universal cell-cycle laws or directly administered inputs. |
| Current \(\sigma(t)\) | Simultaneously changes five model pathways | Imposed composite input, computational only | A diagonal continuation coordinate in a five-axis input space, defined in Section 2. | It cannot be called a dose or assigned one experimental unit. The numerical switching brackets in \(\sigma\) are not biological dose thresholds. |
| \(V=-\Delta\psi\) | Integrated electrical state, mV | Integrated physical state; calibrated proxy | Absolute or internally calibrated mitochondrial membrane-potential magnitude after correction for plasma-membrane potential, probe partitioning, mitochondrial mass, quenching, bleaching, and calibration uncertainty. | Raw potentiometric fluorescence is not \(V\), and relative intensity is not automatically millivolts. |
| Physical \(\Delta pH=pH_m-pH_o\) | Integrated chemical-gradient state | Integrated physical state; calibrated proxy derived from two direct pH observations | Difference between separately calibrated matrix and declared outside-compartment pH. The preferred outside is the intermembrane space; cytosol is an explicitly tested approximation. | Matrix pH alone is not \(\Delta pH\); culture-medium pH, cytosolic pH, and intermembrane-space pH are not interchangeable. |
| \(G\) | Integrated reduced morphology state | Integrated latent state; calibrated composite proxy | A frozen scalar mapping, if justified, from a preregistered 3D morphology feature vector. The full feature vector remains the primary observable. | One fluorescence image feature cannot stand for inner-membrane area, matrix volume, cristae capacity, and leak density. |
| \(\rho\) | Integrated slow impairment state | Integrated latent state | A latent factor constrained by a prespecified impairment panel and pulse–washout kinetics. No direct observation is assumed. | ROS, respiratory reserve, mtDNA damage, or any single damage marker is not \(\rho\). |
| \(W\) | Integrated selector/override state; reduces pump authority and contains self-feedback | Integrated latent state | A latent dynamical coordinate inferred, if possible, from a multivariate candidate panel plus state-establishment and acute-intervention experiments. | \(W\) has no established molecular identity. Ablating \(\alpha_WW\) is currently an architectural intervention, not a named biological treatment. |
| \(H=\gamma_T\Delta pH\) | Voltage-equivalent chemical contribution | Derived readout | Calculated from calibrated physical \(\Delta pH\) and recorded temperature. | It is not an independent voltage measurement. |
| \(P=V+H\) | Positive PMF magnitude | Derived readout | Calculated jointly from calibrated \(V\) and \(\Delta pH\), with covariance-aware uncertainty. | It is not ATP production, oxygen consumption, respiratory capacity, or free power. |
| \(h=P/(V+\varepsilon_V)\) | Descriptive PMF-to-voltage magnitude ratio | Derived readout | Secondary ratio. Away from the numerical guard, \(h-1=H/V\). | It is not horsepower, power, respiratory capacity, a bounded fraction, or an independent state. |
| \(\chi_H=H/(P+\varepsilon_V)\) | Bounded chemical fraction used in morphology coupling | Derived readout | Secondary composition readout calculated from \(V\) and \(\Delta pH\). | It is not an independently observed allocation fraction. |
| \(P_{sp}\) | Requested PMF magnitude | Model-generated reference | Computed from the phase reference and morphology error. It has no current direct biological counterpart. | It is not a measured mitochondrial “set point.” |
| \(\eta_P=\widehat P/(P_{sp}+\varepsilon_V)\) | Normalized controller head | Derived internal readout | Computed within the model. An experimental analogue would require an independently identified \(P_{sp}\), which is absent. | \(P/P_{sp}\) is not experimentally observable merely because \(P\) is estimated. |
| \(e_G,e_P,d_G,d_P\) | Controller errors and deficits | Derived internal readouts | Algebraic functions of state estimates and model references. | They are not measured signaling molecules. |
| \(K_P,u_{raw},u\) | Scheduled gain, raw pump request, and delivered authority | Derived internal controller quantities | Computational signals. Candidate biological correlates may be investigated through respiratory reserve and stress-signaling panels. | They are not direct measurements of ETC flux or ATP synthase activity. |
| \(a(G),v(G),c(G),\ell(G)\) | Hypothesized geometry-to-physics maps | Derived latent maps | Separately calibrated hypotheses linking morphology to relative inner-membrane area, matrix buffering volume, cristae-associated capacity, and proton leak. | They cannot be identified from light-microscopy network shape alone. |
| \(q\) and \(b_P\) | Redox availability and PMF backpressure factors | Derived latent factors | Model factors. Candidate constraints include NAD(P)H/FAD redox, substrate/oxygen availability, and respiratory-response curves. | Autofluorescence or oxygen consumption alone is not \(q\), and \(b_P\) is not directly measured. |
| \(j_{pump},j_{ATP},j_{leak},j_H,j_{ion}\) | Effective voltage-rate fluxes | Derived model readouts | Coarse-grained flux equivalents. Respirometry, ATP turnover, and leak assays can constrain consequences through an observation model. | They are not molecular proton currents, OCR, or ATP-production rates. |
| \(G_\infty,\rho_\infty,\mathcal S(z_W)\) | State targets | Derived latent quantities | Algebraic targets that define the ODE relaxation terms. | They are not equilibrium measurements or separate biological species. |
| \(f_A^{support}\) | Algebraic ATP-synthase support fraction | Derived readout | A bounded model diagnostic based on prescribed workload and modeled ATP-associated return. | It is not an oxidative fraction measured by OCR, ATP concentration, or glycolytic fraction. |
| Raw voltage-probe signal, matrix/external pH reporter ratios, 3D segmentation features, cell size, mitochondrial mass, FUCCI/PCNA state, division, death, and arrest | Experimental measurements and controls | Direct observables | Retained in source data before any mapping to model quantities. | These should not be collapsed into a model state before calibration and quality control. |
| OCR, ECAR with CO\(_2\) correction, ATP/ADP, NAD(P)H/FAD, ROS/redox reporters, damage markers, cristae measurements, and protein-signaling panels | Functional validation data | Direct observables or calibrated proxies, assay dependent | Used to constrain flux consequences and latent-state hypotheses. | No single item directly measures \(W\), \(\rho\), \(j_{pump}\), or \(j_{ATP}\). |

Model parameters such as \(k_{q\sigma}\), \(k_{H\sigma}\), \(\alpha_W\), and \(k_W\) are coefficients, not observables. They become estimable only after an observation model, experimental perturbation design, and identifiability analysis have been specified.

## 2. Replace composite \(\sigma\) with separable protocol axes

### 2.1 Exact pathway audit

In `src/model_circuit.py`, the same scalar \(\sigma\) enters five distinct equations:

1. respiratory/redox availability:
   \[
   q=\exp(-k_{q\rho}\rho-k_{q\sigma}\sigma);
   \]
2. proton leak:
   \[
   j_{\mathrm{leak}}=g_{H0}\ell(G)
   \exp(k_{H\rho}\rho+k_{H\sigma}\sigma)P;
   \]
3. slow impairment:
   \[
   \rho_\infty=\rho_0+k_{\rho\sigma}\sigma+k_{\rho P}d_P+k_{\rho D}D_c;
   \]
4. controller gain scheduling:
   \[
   K_P=K_0(1+k_\sigma\sigma+k_\rho\widehat\rho);
   \]
5. selector drive:
   \[
   z_W=
   \frac{\alpha_\sigma\sigma+\alpha_\rho\widehat\rho+
   \alpha_Gd_G+\alpha_Pd_P+\alpha_WW-\theta_W}{w_W}.
   \]

The present continuation therefore follows one arbitrary diagonal through a multidimensional intervention space. A numerical threshold along that diagonal is well defined computationally, but it has no unique experimental interpretation.

### 2.2 Proposed decomposed input vector

Replace the experimental interpretation of \(\sigma\) with

\[
\mathbf u(t)=
\left[u_R(t),u_L(t),u_D(t),u_S(t),u_K(t)\right]^{\mathrm T},
\]

where each component has its own unit or normalization:

\[
q=\exp[-k_{q\rho}\rho-\beta_Ru_R],
\]

\[
j_{\mathrm{leak}}=g_{H0}\ell(G)
\exp(k_{H\rho}\rho+\beta_Lu_L)P,
\]

\[
\rho_\infty=\rho_0+\beta_Du_D+k_{\rho P}d_P+k_{\rho D}D_c,
\]

\[
z_W=\frac{\beta_Su_S+\alpha_\rho\widehat\rho+\alpha_Gd_G+
\alpha_Pd_P+\alpha_WW-\theta_W}{w_W},
\]

\[
K_P=K_0(1+\beta_Ku_K+k_\rho\widehat\rho).
\]

The current model is recovered only along the special computational path

\[
u_R=u_L=u_D=u_S=u_K=\sigma
\]

with the corresponding coefficients set to their current values. The five new axes must not share units, ranges, or fitted coefficients by default.

### 2.3 Candidate operational axes

| Axis | Exact model path | Plausible experimental manipulation | Required exposure/response check | Experimental readiness and caveat |
| --- | --- | --- | --- | --- |
| \(u_R\): respiratory-availability load | Only the exogenous term in \(q\) | Controlled oxygen/substrate availability or a titrated partial ETC perturbation selected for reversibility | Dissolved oxygen and administered concentration; NAD(P)H/FAD response; basal and maximal OCR; ATP/ADP; washout kinetics | Moderate. ETC inhibitors and hypoxia also alter ROS, leak, and signaling. The experiment must measure these cross-effects and cannot assume pathway purity. |
| \(u_L\): proton-leak load | Only the exogenous term in \(j_{\mathrm{leak}}\) | Low, sublethal doses of a validated protonophore such as BAM15, or inducible UCP expression when appropriate | Concentration in medium; calibrated \(V\) and \(\Delta pH\); oligomycin-state OCR/leak response; plasma-membrane potential; ATP/ADP; survival | Best initial candidate for a titratable axis, but still pleiotropic. BAM15 was selected as a mitochondrial uncoupler with less plasma-membrane conductance than FCCP; this does not make it a pure model parameter. |
| \(u_D\): exogenous injury/oxidant drive | Only the external term in \(\rho_\infty\) | Controlled, time-limited mitochondrial oxidant challenge, for example MitoParaquat or calibrated photo-oxidation, followed by washout | Contemporaneous administered exposure or proximal target engagement; compartment-targeted redox signal; downstream lipid/protein/mtDNA damage panel; respiratory reserve; recovery, death, and arrest. Exposure AUC is balanced separately as a protocol covariate, not substituted for \(u_D(t)\). | Moderate to low. Injury necessarily affects other pathways. It is useful as an input pulse for estimating slow impairment kinetics, not as a clean “\(\rho\) dose.” |
| \(u_S\): selector-bias input | Only the exogenous term in \(z_W\) | No current intervention. A candidate becomes eligible only after matched-state profiling nominates a signaling node and an acute, reversible perturbation is available. | Target engagement; unchanged \(u_R,u_L,u_D\) exposure; immediate effect on branch maintenance; rescue or reversibility | Not currently operational. It may be varied computationally, but it must not be presented as experimentally controllable until a molecular realization is supported. |
| \(u_K\): gain-scheduling input | Only the exogenous term in \(K_P\) | No established intervention. Candidate metabolic signaling pathways can be screened, but a manipulation must alter feedback gain without simply changing leak, respiratory capacity, or viability. | Closed-loop response to a small calibrated perturbation around each state; target engagement; no direct change in the imposed axis | Not currently operational. Retain as a computational axis or fix it until data justify a biological mapping. |

The decomposition is conservative in two ways. First, it allows the model to ask which physical or signaling route can support the history effect rather than assuming that one compound activates them all in fixed proportions. Second, it makes failure informative: if coexistence exists only along the artificial diagonal and not along any experimentally addressable one-axis or sparse combination, the biological interpretation should be withdrawn.

### 2.4 Computational analyses required before a cellular history experiment

For each axis, and then for selected two-axis combinations:

1. hold the other exogenous axes at baseline;
2. perform ascending, descending, and equal-AUC order-swapped protocols;
3. refine any two same-input periodic responses with the phase map;
4. report complete Floquet spectra, command saturation, state-bound contacts, and viability-relevant readouts;
5. continue the periodic branch in that axis and retain “fold candidate” unless independently solved;
6. repeat the geometry and selector loop-decomposition on the same axis;
7. define the experimentally targeted final condition from a one-axis coexistence interval, not from the current \(\sigma=0.2\) value.

The primary cellular protocol should use the most selective axis that (i) supports two refined attracting responses in the decomposed model, (ii) has an adequate assay dynamic range, and (iii) does not place either modeled state exclusively at an actuator or state bound.

## 3. Operationalize \(W\) and \(\rho\) without relabeling biomarkers

### 3.1 \(W\): latent selector/override

The implemented \(W\) has four defining properties:

1. it evolves on an approximately 8-h seed time scale;
2. it integrates exogenous selector bias, impairment, geometry deficit, protonic deficit, and self-feedback;
3. it acts directly on the plant only through loss of pump authority,
   \[
   u=u_{\mathrm{raw}}(1-k_WW);
   \]
4. its self-feedback is the intervention removed in the current ablation.

A molecular candidate should therefore not be selected merely because it changes under stress. It must show state persistence at the same final condition and a causal effect on maintenance of the low-PMF/high-\(W\) response.

#### Candidate \(W\) proxy panel

| Panel component | Candidate measurements | Relevance to \(W\) | Limitation |
| --- | --- | --- | --- |
| Effective respiratory authority | Maximal and spare respiration, substrate-specific respiratory capacity, complex activity, ATP/ADP response to a small workload perturbation | Tests the predicted reduction in effective pump authority | These readouts are also altered directly by \(u_R\), \(u_L\), mitochondrial mass, and injury. |
| Mitochondrial stress signaling | OMA1 activation/OPA1 processing; DELE1–HRI–eIF2\(\alpha\)–ATF4 signaling; mitochondrial proteostasis markers | Supplies candidates for a self-maintaining stress relay | No listed pathway is assumed to be \(W\). OPA1 also changes cristae and \(G\)-related observables. |
| Energy-sensing signaling | AMPK/ACC and mTOR/S6 state, ATP/ADP, NAD(P)H/FAD | Tests whether a history-selected signaling state accompanies pump-authority loss | These can be consequences rather than causes and are phase dependent. |
| Redox/ROS state | Compartment-targeted redox/ROS reporters and NAD(P)H/FAD | Tests a possible redox-supported feedback loop | Probe specificity and perturbation are substantial; ROS is not a scalar. |
| Mitochondrial quality control | PINK1/Parkin recruitment, mitophagy flux, protease and chaperone responses | Tests persistent quality-control states | Often slower than seed \(W\) and overlaps with \(\rho\). |

The panel should be modeled as an observation vector,

\[
\mathbf y_W(t)=\boldsymbol\Lambda_W W(t)+\mathbf B_W\mathbf c(t)+\boldsymbol\epsilon_W(t),
\]

where \(\mathbf c\) contains measured confounders such as phase, mitochondrial mass, \(V\), \(P\), cell size, and the decomposed input exposures. \(\boldsymbol\Lambda_W\) is not known in advance. A latent factor should be called “\(W\)-consistent” only after it is reproducible across perturbations and predicts branch assignment out of sample.

#### Acute causal test for a nominated \(W\) node

After both history-selected responses have been established at the same final input:

1. apply an acute, reversible or degron-based perturbation to the nominated maintenance node;
2. verify target engagement;
3. retain the same external \(u_R,u_L,u_D\) values and measure their cross-effects;
4. compare within-cell phase-resolved \(V\), \(\Delta pH\), \(P\), and morphology before and after perturbation;
5. include vehicle, inactive analogue or non-targeting degron, matched-toxicity, and rescue controls.

Examples for candidate discovery, not predetermined identifications, include ISRIB or genetic DELE1/HRI perturbation if the OMA1–DELE1–HRI–ISR panel is state specific, and mitochondria-targeted ROS buffering if a ROS relay is state specific. A successful experiment would justify mapping the intervention primarily to reduced \(\alpha_W\), increased \(\theta_W\), or altered \(u_S\) only if it does not directly change respiratory availability, leak, impairment exposure, or morphology. If those cross-effects occur, the intervention must be represented on multiple decomposed pathways.

The current manuscript should therefore say that removing \(\alpha_WW\) diagnoses the model architecture. It should not promise an experimental “feedback interruption” until a candidate passes the above criteria.

### 3.2 \(\rho\): latent slow impairment

The implemented \(\rho\) has a slower seed time scale of 30 h. Its target receives external injury drive, PMF deficit, and phase-programmed fragmentation; it reduces respiratory availability, increases leak, changes morphology, schedules gain, and drives \(W\).

#### Candidate \(\rho\) proxy panel

| Domain | Candidate measurements | Expected relationship | Limitation |
| --- | --- | --- | --- |
| Oxidative molecular injury | Mitochondrial lipid peroxidation, protein carbonylation, and mtDNA lesion burden | Persistent increase after an \(u_D\) pulse | Assays differ in compartment specificity and often require endpoint cohorts. |
| Respiratory reserve loss | Maximal/spare respiration normalized to mitochondrial mass; substrate-specific deficits | Persistent reduction consistent with impaired pump availability | Also reflects \(W\), substrate limitation, and cell-cycle phase. |
| Proteostasis and quality control | Mitochondrial chaperone/protease response, mitophagy flux, PINK1/Parkin, turnover | Slow response and recovery | May be protective rather than a damage measure. |
| Structural integrity | Cristae integrity in a validation subset, membrane integrity, swelling | Constrains severe impairment | Endpoint sampling and potential survivor bias. |
| Cell-state consequences | ATP/ADP, proliferation, phase arrest, apoptosis and membrane-integrity markers | Defines whether the modeled state remains biologically admissible | These are outcomes, not measurements of \(\rho\). |

The corresponding observation model is

\[
\mathbf y_\rho(t)=\boldsymbol\Lambda_\rho\rho(t)
+\mathbf B_\rho\mathbf c(t)+\boldsymbol\epsilon_\rho(t).
\]

Again, no component is \(\rho\) by itself. A pulse–washout design should estimate whether a common slow latent component explains multiple impairment markers after accounting for phase, mass, and \(W\)-candidate signals.

#### Perturbation logic for \(\rho\)

- Excitation: use a calibrated, time-limited \(u_D\) pulse and washout. MitoParaquat is an example of a mitochondria-targeted redox cycler, but it may affect respiratory availability and must be represented accordingly.
- Attenuation: use a mechanism-matched antioxidant, repair, proteostasis, or quality-control intervention selected from the observed panel.
- Discrimination from \(W\): a \(W\)-maintenance perturbation is expected to change pump-authority behavior on the order of hours without immediately erasing molecular injury, whereas a \(\rho\)-directed rescue should follow slower repair/turnover kinetics. If data do not separate these time scales or consequences, the two-state abstraction should be reduced rather than forced onto the data.

## 4. Operationalize \(G\) as a multidimensional morphology observable

### 4.1 Primary observable

Define a preregistered, phase-resolved 3D feature vector

\[
\mathbf g(t)=
\begin{bmatrix}
\text{mitochondrial volume/cell volume},&
\text{potential-independent mitochondrial mass},&
\text{object number},&
\text{connected-component fraction},&
\text{total and mean branch length},&
\text{junction density},&
\text{endpoint density},&
\text{aspect ratio},&
\text{tortuosity},&
\text{network motility}
\end{bmatrix}^{\mathrm T}.
\]

Recommended acquisition and analysis safeguards are:

- use a genetically encoded or otherwise potential-independent mitochondrial marker for morphology and mass;
- acquire 3D stacks at a sampling rate that does not alter division time, OCR, or reporter calibration;
- validate segmentation against manually annotated blinded images across all treatment states;
- freeze preprocessing, segmentation, feature definitions, and exclusion rules before the primary analysis;
- retain the full vector and masks in source data.

Modern tools can extract hierarchical volume, branch, junction, shape, and movement features from 2D/3D time series, but software output is not automatically biological validation. The pipeline should be benchmarked in the selected cell system.

### 4.2 Relation between \(\mathbf g\) and scalar \(G\)

The full \(\mathbf g(t)\) vector is the experimental endpoint. A scalar \(G_{\mathrm{obs}}\) may be defined only if:

1. a dimensional-reduction or supervised mapping is trained in a separate calibration dataset;
2. the sign and scaling are frozen before testing history dependence;
3. it reproduces across imaging days and independent clones;
4. residual features are reported so that a scalar does not hide opposite structural changes.

A possible observation model is

\[
G_{\mathrm{obs}}(t)=
\operatorname{clip}\!\left[
G_0+\mathbf b_G^{\mathrm T}
\mathbf z_{\mathbf g}(t),G_{\min},G_{\max}
\right],
\]

where \(\mathbf z_{\mathbf g}\) contains standardized features and \(\mathbf b_G\) is frozen after calibration. This is a proxy for the reduced state \(G\), not a measurement of all geometry-to-physics maps.

### 4.3 Separate calibration of \(a(G),v(G),c(G),\ell(G)\)

**Light-microscopy network morphology alone cannot identify \(a(G)\), \(v(G)\), \(c(G)\), or \(\ell(G)\).** Each map needs an independent assay:

| Map | Physical interpretation | Required independent constraint |
| --- | --- | --- |
| \(a(G)\) | Relative inner-membrane surface area/capacitance | Quantitative 3D electron microscopy or tomography in matched endpoint subsets; an ultrastructural membrane-surface estimate, not network length alone |
| \(v(G)\) | Relative matrix buffering volume | 3D matrix-volume segmentation with calibration against ultrastructure; cell and mitochondrial-mass normalization |
| \(c(G)\) | Cristae-associated pump and ATP-return capacity | Cristae density/organization by super-resolution or EM plus OXPHOS-complex/ATP-synthase abundance or functional capacity |
| \(\ell(G)\) | Relative proton-leak density | Oligomycin-state respirometry combined with calibrated \(V\) and \(\Delta pH\), or another explicit proton-conductance observation model |

Network-topology perturbations and cristae perturbations should be separated where feasible. Inducible DRP1 or MFN manipulations can test topology, while OPA1-based experiments can test cristae-related effects; all require rescue and respiratory controls because none is geometry-only. A perturbation that changes \(\mathbf g\) without the predicted protonic response falsifies the corresponding geometry map even if morphology visibly changes.

## 5. Calibrate \(V\) and physical \(\Delta pH\)

### 5.1 \(V=-\Delta\psi\)

The preferred design estimates both mitochondrial and plasma-membrane potentials in millivolts. A validated example uses a cationic mitochondrial probe together with a plasma-membrane-potential indicator and internal calibration points. A non-quench TMRM protocol without such correction is acceptable only for relative \(V\), not absolute \(V\) or \(P\) in mV.

Required controls:

1. K\(^+\)/valinomycin or another validated in situ calibration across the expected range;
2. complete mitochondrial depolarization control and an internal plasma-membrane-potential calibration;
3. proof that the selected probe is in its non-quench regime;
4. potential-independent mitochondrial mass/volume measurement;
5. dye loading, efflux, binding, bleaching, phototoxicity, and temperature controls;
6. spectral unmixing and reporter-expression controls in the multiplex configuration;
7. demonstration that repeated imaging does not change OCR, cell-cycle duration, arrest, division, or survival.

The “unbiased millivolts” TMRM plus plasma-membrane-potential protocol provides one experimentally grounded starting point for this calibration ([Gerencser, 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9377305/)). It should still be validated in the chosen cell type and microfluidic medium.

### 5.2 Physical \(\Delta pH\)

Measure matrix pH and the declared outside-compartment pH contemporaneously:

\[
\Delta pH(t)=pH_m(t)-pH_o(t).
\]

Requirements:

1. ratiometric, compartment-targeted reporters with nonoverlapping spectra;
2. in situ multi-point high-K\(^+\)/nigericin calibration for each compartment;
3. dynamic-range, temperature, bleaching, expression-level, and redox-sensitivity checks;
4. a prespecified definition of \(o\). The intermembrane space is physically closest to the model boundary. If cytosolic pH is used, it must be labeled an approximation and validated under every input history; culture-medium pH is not a substitute;
5. parallel validation cohorts if the full multiplex perturbs cell physiology.

Simultaneous two-compartment ratiometric pH imaging with in situ ionophore calibration has been demonstrated and provides a methodological starting point ([Hanson et al., 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6120727/)).

### 5.3 Propagate calibration uncertainty

For \(H=\gamma_T\Delta pH\) and \(P=V+H\),

\[
\operatorname{Var}(P)=
\operatorname{Var}(V)+\gamma_T^2\operatorname{Var}(\Delta pH)
+2\gamma_T\operatorname{Cov}(V,\Delta pH).
\]

Ignoring the numerical guard away from \(V=0\),

\[
\frac{\partial h}{\partial V}=-\frac{H}{V^2},
\qquad
\frac{\partial h}{\partial\Delta pH}=\frac{\gamma_T}{V},
\]

and

\[
\frac{\partial\chi_H}{\partial V}=-\frac{H}{P^2},
\qquad
\frac{\partial\chi_H}{\partial\Delta pH}=\frac{\gamma_T V}{P^2}.
\]

Uncertainty bands should be generated by covariance-aware delta propagation or bootstrap resampling of the full calibration pipeline. \(V\) and \(\Delta pH\) remain the primary endpoints. \(P\), \(h\), and \(\chi_H\) should be reported with propagated uncertainty and never treated as independent observations in an information matrix.

## 6. Lineage-resolved matched-final-condition protocol

### 6.1 Cell system and pilot gates

A defensible starting system is a nontransformed, proliferating human line such as hTERT-RPE-1 carrying a validated PIP-FUCCI/PCNA phase reporter and a potential-independent mitochondrial marker. This is a proposed starting system, not a universal biological reference. The selected line must meet the following gates before the history experiment:

- stable cycling without synchronization;
- accurate phase transitions and mitosis annotations;
- reporter expression that does not alter phase duration, respiration, or morphology;
- sufficient calibration precision for \(V\) and both pH compartments;
- microfluidic compatibility and low lineage loss;
- reproducible response to at least one decomposed input axis.

PIP-FUCCI was developed to improve phase-boundary assignment relative to the original FUCCI system and was tested in hTERT-RPE-1 cells ([Grant et al., 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6342071/)).

### 6.2 Randomized history arms

Select one decomposed axis \(u_j\) only after computational one-axis continuation identifies a same-input coexistence interval and experimental calibration identifies a nonlethal dynamic range. Randomize cells or, where technically possible, sister-cell lineages across:

1. **Ascending history:** low \(u_j\) followed by a ramp or steps to the final \(u_j^\ast\).
2. **Descending history:** high but admissible \(u_j\) followed by a ramp or steps down to the same \(u_j^\ast\).
3. **Equal-AUC order pair A:** low then high exposure, followed by \(u_j^\ast\).
4. **Equal-AUC order pair B:** high then low exposure with identical durations and integrated administered exposure, followed by \(u_j^\ast\).
5. **Final-condition control:** maintained at or transferred directly to \(u_j^\ast\) without the extreme history.
6. **Vehicle and calibration controls.**

Record administered input and an axis-specific exposure check. The matched period begins only after both histories are within a prespecified exposure-equivalence margin at \(u_j^\ast\).

### 6.3 Observation period and sampling

- Follow every randomized cell and descendant for at least six completed cell cycles after the matched final condition, or until a prespecified convergence rule is met. Six cycles exceed the current model’s five-cycle recovery criterion while avoiding a claim that five cycles is universal biology.
- Align each trajectory to observed G1/S, S/G2, mitosis, and birth events, not to a fixed 24-h clock.
- Acquire sufficient low-phototoxicity samples to reconstruct at least 12 phase bins per completed cycle when technically feasible. If this is not feasible, use an equal-budget design selected by prospective information analysis.
- Analyze all randomized lineages for death, arrest, division, and missingness. The primary recurring-state analysis is restricted to viable cycling lineages, but the full randomized cohort and reasons for exclusion remain mandatory outcomes.
- Perform independent biological replicates across days and at least two independently generated reporter clones. A second cell system is a replication target, not a prerequisite for the first mechanistic test.

### 6.4 Primary multivariate endpoint

Let

\[
\mathbf y_{i,n}(\phi)=
\left[
V,\Delta pH,P,\mathbf z_{\mathbf g}
\right]^{\mathrm T}
\]

denote the calibrated, phase-aligned waveform for lineage \(i\) and completed cycle \(n\). \(P\) is included for interpretation but not counted as independent of \(V\) and \(\Delta pH\) in inferential degrees of freedom.

Define:

- a within-lineage recurrence distance \(C_{i,n}=d[\mathbf y_{i,n},\mathbf y_{i,n-1}]\);
- a history-group separation \(D_n=d[\overline{\mathbf y}_{A,n},\overline{\mathbf y}_{B,n}]\);
- an assay closure threshold \(C_{\max}\) from the 95th percentile of adjacent-cycle distances in stable final-condition controls;
- an equivalence margin \(M_{\mathrm{eq}}\) from calibration precision and biological repeatability, not from the desired hypothesis.

Operational support for history-dependent recurring responses requires all of the following:

1. administered exposure is equivalent at \(u_j^\ast\);
2. each history group shows recurrence for at least two consecutive completed cycles, with uncertainty on \(C\) below \(C_{\max}\);
3. between-history separation persists over those cycles and its confidence interval excludes \(M_{\mathrm{eq}}\);
4. separation remains after adjustment for observed phase, mitochondrial mass, cell size, reporter level, clone, day, and lineage;
5. the result is present within continuously tracked viable lineages and is not generated by differential survival, arrest, or division.

A hierarchical functional model should include lineage nested within clone and experimental day, with history as a randomized effect and phase as observed time. Missingness, death, and arrest are outcomes rather than silently censored data.

### 6.5 How the protocol excludes alternatives

| Alternative explanation | Required control and decision |
| --- | --- |
| Slow recovery | Continue beyond the model-informed recovery horizon. Monotonic convergence to one waveform without two-cycle recurrence fails the hysteresis criterion. Fit and compare a common-attractor relaxation model. |
| Cumulative injury | Use equal-AUC order-swapped histories; measure the \(\rho\)-proxy panel, respiratory reserve, ATP/ADP, membrane integrity, and apoptosis. Separation that tracks injury load rather than order is not evidence for two admissible regulated responses. |
| Cell-cycle redistribution | Use observed PIP-FUCCI/PCNA transitions, align by biological phase, and report phase-duration changes and checkpoint arrest. A population difference that disappears after lineage-phase alignment is not mitochondrial hysteresis. |
| Survival selection | Track every starting cell and descendant, report competing death/arrest/division outcomes, and perform within-lineage analyses. A terminal difference present only among selected survivors fails the primary interpretation. |
| Mitochondrial-mass or cell-size change | Normalize and adjust using potential-independent mitochondrial mass, total mitochondrial volume, and cell volume. |
| Reporter artifact | Use internal calibrations, independent reporter clones, spectral controls, and a validation cohort with an orthogonal assay. |
| Irreversible damage | Demonstrate reversible switching or state maintenance without progressive damage. A persistent low-PMF state accompanied by irreversible injury should be classified as an injury/failure state. |
| Actuator-limited failure | Require ATP/ADP, respiratory reserve, division, and viability compatibility. If only the low-PMF branch is viable at a saturated command, do not call both branches regulated energetic states. |

### 6.6 Feedback-maintenance challenge

Only after a candidate \(W\) node has been nominated should a feedback-collapse experiment be performed. Establish both history-selected states at \(u_j^\ast\), then randomize within each state to candidate perturbation or control. The predicted effect is a state-dependent loss of persistent branch separation, not merely an acute fall in \(V\).

Interpretation requires:

- target engagement;
- unchanged final input exposure;
- no differential toxicity or arrest;
- no direct clamping of \(V\), \(\Delta pH\), leak, or respiratory availability;
- recovery or rescue when the perturbation is removed or the target is restored.

Failure of one candidate rejects that molecular candidate, not the abstract possibility of selector feedback. Failure of all prospectively nominated and adequately engaged candidates, combined with persistent separation, would motivate a different realization of \(W\). Conversely, absence of same-input recurring separation in the primary history experiment rejects the current biological hysteresis prediction before a \(W\) challenge is informative.

## 7. Explicit falsification criteria

The biological interpretation is rejected or narrowed if any of the following prespecified outcomes occurs:

1. **No one-axis mechanism:** the decomposed model shows coexistence only along the artificial diagonal \(u_R=u_L=u_D=u_S=u_K\), with no experimentally addressable one-axis or sparse combination.
2. **No persistent matched-input separation:** calibrated phase-resolved \(V\), \(\Delta pH\), and morphology trajectories are equivalent after the final input is matched and the observation horizon exceeds the recurrence gate.
3. **Only slow relaxation:** history groups converge toward one waveform and never satisfy separate within-group recurrence.
4. **Only injury or failure:** separation is explained by irreversible damage, loss of respiratory reserve, death, arrest, or an actuator-limited nonviable state.
5. **Only population selection:** the effect disappears in continuous lineage or sister-cell analysis after accounting for survival and division.
6. **Only phase redistribution:** the effect disappears after alignment to observed cell-cycle transitions.
7. **No geometry relation:** preregistered morphology changes do not predict the proposed \(a/v\), \(c\), or \(\ell\) consequences under orthogonal topology and cristae perturbations.
8. **No calibrated protonic difference:** raw probe separation disappears after correction for plasma-membrane potential, mitochondrial mass, pH reference, and reporter effects.
9. **No candidate feedback causality:** a nominated \(W\) node with verified target engagement and pathway selectivity does not alter state maintenance. This rejects that candidate realization; it does not by itself reject all possible selector mechanisms.
10. **Observation model failure:** no stable, out-of-sample mapping from the \(W\), \(\rho\), or \(G\) proxy panels to their proposed latent states can be obtained. The model should then be reduced to directly supported variables rather than retaining unidentifiable states.

## 8. Manuscript-ready material

### 8.1 Proposed table

**Table X. Experimental status and operationalization of model variables.**

| Quantity | Model status | Experimental status | Proposed observation or manipulation |
| --- | --- | --- | --- |
| \(\sigma\) | Composite imposed continuation coordinate | Not a biological dose | Replace experimentally by separately calibrated respiratory-availability, leak, injury, selector-bias, and gain-scheduling axes |
| \(V=-\Delta\psi\) | Integrated physical state | Calibrated observable | Joint mitochondrial and plasma-membrane potential assay with internal millivolt calibration and potential-independent mass control |
| \(\Delta pH=pH_m-pH_o\) | Integrated physical state | Calibrated observable | Separately calibrated matrix and declared outside-compartment pH reporters |
| \(G\) | Integrated reduced morphology state | Composite proxy | Frozen mapping from preregistered 3D volume, connectivity, branch, junction, shape, and motility features; raw feature vector remains primary |
| \(\rho\) | Integrated slow impairment state | Latent | Multivariate oxidative injury, respiratory reserve, proteostasis, quality-control, and integrity panel with pulse–washout kinetics |
| \(W\) | Integrated selector/override state | Latent | Multivariate respiratory-authority and stress-signaling panel; causal identity requires acute state-maintenance perturbation and rescue |
| \(P=V+\gamma_T\Delta pH\) | Derived PMF magnitude | Derived readout | Calculate from calibrated \(V\) and \(\Delta pH\) with covariance-aware uncertainty |
| \(h=P/(V+\varepsilon_V)\) | Descriptive ratio | Derived readout | Report only as PMF-to-voltage magnitude ratio; not power or capacity |
| \(\chi_H=H/(P+\varepsilon_V)\) | Bounded chemical fraction | Derived readout | Calculate from calibrated components; not independent information |
| \(a,v,c,\ell\) | Hypothesized geometry maps | Separately constrained latent maps | EM/tomography, 3D volume, cristae/capacity assays, and proton-leak observation model, respectively |

### 8.2 Methods wording

> **Experimental status and observation hierarchy.** We distinguished imposed inputs, integrated states, direct observables, calibrated proxies, and algebraically derived readouts. The model states \(V\) and physical \(\Delta pH\) correspond to calibratable biophysical quantities, whereas \(G\) is a reduced morphology state and \(\rho\) and \(W\) are latent states without unique molecular measurements. \(P=V+\gamma_T\Delta pH\), \(h=P/(V+\varepsilon_V)\), and \(\chi_H=H/(P+\varepsilon_V)\) are derived from \(V\) and \(\Delta pH\) and were not treated as independent observations. A prospective experiment would define \(G\) from a frozen mapping of preregistered 3D morphology features and would constrain \(\rho\) and \(W\) through explicit multivariate observation models rather than single biomarkers.

> **Decomposition of the disturbance coordinate.** The scalar \(\sigma\) is a computational continuation coordinate that simultaneously reduces respiratory/redox availability, increases proton leak, increases the impairment target, schedules controller gain, and drives the selector. It therefore has no unique experimental unit and its numerical switching brackets cannot be mapped to a drug dose. For prospective testing, we define separate input axes \(u_R,u_L,u_D,u_S,u_K\) acting on those five pathways, respectively. The present model corresponds to the special diagonal path on which all axes vary together. Coefficients and ranges for the decomposed axes remain to be calibrated; no equivalence between administered compound concentration and a model-axis value is assumed.

> **Prospective matched-final-condition test.** Cells would be tracked continuously through randomized ascending, descending, and equal-cumulative-exposure order-swapped histories on one calibrated input axis, followed by an identical final condition for at least six completed cell cycles. Trajectories would be aligned to observed phase transitions and mitosis. The primary endpoint would require both within-history recurrence and persistent between-history separation of calibrated \(V\), physical \(\Delta pH\), and a preregistered morphology feature vector after matching final exposure, phase, lineage, mitochondrial mass, viability, and cell size. Death, arrest, division, and missingness would be reported for all randomized lineages.

### 8.3 Results wording based on the pathway audit

> Inspection of the model equations showed that \(\sigma\) enters five distinct pathways: redox availability, proton leak, impairment accumulation, controller gain scheduling, and selector drive. The continuation in \(\sigma\) therefore characterizes one composite direction through input space rather than a dose–response relation for a specified intervention. The reported \(\sigma\) switching intervals are computational brackets and cannot be transferred directly to an experiment. This pathway audit motivates separate continuation and history tests along experimentally calibrated respiratory-availability, leak, and injury axes, while selector-bias and gain-scheduling inputs remain computational until molecular candidates are identified.

### 8.4 Discussion wording

> The variables differ in experimental status. \(V\) and physical \(\Delta pH\) can be estimated with compartment-appropriate calibration, and \(P\), \(h\), and \(\chi_H\) can then be calculated with propagated uncertainty. By contrast, \(W\) and \(\rho\) are latent coordinates that summarize selector and impairment dynamics; no current biomarker is equivalent to either variable. Likewise, \(G\) is an operational reduction of a multidimensional morphology phenotype and cannot identify inner-membrane area, matrix volume, cristae-associated capacity, or proton-leak density from light-microscopy topology alone. These distinctions restrict the current result to a model-based, falsifiable mechanism and define the observation models required before parameter estimation or biological identification.

> The selector-self-feedback ablation is presently an architectural diagnosis. A biological feedback-collapse experiment becomes interpretable only after matched-final-condition profiling nominates a state-specific maintenance node and an acute perturbation is shown not to change the imposed respiratory, leak, injury, or morphology pathways directly. Until then, the experimental prediction is persistent phase-resolved voltage–pH–morphology separation under a calibrated matched final input; interruption of a named positive-feedback loop is a second-stage test rather than a currently available intervention.

### 8.5 Conclusion wording

> The model establishes a mathematically plausible history-dependent mechanism and specifies how it can be rejected experimentally. Its central prospective test is not a response to the composite coordinate \(\sigma\), but persistent lineage-resolved separation of calibrated voltage, physical pH difference, and multidimensional morphology under one identical, experimentally defined final input. \(W\) and \(\rho\) remain latent hypotheses, and geometry-to-physics maps require independent structural and functional calibration. Failure to observe recurring same-input separation after phase, mass, viability, injury, and selection controls would reject the proposed biological interpretation.

### 8.6 Figure 2 revision instructions

Figure 2 should visually encode the same hierarchy:

- replace the single “disturbance \(\sigma\)” box with the five-axis input vector and show each arrow to its exact pathway;
- label \(W\) and \(\rho\) “integrated latent states”;
- label \(V\) and \(\Delta pH\) “integrated physical states; calibrated experimentally”;
- replace the ideal-observer implication that \(\rho\) is measured with an explicit observation-model box;
- show \(\mathbf g(t)\rightarrow G_{\mathrm{obs}}\) and separate \(a,v,c,\ell\) calibration routes;
- group \(H,P,h,\chi_H,\eta_P\) as derived readouts and indicate that only \(P,h,\chi_H\) follow from calibrated \(V,\Delta pH\), whereas \(\eta_P\) additionally requires the model reference \(P_{sp}\).

## 9. Prioritized remediation

### P0 — required for scientific correctness before submission

1. State throughout the manuscript and Fig 2 that \(\sigma\) is a composite computational coordinate, not an experimental dose; remove any implication that its numerical switching brackets directly guide dosing.
2. Add the model-to-experiment table and classify \(W\) and \(\rho\) as latent, \(G\) as a composite morphology proxy, \(V\) and physical \(\Delta pH\) as calibrated quantities, and \(P,h,\chi_H\) as derived.
3. Replace the claim that biological branch separation “should collapse when positive feedback is interrupted” with the two-stage wording above: \(\alpha_W\) ablation is architectural until a molecular candidate and selective intervention are identified.
4. Remove direct observation of \(\rho\) from the Fisher-information design. Recompute with a declared observation operator using measurable \(V\), two-compartment pH, and multidimensional morphology; add candidate \(\rho\) proxies only as explicitly modeled proxy channels.
5. Specify calibration and confounder controls for mitochondrial and plasma-membrane potential, matrix and outside pH, mitochondrial mass, reporter effects, phase, survival, arrest, and lineage.
6. Add falsification and recurrence criteria that distinguish persistent same-input responses from slow recovery, cumulative injury, phase redistribution, actuator failure, and population selection.
7. Explicitly state that light-microscopy morphology cannot identify \(a(G),v(G),c(G),\ell(G)\), and restrict geometry claims to hypotheses until separately calibrated.

### P1 — required for a defensible prospective mechanism paper

1. Implement \(u_R,u_L,u_D,u_S,u_K\) as separate model inputs and reproduce continuation, stability, saturation, recovery, and loop-ablation analyses along each experimentally plausible axis.
2. Select a primary experimental axis only if decomposed continuation supports two refined locally attracting responses in a nonlethal, non-bound-dominated range.
3. Replace scalar-only \(G\) comparisons with the full preregistered 3D morphology vector and define a frozen scalar observation model only if cross-validated.
4. Redesign the local sensitivity-information analysis under equal acquisition budgets, calibration covariance, temporal correlation, missing lineages, and a measurable-output observation operator.
5. Test variable cell-cycle durations and phase pauses computationally, ideally using measured phase trajectories.
6. Preregister the lineage-resolved history protocol, equivalence margins, closure metric, observation horizon, exclusion rules, and hierarchical analysis.

### P2 — strong follow-up and biological-validation work

1. Run the calibrated matched-final-condition pilot with ascending, descending, equal-AUC order-swapped, and final-condition control histories.
2. Profile both recurring states to nominate \(W\)-consistent maintenance nodes and test one by acute reversible perturbation with rescue.
3. Fit and validate multivariate observation models for \(W\) and \(\rho\) across independent perturbations; reduce the state space if the latent factors are not recoverable.
4. Use super-resolution or volume EM in matched subsets to constrain \(a,v,c\), and combine respirometry with calibrated PMF to constrain \(\ell\).
5. Replicate the result in an independent clone and a second justified cell system before making a general cell-biological claim.

## 10. Reference methods supporting feasibility, not variable identity

- Gerencser AA. Unbiased millivolts assay of mitochondrial membrane potential in intact cells. 2022. [PMCID: PMC9377305](https://pmc.ncbi.nlm.nih.gov/articles/PMC9377305/).
- Hanson GT et al. Imaging pH dynamics simultaneously in two cellular compartments using a ratiometric pH-sensitive mutant of mCherry. 2018. [PMCID: PMC6120727](https://pmc.ncbi.nlm.nih.gov/articles/PMC6120727/).
- Grant GD et al. Accurate delineation of cell cycle phase transitions in living cells with PIP-FUCCI. 2018. [PMCID: PMC6342071](https://pmc.ncbi.nlm.nih.gov/articles/PMC6342071/).
- Lefebvre AEYT et al. Nellie: automated organelle segmentation, tracking and hierarchical feature extraction in 2D/3D live-cell microscopy. 2025. [PMCID: PMC11978511](https://pmc.ncbi.nlm.nih.gov/articles/PMC11978511/).
- Kenwood BM et al. Identification of a novel mitochondrial uncoupler that does not depolarize the plasma membrane. 2014. [PMCID: PMC3953706](https://pmc.ncbi.nlm.nih.gov/articles/PMC3953706/).
- Robb EL et al. Selective superoxide generation within mitochondria by the targeted redox cycler MitoParaquat. 2015. [doi:10.1016/j.freeradbiomed.2015.08.021](https://doi.org/10.1016/j.freeradbiomed.2015.08.021).
- Guo X et al. Mitochondrial stress is relayed to the cytosol by an OMA1–DELE1–HRI pathway. 2020. [PMCID: PMC7147832](https://pmc.ncbi.nlm.nih.gov/articles/PMC7147832/).

These sources show that the proposed measurements and candidate perturbations are technically plausible. They do not establish that any assay or pathway is the biological identity of \(G\), \(\rho\), or \(W\).
