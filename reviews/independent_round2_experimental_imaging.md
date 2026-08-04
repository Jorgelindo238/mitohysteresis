# Independent review: quantitative mitochondrial cell biology and live-cell imaging

## Overall recommendation

**Major revision.** The manuscript presents a careful and unusually transparent computational construction, and the numerical distinction between two locally attracting periodic responses is potentially interesting. However, the central biological interpretation—mitochondrial hysteresis as an organizing principle of cell-cycle-programmed energetic control—is not yet experimentally operational. The most serious problems are not the existence calculations themselves, but the mapping from the composite disturbance \(\sigma\), latent selector \(W\), impairment state \(\rho\), and morphology index \(G\) to quantities that can be measured or selectively perturbed in cells. In its present form, the proposed “collapse after positive-feedback interruption” cannot be performed because the relevant positive-feedback mechanism has no biological identity.

I do not identify an intrinsically irreparable flaw. The paper could become acceptable as a computational hypothesis and experimental-design study if the authors (i) sharply delimit the biological claim, (ii) define a protocol that distinguishes attractor coexistence from slow relaxation, damage, cell-cycle redistribution, and population selection, and (iii) redo the information analysis using genuinely measurable outputs and realistic observation constraints. Experimental validation would substantially strengthen the paper, but a fully specified and quantitatively discriminating prospective protocol is the minimum needed if no biological data are added.

## Summary

The model integrates positive membrane-potential magnitude \(V=-\Delta\psi\), physical matrix-minus-outside \(\Delta pH\), a morphology index \(G\), impairment \(\rho\), and selector \(W\). A prescribed 24-h cell-cycle program supplies energetic and morphology references. The key computational result is coexistence, at \(\sigma=0.2\), of a high-PMF/low-\(W\) and a low-PMF/high-\(W\) periodic orbit, with a repelling continuation branch and two fold candidates. The low-PMF orbit has mean \(V=103.20\) mV and \(\Delta pH=0.2262\), versus 158.83 mV and 0.3518 for the high-PMF orbit, so the predicted separation is large enough in principle to be measured. Removing the model term \(\alpha_WW\) removes coexistence for the tested seeds. The manuscript appropriately acknowledges manual parameterization, actuator saturation of the high-\(W\) branch, and the absence of experimental fitting.

The work’s strongest prospective contribution is therefore not proof of a mitochondrial program, but a matched-final-condition, history-dependent prediction for jointly measured voltage, pH, and morphology. To be discriminating, that experiment must operate at the single-cell lineage level, use calibrated reporters, track true cell-cycle phase rather than elapsed clock time, and demonstrate a persistent recurring response rather than a long transient or accumulated injury.

## Major concerns, ranked

### 1. The proposed experiment does not yet distinguish hysteresis from slow recovery, cumulative injury, or population selection

**Severity: fatal to the current biological interpretation, but remediable.**

The manuscript defines operational hysteresis as distinct recurring responses under the same final input. That definition is appropriate, but the Discussion’s proposed “ascending, descending, and pulse–washout” experiment lacks decision criteria that would establish recurrence rather than delayed relaxation. This distinction is especially important because Fig 6F predicts that recovery after \(\sigma:1.2\rightarrow0\) requires five cycles by the waveform-distance criterion. A difference observed for one or two cell cycles could therefore be an ordinary slow transient within this model, not evidence of coexistence.

Different stress histories also differ in cumulative exposure and may select surviving subpopulations, change mitochondrial mass, arrest the cell cycle, or induce partly irreversible injury. Each of these can produce different mean voltage and morphology under the same nominal final dose without bistability.

The authors should preregister an operational endpoint: after both groups reach the identical final input, cells must be followed long enough to show repeatable phase-aligned trajectories with within-state closure and persistent between-state separation. Include equal-area-under-the-curve histories with different order, as well as ascending/descending paths, to separate path order from total exposure. Analyze continuously tracked cells and their lineages rather than comparing terminal population snapshots. Report death, division, arrest, mitochondrial mass, cell size, and lineage loss for every history.

### 2. The disturbance \(\sigma\) and the selector self-feedback are not experimentally addressable

**Severity: fatal to the stated falsification test in the current form; remediable by model and protocol revision.**

The Results explicitly state that \(\sigma\) simultaneously changes redox availability, leak, impairment, gain scheduling, and selector drive. No single drug dose or environmental variable has this mapping. Consequently, the numerical switching brackets \(\sigma=0.125\)–0.150 and 0.575–0.600 cannot guide an experiment, and two laboratories could implement biologically incompatible “stress” protocols while nominally testing the same prediction.

Likewise, Fig 6E removes the abstract coefficient \(\alpha_W\), but \(W\) has no measurement and no molecular candidate. The statement that the voltage–pH–morphology separation “should collapse when the sustaining positive feedback is interrupted” is not currently falsifiable: there is no defined intervention that changes \(\alpha_WW\) while preserving the external input and the other model couplings.

At minimum, split \(\sigma\) into experimentally separable inputs—for example, respiratory availability, proton leak, and damage/ROS drive—and show whether coexistence survives one-dimensional protocols in each. Select one concrete primary perturbation with measured intracellular exposure. Separately, either nominate a biologically plausible selector proxy and specify an acute intervention, or state that the self-feedback ablation is an architectural diagnosis rather than an immediately testable prediction. A useful discovery path would compare the two history-selected states by redox, ROS, kinase, proteostasis, and respiratory-reserve readouts, then perturb a candidate feedback node *after* the states are established.

### 3. Quantitative reconstruction of \(P=V+\gamma_T\Delta pH\) requires a much stricter measurement model

**Severity: major, remediable.**

The predicted branch differences are favorable for detection, but conventional potentiometric dyes do not provide absolute \(V\) without calibration and are sensitive to mitochondrial mass, dye loading, efflux, quenching, plasma-membrane potential, and phototoxicity. The low-PMF branch may itself change reporter accumulation, creating an apparent separation. Matrix pH alone is also insufficient: physical \(\Delta pH\) requires a contemporaneous cytosolic or external reference.

The manuscript should specify:

- a non-quench or ratiometric \(\Delta\psi\) strategy, calibration across the expected range, and measurement or control of plasma-membrane potential;
- matrix-targeted and cytosolic/external pH reporters with in situ high-K\(^+\)/nigericin calibration, dynamic-range and bleaching checks;
- mitochondrial-mass normalization independent of potential;
- temporal resolution, reporter-expression limits, spectral unmixing, and controls showing that multiplex imaging does not itself alter respiration or the cell cycle;
- uncertainty propagation from \(V\) and both pH measurements into \(H\), \(P\), \(h\), and \(\chi_H\).

The text is correct that \(h=P/V\) is not power or capacity. Experimentally, \(h\) should remain a secondary derived ratio; the primary endpoint should use the joint \(V\), \(\Delta pH\), and \(P\) trajectories with their calibration uncertainty.

### 4. \(G\) does not define the four physical geometry maps, and the results themselves show that direct geometry effects are weak

**Severity: major, remediable.**

Fig 1 depicts network fusion/fragmentation, whereas the model maps one scalar \(G\) monotonically to inner-membrane area \(a(G)\), matrix volume \(v(G)\), a cristae-associated factor \(c(G)\), and leak density \(\ell(G)\). Light-microscopy network shape cannot determine these four quantities. OPA1-dependent cristae remodeling can also change bioenergetics without an equivalent change in whole-network connectivity, a distinction the manuscript correctly cites. Fig 6A–C further shows that the direct physical geometry effect is modest and is opposed by the imposed outer controller. Thus the present evidence does not establish geometry as the driver of the switch.

Define the observable corresponding to \(G\) before data collection using multiple 3D features—branch length, junction density, connectivity, object number, aspect ratio, total mitochondrial volume, and per-cell mass—and report whether a scalar reduction is justified. Measure cristae organization independently in a validation subset using super-resolution imaging or electron microscopy. Use orthogonal perturbations: inducible DRP1 or MFN1/2 manipulation for network topology, and OPA1 manipulations that separate cristae effects from fusion where feasible. Do not rely on mdivi-1 alone because pharmacological effects are not specific to DRP1. Rescue constructs and respiratory controls are needed because all morphology perturbations can directly affect ETC function.

### 5. A fixed 24-h clock and imposed phase program can confound cell-cycle dependence

**Severity: major, remediable.**

The cell-cycle reference is prescribed through wrapped Gaussian weights with \(T_c=24\) h, while the disturbance does not alter the requested morphology program. Real energetic stress changes phase duration, induces checkpoints, and can prevent division. Synchronization procedures also perturb mitochondria. A trajectory aligned by elapsed time may therefore compare different biological phases, and apparent hysteresis may be redistribution between cycling, arrested, and dying cells.

The primary experiment should use live phase reporters such as FUCCI and lineage-resolved imaging in asynchronously cycling cells. Align trajectories to observed phase transitions or mitosis, not a universal 24-h clock. Include an analysis restricted to cells completing a full cycle and a separate analysis of arrested cells. On the modeling side, test variable cycle lengths, phase-specific dwell times, and phase pausing; ideally drive the model with measured phase trajectories. Show that same-input coexistence is not lost when realistic phase variability is introduced.

### 6. The synthetic information analysis treats a latent state as measured and compares unequal observation budgets

**Severity: major, directly remediable computationally.**

The model scope and Discussion describe \(\rho\) as a latent impairment state without a unique molecular identity, yet the “measured-output design” in Materials and methods includes \(V,\Delta pH,G,\rho\) with an assumed standard deviation of 0.05. The rank increase in Fig 5E therefore depends partly on observing a quantity that the proposed experiment cannot directly measure. In addition, 12 phase-resolved measurements per cycle are compared with four cycle means; the manuscript acknowledges that this is not an equal-budget comparison. The rank-11 conclusion should not be used to claim a realizable design advantage as presently constructed.

Repeat the analysis using only actual observables and an explicit observation operator. Compare equal acquisition budgets and include temporally correlated noise, calibration uncertainty, missing cells, and realistic sampling rates. Candidate impairment proxies—ROS, NAD(P)H redox, lipid peroxidation, respiratory reserve, or damage reporters—should be added one at a time and called proxies, not measurements of \(\rho\). Report which added measurement or perturbation resolves the remaining parameter combinations; eigenvalue rank alone is less useful than identifiable combinations and predicted uncertainty.

### 7. The low-PMF/high-\(W\) branch may represent actuator failure or nonviable injury rather than an alternative regulated state

**Severity: major, remediable by calibration and interpretation.**

The raw pump command is saturated for the entire high-\(W\) cycle, and mean \(P\) falls from 180.49 to 117.12 mV. The manuscript appropriately flags this, but the title and “organizing principle” language still invite a regulated-state interpretation. A saturated controller can generate a mathematically stable failure state that cells cannot sustain.

Before assigning biological meaning, test whether the predicted state is compatible with ATP/ADP ratio, oxygen consumption, spare respiratory capacity, NADH/FAD redox, proliferation, mitotic completion, membrane integrity, and apoptosis markers. In the model, report sensitivity to the pump bound and authority-loss parameter and identify the parameter region in which coexistence occurs without continuous saturation. If no such region exists, the branch should be described as an actuator-limited failure mode rather than energetic control.

## Minor concerns

1. The title’s “organizing principle” is stronger than the evidence. If no biological data are added, “a model-based hypothesis” or equivalent conditional language would better match the Abstract’s final sentence.
2. Fig 2 should mark \(W\) and \(\rho\) explicitly as latent/unobserved and distinguish reporter outputs from derived quantities. A companion experimental observation diagram would be valuable.
3. Fig 5 should retain “synthetic” in the panel title and legend; “information geometry” can be mistaken for inference from data.
4. Fig 6D multiplies morphology RMSE by 30 even though differences are very small. Show the unscaled morphology metric in an inset or separate axis with confidence/sensitivity information.
5. Use one notation consistently for physical matrix-minus-outside pH difference. The prose alternates conceptually between \(\Delta pH\) and the state \(\delta_{pH}\).
6. State the intended cell system, culture conditions, substrate availability, and phase definitions for any proposed experiment. Mitochondrial morphology and respiration are strongly cell-system dependent.
7. Specify whether the external pH reference is cytosol, intermembrane space, or culture medium in the experimental mapping; these are not interchangeable.
8. The predicted recovery time should be translated from model cycles to an experimental stopping rule rather than presented as five universal biological cycles.

## Concrete experiments and manuscript edits required

### Minimal discriminating history experiment

Use a stable, nontransformed or clearly justified proliferating cell line with a live cell-cycle reporter. Randomize clonally related or sister cells to at least three microfluidic histories: ascending, descending, and equal-cumulative-exposure/different-order protocols, all ending at the same calibrated perturbation. Maintain that final condition over multiple completed cell cycles. Continuously measure cell-cycle phase, calibrated \(V\), matrix and cytosolic pH, 3D mitochondrial morphology, mitochondrial mass, cell size, division, and survival. Use separate validation cohorts for respiration, ATP/ADP, redox, and reporter-calibration controls if full multiplexing is too perturbative.

The preregistered primary endpoint should be persistent separation of phase-aligned multivariate trajectories after matching final input, phase, lineage, mitochondrial mass, and viability. Require within-state waveform recurrence, quantify switching probabilities and dwell times, and test whether groups converge with longer observation. This directly distinguishes two recurring states from a slow transient.

### Causal geometry experiment

Manipulate network topology and cristae structure separately using inducible genetic perturbations with rescue controls. Measure whether each manipulation changes \(V\), \(\Delta pH\), \(P\), leak, respiration, and history-dependent state selection. The model predicts separable physical-map and outer-control effects; an intervention that changes network morphology without the predicted protonic response would reject the current \(G\)-coupling map.

### Selector/feedback experiment

First identify candidate molecular features that differ between history-selected states while the final external condition is identical. Then apply an acute, reversible perturbation after state establishment. The key model-specific prediction is not merely a change in mean PMF: breaking the sustaining feedback should collapse branch separation and prevent re-entry into the high-\(W\) response under the same final input, while a control perturbation of similar toxicity should not.

### Required computational edits

1. Split \(\sigma\) into experimentally controllable inputs and repeat continuation/history analyses for each.
2. Test phase-duration variability and phase pausing.
3. Repeat Fisher-information calculations without direct \(\rho\) observation, with an explicit measurement operator and equal acquisition budgets.
4. Map each state and derived quantity to a measurement, proxy, or unobservable category in a table.
5. Report coexistence regions without continuous actuator saturation, or relabel the high-\(W\) branch as a failure mode.
6. Add quantitative predicted effect sizes and tolerance bands for \(V\), \(\Delta pH\), \(P\), morphology, and recovery that an experiment could accept or reject.

## Prioritized acceptability checklist

### Essential before acceptance

- [ ] Define at least one concrete, calibrated experimental input corresponding to a revised disturbance axis; do not treat composite \(\sigma\) as a drug dose.
- [ ] Provide decision criteria that distinguish recurring same-input states from slow relaxation, cumulative damage, cell-cycle redistribution, and survival selection.
- [ ] Make the feedback-collapse prediction experimentally actionable by identifying a candidate intervention, or explicitly withdraw it as a current biological falsification claim.
- [ ] Recompute Fig 5E–F using genuinely measurable outputs, an explicit observation model, and an equal-budget comparison.
- [ ] Specify calibration and confounder controls for absolute \(\Delta\psi\), physical \(\Delta pH\), mitochondrial mass, plasma-membrane potential, and reporter effects.
- [ ] Demonstrate robustness to observed cell-cycle phase variability rather than only a fixed 24-h phase program.
- [ ] Resolve the actuator-saturation issue or frame the high-\(W\) branch as a conditional failure state.
- [ ] Reduce title/Abstract/Conclusion claims to the evidentiary level unless biological validation is added.

### Strongly recommended

- [ ] Define \(G\) through preregistered 3D morphology features and validate cristae-related maps independently.
- [ ] Add a state-to-measurement table and an experimental counterpart to Fig 2.
- [ ] Provide model-specific quantitative acceptance/rejection bands for the matched-history experiment.
- [ ] Analyze phase-resolved single-cell lineages and report missingness, death, arrest, and division by history.

### Optional extensions

- [ ] Add stochastic switching and cell-to-cell heterogeneity after the deterministic mechanism is experimentally delimited.
- [ ] Use super-resolution or electron microscopy in a subset to constrain \(a(G)\), \(v(G)\), and \(c(G)\).
- [ ] Perform joint live-cell imaging and endpoint single-cell profiling to nominate a molecular realization of \(W\).

