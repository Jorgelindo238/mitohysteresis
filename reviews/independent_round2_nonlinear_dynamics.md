# Independent review: nonlinear dynamics, continuation, and identifiability

## Overall recommendation

**Major revision.**

The manuscript contains a coherent five-state periodically forced model, demonstrates two distinct locally attracting period-one responses at the same input, and makes an unusually serious effort to separate operational hysteresis from exact bifurcation claims. I found no fatal sign error in the proton-motive-force definitions and no evidence that the reported same-input responses are numerical transients. The phase-map residuals, solver comparison, and Floquet calculations support their local attraction.

The present version is nevertheless not ready for acceptance. One result is reported at the wrong disturbance value relative to the code and source data; the unstable continuation segment is incorrectly called “repelling”; and the central mechanistic attribution to geometry is not established. In an independent spot-check of the current code, the low/high responses persisted after all declared geometry-to-energetics, geometry-to-controller, and geometry-to-selector couplings were removed. The manuscript therefore currently shows that a self-reinforcing selector coupled mainly through energetic deficit can generate hysteresis, with geometry as a modulator, rather than showing that geometry coupling is required for the switch. The low-PMF branch is also actuator-saturated, so robustness to the hard command limit is essential.

These are remediable weaknesses. The code is readable, the numerical artifacts are extensive, and all 25 supplied tests passed in my environment.

## Concise summary

The authors study a 24-h periodically forced nonlinear ODE with states \(V,\Delta pH,G,\rho,W\). A phase-zero Poincaré map is used to define period-one responses. At \(\sigma=0.2\), integrations from low- and high-selector seeds converge to different recurring solutions; phase-map refinement gives small residuals and finite-difference monodromy matrices have spectral radii 0.454 and 0.494. Pseudo-arclength shooting connects the attracting branches through a one-unstable-direction segment and detects two parameter reversals near \(\sigma\approx0.58355\) and \(\sigma\approx0.13743\). Warm-started sweeps display direction-dependent switching. The paper further presents a two-dimensional basin slice, a 128-point parameter pilot, controller and selector ablations, and local synthetic Fisher-information calculations.

The mathematical construction is plausible and reproducible, but the evidentiary hierarchy must be tightened: distinct attracting responses are well supported; generic saddle-node folds are strongly suggested but not solved; global necessity of selector self-feedback is not established by two seeds; robustness is a seed-based pilot rather than a stability-certified ensemble; and the local Fisher analysis is not an identifiability analysis.

## Major concerns, ranked by severity

### 1. Critical but remediable: the geometry-clamp analysis was run at \(\sigma=0\), not \(\sigma=0.2\)

The Results state: “We isolated these paths by clamping \(G\) from 0.55 to 1.05 at \(\sigma=0.2\)” and then report the numerical changes in \(P,V,\Delta pH\) (manuscript lines 61–65). However:

- `analysis/remediation_analyses.py:322–327` constructs every `GeometryClampedModel` with `sigma=0.0`;
- every row of `artifacts/geometry_clamp.csv` has `sigma=0.0`;
- the values in the manuscript match those \(\sigma=0\) rows.

This is a direct methods–results–source-data contradiction in an analysis central to the geometry claim. It is not a cosmetic metadata error.

**Required remedy:** either rerun the complete four-configuration geometry clamp at \(\sigma=0.2\), regenerate Fig 6/source data/validated summaries, and update all values, or explicitly state that the analysis was performed at \(\sigma=0\). The chosen disturbance should be justified. Ideally show both \(\sigma=0\) and \(\sigma=0.2\), because the latter lies in the coexistence interval and branch choice must then be declared.

### 2. Major terminology error: the intermediate branch is unstable saddle-type, not repelling

“Repelling branch/segment/solutions” appears in the Abstract, Introduction, Results, Fig 4 legend, Discussion, and Conclusion (manuscript lines 13, 39, 87–93, 129, and 153). The figure code also labels `stable == False` as “repelling” (`figures/generate_all_paper_figures.py:175`).

The computed spectra do not describe repellers. At sampled intermediate points, one real Floquet multiplier exceeds one while the other four remain inside the unit circle. For example, at continuation point 15 the multiplier magnitudes are approximately 19.995, 0.441, 0.096, 0.015, and 0.0002. These are saddle periodic responses with one unstable direction and four contracting directions. `stable=False` only means “not classified attracting”; it cannot be translated automatically into “repelling.”

**Required remedy:** replace “repelling” throughout with “unstable,” preferably “saddle-type periodic branch with one unstable Floquet multiplier.” Change the Fig 4 legend and generator accordingly. “Two attracting branches connected by an unstable branch” is accurate.

### 3. Major mechanistic gap: geometry is not shown to cause or be necessary for hysteresis

The stated hypothesis and conclusion attribute history dependence to feedback coupling proton-motive force and geometry (manuscript lines 13, 39, 153). Yet the only coexistence-specific causal ablation removes \(\alpha_W W\). The geometry clamp characterizes local effects on mean energetics, but it does not test whether geometry coupling creates, shifts, or is required for the bistable branch geometry.

As an exploratory audit of the current implementation, I set the following to zero simultaneously: area, volume, cristae, and leak geometry gains; geometry-to-proton gain; geometry input to the selector; PMF and chemical-fraction inputs to the morphology target; and impairment input to morphology. At \(\sigma=0.2\), the two standard seeds still converged to:

- low response: mean \(W=0.00435\), mean \(P=180.26\) mV;
- high response: mean \(W=0.94867\), mean \(P=124.24\) mV.

Thus, in the present parameterization, geometry is not necessary for coexistence. Conversely, removing all three plant-to-selector inputs (\(\alpha_\rho,\alpha_G,\alpha_P\)) collapsed the two seeds to the same low response in the same spot-check. This suggests that the effective switch is selector self-feedback plus energetic/impairment feedback, with geometry possibly modulatory.

**Required remedy:** perform a prespecified loop-decomposition at \(\sigma=0.2\) and, preferably, continuation in \(\sigma\):

1. remove all geometry-to-physics paths only;
2. remove the outer geometry-to-\(P_{sp}\) path;
3. remove geometry deficit from \(W\);
4. remove all geometry-mediated paths simultaneously;
5. separately remove proton-deficit and impairment feedback into \(W\);
6. report which interventions preserve two refined attracting responses and how the fold-candidate brackets move.

If geometry is not necessary, revise the mechanistic claim to say that selector/energetic feedback generates the switch and geometry modulates its protonic expression. This would still be a useful result, but it is a different result.

### 4. Major robustness concern: the low-PMF attracting branch is an actuator-limit branch

The manuscript appropriately discloses that the high-selector response has its raw pump command at the upper limit throughout the cycle (lines 83 and 141). This is not merely a biological caveat: it may determine the branch geometry itself. The lower fold candidate lies on the fully saturated segment. An independent one-cycle evaluation at the reported lower candidate gave an unclipped raw command range of approximately 1.35–1.48, safely beyond the hard bound of 1. The upper candidate was unsaturated, with a raw-command range of approximately 0.73–0.79.

The current calculation therefore supports hysteresis in the *bounded controller model*, but does not yet show that the switch survives a plausible change in actuator representation. A hard `clip` also makes the vector field piecewise smooth, which matters when interpreting classical smooth fold theory.

**Required remedy:** demonstrate persistence under at least two of the following:

- a smooth saturating actuator with matched local gain;
- increased command range accompanied by a physically equivalent rescaling of pump capacity;
- a retuned parameter set for which both attracting branches remain interior to the command bounds;
- continuation in the actuator bound or authority-loss parameter, showing where coexistence disappears.

Report saturation status along the full continuation curve. If the switch disappears when the hard limit is regularized, it must be presented as a saturation-mediated control mechanism rather than a general mitochondrial hysteresis mechanism.

### 5. Major numerical issue: the folds remain candidates and should either be solved or kept strictly subordinate

The global and local shooting results are internally consistent. The refined reversals are narrow, stability changes across them, and the nearest sampled multipliers are 1.0170 and 1.0186. My independent finite-difference step check at those sampled states gave approximately 1.0178 and 1.01864 across relative steps \(4\times10^{-5}\), \(2\times10^{-5}\), and \(10^{-5}\), so the near-unit multipliers are not an obvious differencing artifact.

Nevertheless, a reversal detected from three secant points is not an augmented fold solution. The manuscript admits that neither an augmented fold solve nor independent collocation was performed (lines 89, 93, 129, 147, 475–483). The sampled multipliers are close to, but not equal to, +1. Classical fold classification is also complicated by clipping, even though the reported candidates appear away from a pump switching surface at the upper fold and fully within the saturated regime at the lower fold.

**Required remedy:** for a central bifurcation claim, solve the augmented periodic-orbit fold system or reproduce the branch with an independent continuation/collocation package and report the unit multiplier, transversality, and local normal-form nondegeneracy. A useful extension would continue the fold loci in \((\sigma,\alpha_W)\) and \((\sigma,k_W)\), directly linking bifurcation structure to the ablation and robustness results.

An acceptable lower-cost alternative is to retain “fold candidate” everywhere, remove any wording that treats the candidate locations as exact thresholds, and make the operational matched-history result—not the fold classification—the primary claim. The Conclusion currently does this reasonably, but the terminology must remain consistent.

### 6. Major causal overstatement: two-seed ablation does not prove that \(\alpha_W\) is necessary for coexistence

The selector ablation uses only the standard low and high initial seeds (`analysis/remediation_analyses.py:285–299`). The sentence-level qualification “for the tested coexistence” is appropriate, but the section heading “Selector self-feedback is necessary for coexistence in this parameterization” and some discussion language are stronger than the analysis. Two seeds collapsing to one response do not exclude another attracting cycle with a different basin, a subharmonic response, or coexistence elsewhere in the declared state domain.

**Required remedy:** under \(\alpha_W=0\), run at least a broad five-dimensional multistart or multiple phase-aligned slices, and preferably phase-map continuation over the full \(\sigma\) range. Search for period-\(k\) responses if long transients or alternating cycles occur. Otherwise change the heading to “Removing selector self-feedback collapses the two tested responses” and avoid the word “necessary.”

### 7. Major-to-moderate: the 128-set analysis is a seed-based sensitivity pilot, not stability-certified robustness

In `analysis/formal_dynamics.py:1275–1331`, “coexistence” is assigned when integrations from two fixed seeds close and exceed thresholds of 0.50 in mean \(W\) and 20 mV in mean \(P\). No phase-map refinement, Floquet calculation, basin check, or branch tracking is performed for these parameter sets. The 12-dimensional Latin hypercube also varies selector and geometry parameters while omitting several core flux and time-scale parameters. With only 128 points, the Spearman results are exploratory, as the manuscript correctly notes.

**Required remedy:** call this a “128-set seed-based coexistence/sensitivity pilot” rather than broad robustness, or strengthen it by:

- repeating the Latin hypercube with several random seeds and reporting a confidence interval for the coexistence fraction;
- perturbing both returned cycles, or calculating Floquet multipliers for a representative stratified subset;
- checking sensitivity to the two gap thresholds;
- expanding or justifying omission of core energetic and slow time-scale parameters;
- reporting failures and boundary/saturation status by parameter set.

The present 65/128 result is useful, but it cannot establish structural robustness of the mechanism.

### 8. Major-to-moderate: Fig 5 reports local sensitivity geometry, not identifiability, and its correlation matrix is not statistically well defined

The authors correctly state that the Fisher calculation is synthetic and not practical identifiability (lines 111–115 and 493). Two further issues remain:

1. \(\rho\) is introduced as a latent impairment state (line 39), yet it is treated as a directly measured observable with standard deviation 0.05 in the FIM. A measurable proxy/observation model is not specified.
2. `analysis/formal_dynamics.py:1369–1388` computes a Moore–Penrose pseudoinverse of a rank-deficient FIM and converts it to a “correlation” matrix. When rank is 11/12, this is not an estimator covariance matrix; the null direction has been projected out. Fig 5F can therefore be misread as parameter correlation despite unresolved parameters.

The numerical rank is also threshold-dependent: the combined phase-resolved eigenvalues include \(1.55\times10^{-3}\) and \(2.32\times10^{-6}\), while the implemented threshold is approximately \(5.60\times10^{-6}\). A modest threshold change changes the reported rank.

**Required remedy:** rename this section and Fig 5E–F as a local sensitivity-information analysis; provide the singular values and unresolved right-singular vector; report rank across finite-difference steps and several rank tolerances; either omit \(\rho\), introduce a declared proxy observation model, or show both cases. Replace the pseudoinverse “parameter-correlation matrix” with sensitivity-column correlations, an identifiable-combination plot, or a reduced full-rank parameter subset. Structural and practical identifiability should remain explicitly unclaimed.

## Minor concerns

1. Prefer “periodic solution” or “period-one response” to “periodic state.” The latter can be confused with an equilibrium.
2. Report the complete five-multiplier spectra for the two attracting responses and representative unstable points in a supplement, not only the spectral radius.
3. Clarify that `stable=False` in the plotting artifact means “not certified attracting,” not necessarily unstable unless a multiplier above one was actually computed.
4. The stability margin \(10^{-3}\), finite-difference step, map tolerances, and fold-multiplier tolerance should appear together in a compact numerical-convergence table.
5. Because \(\sigma\) simultaneously alters redox availability, leak, controller gain, impairment, and selector drive, repeat at least selected histories with those paths activated separately. The current \(\sigma\)-continuation follows one composite perturbation direction.
6. Add uncertainty intervals or resampling uncertainty to the Spearman coefficients and account for multiple exploratory comparisons, or omit p-values.
7. The phase-resolved design uses many more independent observations than the cycle-mean design. The manuscript discloses this, but an equal-cost comparison or a clearer statement that temporal shape increases the maximum attainable rank would improve Fig 5 interpretation.
8. `src/model_circuit.py:22` says “Unlike the preceding target-relaxation formulation.” Supporting code should read as a self-contained first version, consistent with the manuscript.
9. The test suite validates the phase-map implementation and a synthetic fold example, but it does not independently validate the current-model fold with a second algorithm. State this distinction in the reproducibility text.

## Required analyses and edits

Before reevaluation, I would require:

1. Correct and rerun, or relabel, the geometry-clamp disturbance condition.
2. Replace every use of “repelling” with the correct saddle/unstable terminology.
3. Add a complete geometry/energetic/impairment loop-decomposition for same-input coexistence.
4. Test whether coexistence persists under a smooth or interior actuator formulation.
5. Either independently confirm the two folds or keep them explicitly as secondary finite-difference candidates.
6. Expand the \(\alpha_W=0\) search or weaken the necessity claim.
7. Reframe the 128-set result as a seed-based pilot unless stability-certified robustness checks are added.
8. Rework the FIM correlation panel and document rank/observation-model sensitivity.

## Prioritized acceptability checklist

### P0 — mandatory for scientific correctness

- [ ] Manuscript, code, Fig 6, and `geometry_clamp.csv` agree on the value of \(\sigma\).
- [ ] “Repelling” is removed; the branch is identified as saddle-type with one unstable multiplier.
- [ ] The central mechanism is attributed according to full loop-ablation evidence, not assumed geometry causality.
- [ ] The actuator-saturation dependence of the low-PMF branch is tested and disclosed quantitatively.

### P1 — mandatory for a defensible PLOS Computational Biology dynamics paper

- [ ] Fold claims are confirmed by augmented/collocation analysis or remain strictly candidate-level.
- [ ] Selector self-feedback “necessity” is supported by a wider search or wording is weakened.
- [ ] Robustness terminology matches the two-seed, threshold-based 128-set design.
- [ ] FIM outputs are labeled as local sensitivity information; the rank-deficient pseudoinverse correlation panel is replaced.
- [ ] A machine-readable table provides full Floquet spectra, residuals, saturation fractions, and numerical settings at key points.

### P2 — valuable but not individually acceptance-blocking

- [ ] Separate the multiple biological routes bundled into \(\sigma\).
- [ ] Add resampling uncertainty for ensemble proportions and Spearman associations.
- [ ] Test phase dependence and additional initial-condition slices for basin accessibility.
- [ ] Compare phase-resolved and averaged designs under a declared measurement-budget assumption.
- [ ] Remove version-history wording from supporting code and freeze exact environment/commit metadata.

## Classification of findings

- **Fatal flaws:** none identified in the algebraic PMF convention, numerical existence of the two reported same-input cycles, or their local attraction.
- **Acceptance-blocking but remediable:** the \(\sigma\) mismatch, incorrect “repelling” classification, unsupported geometry attribution, and untested dependence on hard actuator saturation.
- **Remediable methodological weaknesses:** fold confirmation, global scope of the selector ablation, ensemble robustness certification, and FIM interpretation.
- **Optional improvements:** broader basin/phase analysis, decomposed disturbance paths, and expanded reporting of numerical spectra.

