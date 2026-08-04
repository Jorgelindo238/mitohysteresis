# Round-2 figure contract

This internal contract guides the revision of quantitative Figs 4–6.

## Fig 4 — continuation and local stability

- Analytical question: what periodic responses are connected along the composite
  continuation coordinate, and which are locally attracting?
- Supported takeaway: two attracting outer branches are connected by an unstable
  saddle-type branch; the two reversals remain fold candidates.
- Visual form: response-versus-coordinate lines with stability-coded points,
  spectral-radius line, and history paths.
- Required correction: replace “repelling” by “saddle-type unstable”; label the
  horizontal axis “composite continuation coordinate \(\sigma\).”
- Palette/non-color plan: filled blue circles for attracting, open red-edged
  circles for saddle-type unstable, small neutral points for unsampled stability,
  gold diamonds/spans for reversal candidates.

## Fig 5 — accessibility, robustness pilot, and realizable information design

- Analytical questions: how accessible are the two responses on the declared
  initial-condition slice; how dependent is the two-seed criterion on sampled
  parameters; what information remains under a measurable-only observation model?
- Supported takeaways: accessibility is slice-specific; the ensemble fraction is
  a conditional replicated-design result, not a population probability; phase
  sampling changes local sensitivity geometry but does not identify all parameters.
- Visual forms:
  - basin heatmap;
  - two phase-resolved \(P\) trajectories;
  - distribution of branch gaps with criterion context and total sample count;
  - ranked horizontal Spearman bars;
  - singular/eigenvalue spectra for declared designs;
  - sensitivity-column cosine matrix or unresolved-direction display.
- Required correction: no pseudoinverse covariance-correlation panel; no direct
  observation of \(\rho\) or \(W\) in the realizable design; state the observation
  budget and temporal-noise assumption in the caption.
- Palette/non-color plan: blue/orange branch identities with line-style
  redundancy; one blue root plus neutrals for spectra; diverging blue–orange
  matrix with a fixed \([-1,1]\) scale.

## Fig 6 — causal loop and actuator diagnostics

- Analytical question: which declared loops modulate or sustain the same-input
  response separation, and does coexistence depend on actuator representation?
- Supported takeaway: geometry pathways modulate the protonic expression but are
  not assumed causal; selector/energetic inputs and actuator limits are tested
  separately.
- Preferred visual forms:
  - compact clamped-geometry comparison with explicit \(\sigma\) and branch;
  - sorted horizontal bars or paired dots for low–high \(P\)/\(W\) gaps under
    loop decomposition;
  - line or paired-dot actuator-bound/smooth-saturation sensitivity with
    saturation fraction;
  - recovery trajectory retained only if it remains necessary to distinguish
    slow release from recurring-state coexistence.
- Required context: number of seeds, recurrence criterion, units, branch choice,
  and whether a response touched an actuator/state bound.
- Palette/non-color plan: hard two-root cap for the two branches; neutral
  intervention context; direct labels rather than redundant legends.

## Final-context QA

- Inspect exported PNGs and the rebuilt Word document.
- Confirm that labels and legends remain legible in grayscale.
- Confirm honest zero baselines for categorical absolute comparisons.
- Confirm that every plotted field exists in the archived source table and that
  figure source-data files include all panels, not only an alias for one panel.
