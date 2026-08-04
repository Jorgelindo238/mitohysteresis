# Mitochondrial energetic state reversal: prospective model extension

## Status and claim boundary

This extension is a falsifiable hypothesis layered around the minimal
electrochemical plant. It does not treat mitochondria as sufficient determinants
of differentiation, dedifferentiation, pluripotency, or cell identity. The term
**mitochondrial energetic state reversal** is operationally restricted to a
persistent, history-dependent change in mitochondrial electrochemical dynamics
after removal of a differentiation- or reprogramming-associated input.

The experimentally measured fast quantities remain

\[
V=\Delta\Psi_m,\qquad H=Z_T\Delta pH,\qquad
\Delta p=V+H,\qquad Z_T=\frac{2.303RT}{F}.
\]

The extension adds one latent slow coordinate:

\[
z\in[0,1],
\]

where \(z\simeq0\) denotes a plastic electrochemical regime and \(z\simeq1\)
denotes an energetically locked regime. The coordinate is not a biomarker.

## Minimal slow dynamics

\[
\tau_z\dot z=
4z(1-z)\left(z-\frac12\right)
+u_{\mathrm{diff}}(t)(1-z)
-u_{\mathrm{rep}}(t)z .
\]

The separatrix \(z=1/2\) and landscape coefficient 4 are fixed normalisation
conventions in version 0.1. Only \(\tau_z\) is added as a free calibration
quantity. Inputs are non-negative, normalised protocol coordinates:

- \(u_{\mathrm{diff}}(t)\): differentiation-associated exposure;
- \(u_{\mathrm{rep}}(t)\): reprogramming-associated exposure.

With both inputs absent, \(z=0\) and \(z=1\) are stable and \(z=1/2\) is
unstable. A pulse must cross the separatrix to cause a persistent post-washout
change.

## Coupling to the seven-parameter electrochemical plant

Energetic motility is

\[
\mu=1-z.
\]

The cell-cycle programmes are flattened without changing their means:

\[
D_{\mathrm{eff}}=\bar D+\mu(D_c-\bar D),
\]

\[
s_{\mathrm{eff}}=\bar s+\mu(s_c-\bar s).
\]

Respiratory authority is blended between the existing binary relay \(q\) and
a derived mean-load engagement \(q_*\):

\[
q_{\mathrm{eff}}=(1-z)q+zq_*.
\]

No new PMF setpoint is fitted:

\[
\Delta p_*=\frac{p_{\mathrm{on}}+p_{\mathrm{off}}}{2}.
\]

The engagement \(q_*\) is calculated from the existing leak, ATP-load, pump
gain, reversal PMF, and mean cell-cycle programme so that pump and mean outflow
balance at \(\Delta p_*\). Consequently, the locked regime approaches a
physiological fixed point rather than fixing \(\Delta\Psi_m\), \(\Delta pH\), or
\(\Delta p\) by assignment.

## Prospective numerical protocol

The version-0.1 demonstration applies:

1. a differentiation pulse over cycles 4--7;
2. washout and persistence measurement;
3. a short subthreshold reprogramming pulse;
4. a second washout;
5. a suprathreshold reprogramming pulse over cycles 20--23;
6. post-washout recovery measurement.

The model predicts:

- contraction of the \(\Delta\Psi_m\)--\(Z_T\Delta pH\) trajectory after
  differentiation;
- loss of phase-locked relay switching in the locked regime;
- failure of a subthreshold reprogramming pulse;
- recovery of electrochemical path length, PMF span, and relay switching after
  a suprathreshold pulse;
- distinct forward and reverse transition biases;
- a nonlinear dose-duration boundary.

These are predictions of the imposed slow landscape, not results fitted to
cell-reprogramming data.

## Experimental falsification contract

The central test requires matched post-washout conditions. The hypothesis is
not supported if:

1. energetic trajectories depend only on the contemporaneous stimulus and not
   on exposure history;
2. no persistent energetic regime remains after washout;
3. the apparent reversal does not track independently measured cell-state
   markers;
4. the forward and reverse protocols produce the same transition boundary
   within measurement uncertainty;
5. changes can be fully explained by dye loading, mitochondrial mass, cell
   size, cell-cycle composition, or toxicity.

Suggested longitudinal observations are calibrated \(\Delta\Psi_m\), a
mitochondrial pH reporter, FUCCI or an equivalent cell-cycle reporter,
mitochondrial mass, OCR/ECAR, ATP/ADP, lactate, viability, and independent
pluripotency or lineage markers. Neither \(\Delta p\) nor \(z\) should be treated
as an independent measured channel.

## Evidence supporting plausibility, not the proposed hysteresis

- Folmes CD et al. *Somatic Oxidative Bioenergetics Transitions into
  Pluripotency-Dependent Glycolysis to Facilitate Nuclear Reprogramming.*
  Cell Metab. 2011;14:264--271. DOI:
  [10.1016/j.cmet.2011.06.011](https://doi.org/10.1016/j.cmet.2011.06.011).
  Metabolic remodelling preceded full pluripotency-marker induction, and
  reprogramming-prone populations were identifiable by mitochondrial-potential
  measurements.
- Prieto J et al. *Early ERK1/2 activation promotes DRP1-dependent
  mitochondrial fission necessary for cell reprogramming.* Nat Commun.
  2016;7:11124. DOI:
  [10.1038/ncomms11124](https://doi.org/10.1038/ncomms11124). This supports an
  early mitochondrial remodelling step in one OSKM system, not a universal
  morphology law.
- Prieto J et al. *MYC Induces a Hybrid Energetics Program Early in Cell
  Reprogramming.* Stem Cell Reports. 2018;11:1479--1492. DOI:
  [10.1016/j.stemcr.2018.10.018](https://doi.org/10.1016/j.stemcr.2018.10.018).
  Reprogramming-prone cells showed high mitochondrial potential and hybrid
  energetics, arguing against defining reversal as a monotonic decrease in
  \(\Delta\Psi_m\).
- Suhr ST et al. *Mitochondrial Rejuvenation After Induced Pluripotency.*
  PLOS ONE. 2010;5:e14095. DOI:
  [10.1371/journal.pone.0014095](https://doi.org/10.1371/journal.pone.0014095).
- Yang L et al. *SERS-based long-term mitochondrial pH monitoring during
  differentiation of human induced pluripotent stem cells to neural progenitor
  cells.* Biomed Opt Express. 2024;15:2926--2942.
  [Open full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11161384/). This
  supports prospective longitudinal mitochondrial-pH observation, not the
  specific slow-lock equation.

## Reproducible outputs

- Model: `src/energetic_state_reversal.py`
- Analysis: `analysis/run_energetic_state_reversal.py`
- Validation: `artifacts/energetic_state_reversal_validation.json`
- Protocol trace: `artifacts/energetic_state_reversal_protocol.csv`
- Dose-duration map: `artifacts/energetic_state_reversal_dose_duration.csv`
- Quasistatic loop: `artifacts/energetic_state_reversal_hysteresis.csv`
- State trajectories: `artifacts/energetic_state_reversal_state_loops.csv`
- Figures: `figures/energetic_state_reversal/`
