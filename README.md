# Mitochondrial energetic hysteresis as a candidate organizing principle for cell-cycle-conditioned bioenergetic control

This repository contains the PLOS Computational Biology manuscript and
reproducible code for a minimal mitochondrial electrochemical control model.
The active model retains two electrochemical states, derives the
protonmotive-force magnitude, and represents the proposed memory mechanism
with a two-threshold relay acting on a normalized electron transport chain
proton-pumping term.

The active manuscript is:

`manuscript/manuscript_plos_computational_biology_step9_current.docx`

The immediately preceding manuscript, Figure 2, figure generators, and tests
are preserved in:

`archive/2026-07-27_pre_minimal_manuscript_rewrite/`

The larger pre-electrochemical five-state model is preserved in:

`archive/2026-07-27_pre_electrochemical_refactor.zip`

## Fast electrochemical model

The sign convention is:

```text
delta_psi = abs(psi_matrix - psi_IMS) >= 0
delta_pH  = pH_matrix - pH_IMS
Z_T       = 2.303 R T / F
delta_p   = delta_psi + Z_T delta_pH
```

The dimensionless normalized flux equivalents and reduced state balances are:

```text
j_pump = [b0 + (1-b0) q (1 + k_c s_c)] [1 - delta_p/delta_p_rev]_+
j_ATP  = g_ATP D_c (delta_p/V0)
j_leak = g_L (delta_p/V0)
j_return = j_ATP + j_leak

tau_psi d(delta_psi)/dt  = V0 [f_psi j_pump - e_psi j_return]
tau_H d(Z_T delta_pH)/dt = V0 [(1-f_psi) j_pump - e_H j_return]

e_psi = delta_psi/delta_p
e_H   = Z_T delta_pH/delta_p
V0    = 1 V
```

`V0` is a fixed dimensional conversion from the normalized drive/return
equivalents to changes in the voltage-valued states. It is not an adjustable
biological parameter. The dimensionless coefficients `g_ATP` and `g_L`
therefore multiply the normalized PMF `delta_p/V0`.

The relay activates the modeled ETC term at the lower protonmotive-force
threshold and deactivates it at the upper threshold:

```text
q <- 1 if q=0 and delta_p <= p_on
q <- 0 if q=1 and delta_p >= p_off
```

The continuous states are integrated with adaptive DOP853. Prescribed
cell-cycle phase changes are exact segment boundaries, and each active relay
guard is localized by root finding before `q` is changed. The uniformly sampled
output grid is therefore independent of the internal integration steps. The
nominal manuscript outputs use 4,000 samples per cycle; convergence is also
checked at 1,000, 2,000, and 8,000 samples.

On the positive, sub-reversal branch, the two state balances satisfy the exact
weighted bookkeeping identity

```text
(tau_psi/V0) d(delta_psi)/dt
  + (tau_H/V0) d(Z_T delta_pH)/dt
  = j_pump - j_return
```

This identity follows from the complementary electrical/chemical allocations.
It checks internal conservation but does not independently validate that
allocation closure biologically.

Only seven parameters are treated as adjustable calibration targets:

```text
tau_psi, tau_H, g_L, g_ATP, k_c, p_on, p_off
```

Temperature, the reference voltage, the PMF-inhibition scale, the
source-allocation coefficient, the residual-source coefficient `b0=0.05`, and
the cell-cycle program are fixed modeling assumptions. The nominal `b0` is a
high-contrast normalization convention rather than a physiological ETC
fraction; structural alternatives span 0 to 0.50. The relay encodes the
hysteresis hypothesis; the simulations test its consequences but do not prove
that a physiological cell-cycle relay exists.

## Prospective mitochondrial energetic-state reversal

`src/energetic_state_reversal.py` adds one slow latent bioenergetic-restriction
coordinate around the unchanged seven-parameter subsystem:

```text
tau_z dz/dt = 4 z (1-z) (z-1/2) + u_res (1-z) - u_rec z
trajectory_modulation = 1-z
q_effective = (1-z) q + z q_star
```

The inputs are normalized restriction- and recovery-promoting model
coordinates. Persistent recovery of a phase-resolved ΔΨm–ΔpH trajectory after
input withdrawal is called **mitochondrial energetic-state reversal**. It is
not a model of cell identity or lineage transition.

## Reproduce the active results

Python 3.11 or later is recommended.

```bash
python -m pip install -r requirements-lock.txt
python -m pip install -r manuscript/requirements.txt

python analysis/run_experimental_observation_contract.py
python analysis/run_hybrid_numerics_validation.py
python analysis/run_electrochemical_boundedness_screen.py
python analysis/run_electrochemical_perturbation_scenarios.py
python analysis/run_biological_forcing_scenarios.py
python analysis/run_event_resolved_bifurcation.py
python analysis/run_model_discrimination_identifiability.py
python analysis/run_energetic_state_reversal.py
python figures/generate_electrochemical_replan.py
python figures/prepare_minimal_reference_figures.py
python figures/generate_energetic_state_reversal_figures.py
python analysis/build_manifest.py
python manuscript/build_plos_docx.py
python manuscript/build_submission_package.py
python -m pytest -q
```

The complete test suite must pass; the live `pytest` report is authoritative
because the count increases as validation contracts are added.

## Active manuscript and submission outputs

- `manuscript/manuscript_plos_source.md`: reproducible manuscript source.
- `manuscript/manuscript_plos_computational_biology_step9_current.docx`:
  current double-spaced, line-numbered Word manuscript.
- `manuscript/plos_figures/Fig1.tif` through `Fig6.tif`: 300-dpi main-figure assets; Fig 6 is the prospective slow-state extension.
- `manuscript/submission_package/02_Manuscript_PLOS_CompBio.docx`: upload copy.
- `manuscript/submission_package/S1_Code_and_Data.zip`: active code, tests,
  machine-readable artifacts, manuscript source, and figure sources.
- `manuscript/plos_check.txt`: current audit and remaining author actions.

## Principal machine-readable artifacts

- `artifacts/electrochemical_hybrid_numerics_validation.json`
- `artifacts/electrochemical_hybrid_event_itinerary.csv`
- `artifacts/electrochemical_hybrid_timestep_convergence.csv`
- `artifacts/electrochemical_hybrid_output_sampling_convergence.csv`
- `artifacts/electrochemical_forcing_scenarios.json`
- `artifacts/electrochemical_forcing_scenario_summary.csv`
- `artifacts/electrochemical_forcing_scenario_events.csv`
- `artifacts/electrochemical_basal_fraction_sensitivity.csv`
- `artifacts/electrochemical_event_bifurcation.json`
- `artifacts/electrochemical_event_bifurcation_continuation.csv`
- `artifacts/electrochemical_event_bifurcation_boundaries.csv`
- `artifacts/electrochemical_model_discrimination.json`
- `artifacts/electrochemical_controller_comparison.csv`
- `artifacts/electrochemical_heldout_protocol_scores.csv`
- `artifacts/electrochemical_parameter_recovery.csv`
- `artifacts/electrochemical_multiscale_identifiability.json`
- `artifacts/electrochemical_structural_sensitivity.csv`
- `artifacts/experimental_observation_operator.json`
- `artifacts/energetic_state_reversal_validation.json`
- `artifacts/energetic_state_reversal_protocol.csv`
- `artifacts/energetic_state_reversal_dose_duration.csv`
- `artifacts/energetic_state_reversal_hysteresis.csv`
- `artifacts/energetic_state_reversal_state_loops.csv`

## Claim boundaries

- Saltation-based and event-resolved finite-difference multipliers establish
  local asymptotic stability only for the nominal fixed-phase return map and
  retained transverse two-event itinerary. The forced-map formulation does not
  contain the autonomous clock-neutral multiplier and is not a global result.
- The exploratory event-resolved threshold-width response scan reports
  itinerary-change candidate brackets, unresolved roots, and dependence on the
  phase-zero relay state. It is not bifurcation or branch-continuation evidence.
- The finite final-cycle event map is not an asymptotic regime or bifurcation
  classification.
- The conditional algebraic rank result provides coefficient uniqueness only
  when the relay itinerary, phase-linked inputs, and fixed closure quantities
  are known; it is not unconditional structural identifiability under partial
  observation.
- The 128-draw parameter-ensemble boundedness screen establishes neither
  biological robustness nor a population probability.
- The slow cubic landscape encodes bistability; its switching values are not
  experimental biological thresholds.
- Mitochondrial energetic-state reversal does not establish a cell-identity
  transition.
- No primary experimental dataset was fitted or analyzed.

## Repository map

```text
holography/
|-- analysis/
|   |-- run_electrochemical_boundedness_screen.py
|   |-- run_electrochemical_perturbation_scenarios.py
|   |-- run_event_resolved_bifurcation.py
|   |-- run_hybrid_numerics_validation.py
|   |-- run_model_discrimination_identifiability.py
|   |-- run_experimental_observation_contract.py
|   `-- run_energetic_state_reversal.py
|-- artifacts/
|-- figures/
|   |-- reference/
|   |-- electrochemical_replan/
|   `-- energetic_state_reversal/
|-- manuscript/
|   |-- manuscript_plos_source.md
|   |-- build_plos_docx.py
|   |-- build_submission_package.py
|   `-- submission_package/
|-- reviews/
|-- src/
|   |-- electrochemical_hysteresis.py
|   |-- energetic_state_reversal.py
|   `-- experimental_observation.py
`-- tests/
```
