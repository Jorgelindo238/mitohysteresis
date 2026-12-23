# Hidden and lost hysteresis in a model of mitochondrial energetics

[Manuscript PDF](review/02_Manuscript_Reading_Copy.pdf) · [Text for comments](review/Manuscript.md) · [Supplementary Information](review/Supplementary_Information.pdf) · [Review archive](review/Scientific_Reports_Review.zip) · [Reproduction guide](revision_srep/README.md)

## Scientific Reports revision

The same recovery outcome can arise if a protocol misses a narrow range of bistability or if increased proton return eliminates that range. Table 1 changes the recovery drive alone, keeping both preparations fixed at each load. Figure 2 and Supplementary Figure S9 distinguish equilibrium structure from slow relaxation. The two continuous states are membrane potential and the pH gradient.

With an additive input, increasing ATP-linked return can eliminate bistability. Scaling the entire source with ohmic return preserves the relative width of the bistable interval. In Figure 3d, two feedback placements share the same equilibria and predict opposite changes in proton supply. The panel contains only simulations.

* [Drive, feedback and storage calculations](revision_srep/drive_form/README.md) and [historical assumptions](revision_srep/drive_form/Historical_sources.md)
* [Figure 3](revision_srep/drive_form/Fig3_drive.pdf), [Figure 4](revision_srep/drive_form/Fig4_relay.pdf) and [Figure 5](revision_srep/drive_form/Fig5_orbit.pdf)
* [Branch fluxes](revision_srep/drive_form/mixed_contrasts.csv) and [local relaxation times](revision_srep/drive_form/local_times.csv)
* [Table 1 code](revision_srep/access/recovery.py) and [numerical results](revision_srep/access/recovery.csv)
* [Continuous model and controls](revision_srep/convergence/README.md)
* [Respiratory and yeast data provenance](revision_srep/flux/README.md) and [feedback centre tests](revision_srep/centre/README.md)

The review archive includes the editable manuscript, seven main figures, supplementary material, references, code and checksums. The article describes model predictions. Published summaries support exploratory comparisons. The following sections document the earlier relay benchmark.

[Drive fluctuations and detection](revision_srep/robustness/README.md) · [Paired nominal and reduced replay](revision_srep/mitosis/paired_replay.py) · [Figure S10](revision_srep/robustness/FigS10.pdf)

## Retention under fluctuating inputs

[Figure S11](revision_srep/robustness/FigS11.pdf) shows the drive SD at which half of the pairs recover on separate branches. [Figure S12](revision_srep/robustness/FigS12.pdf) compares direct forcing of the voltage and pH equations with drive fluctuations at matched instantaneous effects on the rate of change of total force. Under independent perturbations, the signed score accounts for reversed branch assignments. All time and amplitude scales are illustrative.

- [Drive thresholds](revision_srep/robustness/sigma50.csv) and [source comparison](revision_srep/robustness/noise_origin.csv)
- [Simulation and verification instructions](revision_srep/robustness/README.md)

## Relay benchmark


The sign convention is:

```text
delta_psi = abs(psi_matrix - psi_IMS) >= 0
delta_pH  = pH_matrix - pH_IMS
Z_T       = 2.303 R T / F
delta_p   = delta_psi + Z_T delta_pH
```

The dimensionless normalized flux equivalents and reduced state balances are:

```text
j_pump   = [b0 + (1 - b0) q (1 + k_c s_c)] [1 - delta_p / delta_p_rev]_+
j_ATP    = g_ATP D_c (delta_p / V0)
j_leak   = g_L (delta_p / V0)
j_return = j_ATP + j_leak

tau_psi d(delta_psi)/dt  = V0 [f_psi j_pump - e_psi j_return]
tau_H d(Z_T delta_pH)/dt = V0 [(1 - f_psi) j_pump - e_H j_return]

e_psi = delta_psi / delta_p
e_H   = Z_T delta_pH / delta_p
V0    = 1 V
```

`V0` converts dimensionless flux equivalents to voltage-valued rates and is fixed at 1 V. The dimensionless conductances `g_ATP` and `g_L` multiply the normalized protonmotive force `delta_p / V0`.

The two-threshold relay switches the regulated ETC command `q` at lower and upper protonmotive-force thresholds:

```text
q <- 1 if q = 0 and delta_p <= p_on
q <- 0 if q = 1 and delta_p >= p_off
```

Adaptive `DOP853` integrates the continuous states across exact cell-cycle phase boundaries and localizes relay guard crossings by root finding. Output sampling is decoupled from internal integration steps. Nominal traces sample 4,000 intervals per cycle, and convergence checks evaluate 1,000, 2,000, and 8,000 intervals.

On the positive sub-reversal branch, the balances satisfy the weighted bookkeeping identity:

```text
(tau_psi / V0) d(delta_psi)/dt + (tau_H / V0) d(Z_T delta_pH)/dt = j_pump - j_return
```

Seven parameters are adjustable calibration targets: `tau_psi`, `tau_H`, `g_L`, `g_ATP`, `k_c`, `p_on`, and `p_off`. Temperature, `V0`, `delta_p_rev`, `f_psi`, the residual-source fraction `b0 = 0.05`, and the cell-cycle forcing schedule are fixed structural assumptions.

## Slow energetic-state reversal extension

`src/energetic_state_reversal.py` adds one slow latent restriction coordinate `z` coupled to the unchanged seven-parameter fast subsystem:

```text
tau_z dz/dt = 4 z (1 - z) (z - 1/2) + u_res (1 - z) - u_rec z
trajectory_modulation = 1 - z
q_effective = (1 - z) q + z q_star
```

This prospective extension studies persistent energetic-state recovery after withdrawal of restriction-promoting and recovery-promoting inputs. It does not model cell identity or lineage reprogramming.

## Environment and installation

Verified reference environment:

- Python 3.14.10 (requires Python 3.11 or later)
- NumPy 2.4.3
- SciPy 1.17.1
- Matplotlib 3.10.7
- Pillow 11.3.0
- python-docx 1.2.0
- pytest 9.0.2

Install the computational stack, tests, and manuscript build tools with:

```bash
python -m pip install -e ".[test,manuscript]"
```

For pinned versions matching the reference environment, use `requirements-lock.txt` and `manuscript/requirements.txt`.

## Reproduce the active results

Run the active computational pipeline, figure generators, hash manifest, and test suite from the repository root:

```bash
python analysis/run_experimental_observation_contract.py
python analysis/run_hybrid_numerics_validation.py
python analysis/run_electrochemical_boundedness_screen.py
python analysis/run_electrochemical_perturbation_scenarios.py
python analysis/run_biological_forcing_scenarios.py
python analysis/run_event_resolved_bifurcation.py
python analysis/run_model_discrimination_identifiability.py
python analysis/run_energetic_state_reversal.py
python analysis/run_electrochemical_validation.py
python figures/generate_electrochemical_replan.py
python figures/prepare_minimal_reference_figures.py
python figures/generate_energetic_state_reversal_figures.py
python analysis/build_manifest.py
python -m pytest -q
```

The legacy manuscript builder in this repository predates the seven-figure revision. Use the [current reproduction guide](revision_srep/README.md) for the review package.

## Principal machine-readable artifacts

- `artifacts/model_manifest.json`
- `artifacts/electrochemical_hybrid_numerics_validation.json`
- `artifacts/electrochemical_hybrid_event_itinerary.csv`
- `artifacts/electrochemical_hybrid_timestep_convergence.csv`
- `artifacts/electrochemical_hybrid_output_sampling_convergence.csv`
- `artifacts/electrochemical_boundedness_screen.json`
- `artifacts/electrochemical_boundedness_screen.csv`
- `artifacts/electrochemical_perturbation_scenarios.json`
- `artifacts/electrochemical_perturbation_scenarios.csv`
- `artifacts/electrochemical_forcing_scenarios.json`
- `artifacts/electrochemical_forcing_scenario_summary.csv`
- `artifacts/electrochemical_forcing_scenario_events.csv`
- `artifacts/electrochemical_basal_fraction_sensitivity.csv`
- `artifacts/electrochemical_event_bifurcation.json`
- `artifacts/electrochemical_event_bifurcation_continuation.csv`
- `artifacts/electrochemical_event_bifurcation_boundaries.csv`
- `artifacts/electrochemical_model_discrimination.json`
- `artifacts/electrochemical_controller_comparison.csv`
- `artifacts/electrochemical_controller_fit_diagnostics.csv`
- `artifacts/electrochemical_comparison_solver_convergence.csv`
- `artifacts/electrochemical_heldout_protocol_scores.csv`
- `artifacts/electrochemical_heldout_trajectories.csv`
- `artifacts/electrochemical_cross_recovery_matrix.csv`
- `artifacts/electrochemical_unknown_q0_heldout.csv`
- `artifacts/electrochemical_single_threshold_ablation.csv`
- `artifacts/electrochemical_parameter_recovery.csv`
- `artifacts/electrochemical_parameter_correlations.csv`
- `artifacts/electrochemical_structural_sensitivity.csv`
- `artifacts/electrochemical_multiscale_identifiability.json`
- `artifacts/experimental_observation_operator.json`
- `artifacts/energetic_state_reversal_validation.json`
- `artifacts/energetic_state_reversal_protocol.csv`
- `artifacts/energetic_state_reversal_dose_duration.csv`
- `artifacts/energetic_state_reversal_hysteresis.csv`
- `artifacts/energetic_state_reversal_state_loops.csv`

## Claim boundaries

- Saltation and event-resolved finite-difference multipliers establish local asymptotic stability only for the nominal fixed-phase return map and its two-event transverse itinerary. The forced map has no autonomous neutral time-shift multiplier and does not establish global stability.
- The threshold-width response scan reports itinerary-change candidate brackets, unresolved roots, and dependence on initial relay state. It is not global branch continuation or bifurcation proof.
- Conditional algebraic rank establishes coefficient uniqueness only when the relay itinerary, forcing inputs, and fixed structural constants are known.
- The 128-draw Latin-hypercube boundedness screen tests numerical boundedness across declared ranges rather than biological robustness or population probability.
- The slow cubic landscape encodes bistability by construction; its switching thresholds are model coordinates rather than measured physiological limits.
- No primary biological dataset was fitted or analyzed. Parameter recovery and controller discrimination use synthetic observations.

## Repository layout

```text
mitohysteresis/
|-- analysis/
|   |-- build_manifest.py
|   |-- electrochemical_model_discrimination.py
|   |-- run_biological_forcing_scenarios.py
|   |-- run_electrochemical_boundedness_screen.py
|   |-- run_electrochemical_perturbation_scenarios.py
|   |-- run_electrochemical_validation.py
|   |-- run_energetic_state_reversal.py
|   |-- run_event_resolved_bifurcation.py
|   |-- run_experimental_observation_contract.py
|   |-- run_hybrid_numerics_validation.py
|   `-- run_model_discrimination_identifiability.py
|-- artifacts/
|-- figures/
|   |-- generate_electrochemical_replan.py
|   |-- generate_energetic_state_reversal_figures.py
|   |-- prepare_minimal_reference_figures.py
|   |-- reference/
|   `-- source/
|-- manuscript/
|   |-- build_scientific_reports.py
|   `-- submission_package_scientific_reports/
|-- reviews/
|-- src/
|   |-- __init__.py
|   |-- electrochemical_hysteresis.py
|   |-- energetic_state_reversal.py
|   `-- experimental_observation.py
`-- tests/
```
