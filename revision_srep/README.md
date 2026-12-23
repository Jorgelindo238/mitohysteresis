# Reproducing the Scientific Reports revision

Start with the [drive and feedback guide](drive_form/README.md) for Figures 3–5, Supplementary Table S11 and the complete Supplementary Information. The branch calculations use the same two states as Figure 2. The separate relay benchmark adds a command. Figure S13 contains the earlier phase and perturbation comparison.

For Table 1, run `python -B revision_srep/access/recovery.py` from the root. Compare [recovery.csv](access/recovery.csv) with the full-sequence control in [challenge.csv](convergence/challenge.csv). The first changes recovery alone. The second shifts both preparation and recovery. Load, drive and the duration of the hold are model quantities.

See the [continuous model guide](convergence/README.md) for Figure 2 and the figure numbering, the [respiratory and yeast comparisons](flux/README.md) for Figure S8 and the [centre analysis](centre/README.md) for Figure S9. The Kim and yeast summaries are described separately from the synthetic benchmarks below. Check the archive hashes before re-running scripts that regenerate files in place.

The four holds in recovery.csv use zero drive, the calculated midpoint and offsets of ±0.020 mV from that midpoint. The two arms receive opposite orders of the same pulses before a common 5,000-cycle hold. Run `python -B revision_srep/convergence/verify.py` for the quasistatic areas at β = 1.05 and the load interval at fixed drive beside Supplementary Table S4. The verifier also checks the gain rescaling of the limiting area. The relay parameters are in Supplementary Table S9.

## Current sensitivity analyses

[Supplementary Fig. S12 and Table S10](robustness/README.md) compare shared and independent noise in the drive, voltage rate and pH rate. Run `python -B revision_srep/robustness/noise_origin.py --out origin_check`, followed by `python -B revision_srep/robustness/check_origin.py origin_check`.

For **Supplementary Fig. S11 and Table S8**, run `python -B revision_srep/robustness/sigma50.py --out independent50` and then `python -B revision_srep/robustness/check_sigma50.py independent50`. See the [estimation and verification guide](robustness/README.md).

Run `python -B revision_srep/robustness/replay.py` to check the new results without replacing the reference files. See the [extraction and replay guide](robustness/README.md) for the uncertainty tests, supplementary figure, period data and isolated 35 mV check. Node.js 22 is used only by the optional repository map in review/dynamics. The paired checks run in Python.

## Earlier simulation benchmarks

The following instructions use the historical figure numbering. Times for these simulations are measured in normalized cycles.

Use Python 3.11 or later and install the project with `python -m pip install -e ".[test,manuscript]"`. The new numerical runs used Python 3.14.11, NumPy 2.4.3, SciPy 1.17.1 and Matplotlib 3.10.7. To produce the optional SI PDF install Playwright and its Chromium browser separately.

## Main Figure 7 and Supplementary Figure S5

Run the following commands in order.

```sh
python -B revision_srep/mitosis/simulate.py
python -B revision_srep/mitosis/plot.py
python -B revision_srep/mitosis/paired_replay.py --out paired_check
python -B revision_srep/persistence/figures.py
python -B -m pytest -q tests/test_simulated_mitosis.py
```

- In `mitosis/loads.csv`, demand follows the nominal trajectory through late S/G2. Nominal demand remains 0.82 from phase 0.80 until the cycle ends. Reduced demand is 0.41 during [0.80, 0.90) and 0.82 thereafter. Repeated phase coordinates draw vertical jumps. The input is a dimensionless perturbation with no empirical fit.
- In `mitosis/metrics.csv`, return_ratio and change_mV compare early M with [0.70, 0.80). Both runs start at 126.0748890975138 mV, ΔpH 0.5999568054471845 and q = 1. The peak gap uses a separate pair initialized at ΔΨm 135 mV and a pH contribution of 37.5 mV, with opposite commands. This pair probes initial-state sensitivity. The free order experiment in S1 starts each arm with the same command. Absolute refinement differences compare 4,000 and 8,000 intervals, also halving the maximum internal step.
- Figure S5 and Table S3 use the strict runs for both schedules in `mitosis/paired.csv`. The last 20 cycles are serial observations. The paired replay checks the supplied values and writes to `paired_check`. To regenerate the reduced-demand subsampling check in `persistence/repeat.csv`, run `python -B revision_srep/mitosis/repeat.py` in a working copy. The coarse estimate uses every fourth grid point. Figure 7 files are written to `revision_srep/mitosis`. Figures S4 and S5 are written to `revision_srep/persistence`.

## History, recovery and sweeps

### Slow-relaxation control alongside Figure S1

Run `python -B revision_srep/three_models/lag_control.py` from the root to print signed differences (A minus B) as CSV. The script leaves the reference files unchanged. The separate `lag_counterexample` protocol in `history/paired_protocols.json` permutes three loads of equal duration. Both arms start at the state in S1a and share the same forcing from phase 0.65. The single-valued command target has midpoint 172.5 mV, scale 6 mV, relaxation time 0.4 cycle and zero feedback.

Time zero in the output is the selected match at phase 0.80. The command still differs by 0.00590. The Δp gap reaches 0.0290 mV after 0.05 cycle and 0.0884 mV after 0.20 cycle. Beyond phase 1, the script extends the final source (0.12) and demand (0.82) without resetting the state. At 40 cycles after matching, the absolute gap is below 10⁻⁶ mV. This diagnostic uses a different input sequence from the relay example. The two amplitudes cannot define a threshold for hysteresis.

### Reproducing the figures and tables

```sh
python -B revision_srep/three_models/experiment.py
python -B revision_srep/three_models/challenge.py
python -B revision_srep/three_models/stress.py
python -B revision_srep/three_models/verify.py
python -B revision_srep/trace.py
python -B revision_srep/plots_s1_s3.py
python -B revision_srep/persistence/recovery.py
python -B revision_srep/persistence/sweep.py
python -B revision_srep/persistence/figures.py
```

The precomputed tables allow selective reruns. The parameter and noise screens can take considerably longer than plotting. Retain the supplied schedules and seeds.

| Supplement | Inputs and outputs |
|---|---|
| S1 | The equal_two_inputs schedule in history/paired_protocols.json defines both histories. history/traces.csv contains synthetic trajectories. See three_models/free_summary.csv and persistence/free_sensitivity.csv. |
| S2 | three_models/six_reference.csv contains recovery gaps. The single exposure and six pulses have equal cumulative durations. |
| S3 and Table S1 | three_models/speed_grid.csv, speed_noise.csv, six_noise.csv and the corresponding draws, controls, mismatch and refinement tables. The classifier assumes a closed set of templates. |
| S4 and Table S2 | persistence/hold_controls.csv at scale 1, relaxation_sweep.csv and sweep.csv. Missing refinement entries indicate no tight run. The long holds and ramps are mathematical tests. |
| S5 and Table S3 | Strict nominal and reduced runs in `mitosis/paired.csv`. The reduced-only `persistence/repeat.csv` supplies the subsampling check. |

Optional PDF command after installing Playwright and Chromium

```sh
python -B revision_srep/supplement.py Supplementary_Information.pdf
```

## Earlier figures and integrity

Figure 2 uses `revision_srep/convergence/figure.py`. Figures 1 and 3–6 retain the artwork of the original Figures 1 and 2–5, respectively. The generators for those earlier figures are `figures/prepare_minimal_reference_figures.py`, `figures/generate_electrochemical_replan.py` and `figures/generate_energetic_state_reversal_figures.py`. The shared equations are in src. The earlier analysis programs are in analysis. Rebuild the local analysis manifest after regenerating tables or changing platforms with `python analysis/build_manifest.py`. The archive manifest authenticates the distributed files independently of Git line endings. The repository also retains historical tests and builders for earlier journal packages. The six legacy package tests skip when that older package is absent. The current package is checked separately by `review/check_package.py` in the repository.
