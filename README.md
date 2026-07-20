# Mitochondrial protonic–geometry control model

This repository contains the code, analyses, figures, and PLOS Computational Biology manuscript for a five-state nonlinear control model of mitochondrial protonic–geometry dynamics and hysteresis.

## Current manuscript

- PLOS Word manuscript: `manuscript/manuscript_plos_computational_biology.docx`
- Reproducible manuscript source: `manuscript/manuscript_plos_source.md`
- Word builder: `manuscript/build_plos_docx.py`
- Pre-revision snapshot: `archive/pre_control_hysteresis_20260717_1413/`

The corresponding-author email remains an explicit placeholder requiring confirmation before submission.

## Model

The integrated state vector is

```text
x = [DeltaPsi_m, DeltapH, G, rho, W]
```

where `G` is realized mitochondrial geometry, `rho` is damage burden, and `W` is a nonlinear selective-override state. The core derived quantities are

```text
DeltaP = DeltaPsi_m + beta_pH * DeltapH
h      = DeltaP / (DeltaPsi_m + epsilon)
```

The architecture combines:

- a slow geometry-feedback loop;
- a faster, gain-scheduled protonic loop;
- a selective override with positive self-feedback;
- stress-independent cell-cycle set points.

The positive feedback in `W` creates a bistable interval and hence direction-dependent stress continuation. No additional historical state is introduced.

## Reproduce the revision

Python 3.11 or later is recommended.

```bash
python -m pip install -r requirements-lock.txt
python -m pytest -q
python analysis/remediation_analyses.py
python analysis/build_manifest.py
python figures/generate_all_paper_figures.py --no-show
python manuscript/build_plos_docx.py
python audit_manuscript_numbers.py
```

## Principal numerical results

- Healthy periodic closure: all five states close after four cycles.
- Healthy mean `DeltaP`: 182.8 model mV.
- Ascending override transition: `sigma = 0.8` on the sampled grid.
- Descending release: `sigma = 0.1` on the sampled grid.
- Coexisting branches at `sigma = 0.2`: mean `DeltaP` values 181.5 and 127.6 model mV.
- Removing override self-feedback eliminates branch coexistence.
- After a `sigma: 1.2 -> 0` step, the low-override branch is recovered by cycle 4.

These values are parameterization-specific hypotheses, not universal biological thresholds.

## Repository map

```text
holography/
|-- analysis/
|   |-- remediation_analyses.py
|   `-- build_manifest.py
|-- archive/
|   `-- pre_control_hysteresis_20260717_1413/
|-- artifacts/
|   |-- validated_results.json
|   |-- stress_sweep.csv
|   |-- recovery_trajectories.csv
|   |-- controller_comparison.csv
|   `-- model_manifest.json
|-- figures/
|   |-- concept_model_architecture.py
|   `-- generate_all_paper_figures.py
|-- manuscript/
|   |-- manuscript_plos_computational_biology.docx
|   |-- manuscript_plos_source.md
|   `-- build_plos_docx.py
|-- src/
|   |-- model_circuit.py
|   `-- simulation_circuit.py
`-- tests/test_model_contract.py
```

## Scope

The formulation is phenomenological and manually calibrated. It does not represent proliferation, mutation, invasion, tumor growth, or clinical response. Formal continuation, global sensitivity analysis, and fitting to longitudinal mitochondrial measurements remain future work.

## License

MIT License.
