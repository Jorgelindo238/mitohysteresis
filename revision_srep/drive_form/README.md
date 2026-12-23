# Drive form, feedback location and storage times

These scripts produce Figure 3 and Supplementary Table S11. All results are simulations of the two-coordinate model in `revision_srep/convergence/two_state.py`, plus the relay benchmark for the storage-time sweep.

Run from the project root or the extracted code archive. Install dependencies with python -m pip install -e ".[test,manuscript]". The scripts write their tables and figures in this directory. Check the original hashes before running them. Matplotlib uses Arial for the archived figures. Font substitution can change rendering on other systems.

```sh
python -B revision_srep/drive_form/forms.py
python -B revision_srep/drive_form/physical.py
python -B revision_srep/drive_form/timescale.py
python -B revision_srep/drive_form/branch_flux.py
python -B revision_srep/drive_form/figure.py
python -B revision_srep/drive_form/relay_figures.py
python -B -m pytest -q revision_srep/drive_form
```

| File | Contents |
|---|---|
| `widths.csv` | Bistable widths for additive and capacity inputs |
| `critical.csv` | Load above which folds disappear. An empty value means folds persisted up to D = 20 |
| `saturable.csv` | Widths with saturable ATP-linked return |
| `histories.csv` | Final states after opposite pulse orders |
| `basins.csv` | Final branches from 360 starts with feedback in supply or in return |
| `physical.csv` | Switching and relaxation with storage times estimated in seconds. The `model` rows use normalized cycles |
| mixed_contrasts.csv | Equilibria and supply ratios for five allocations including the sign reversal |
| local_times.csv | Local decay times by branch. Table S11 reports the larger time in each pair |
| `timescale.csv` | Relay switches and periodic history gap when both storage times are rescaled |

The storage estimates use published values for isolated rat liver mitochondria and an assumed 180 mV. They give orders of magnitude.

Main-text numbering changed with this analysis. The relay schematic is now Figure 4, the recurring relay response is Figure 5 and the former Figure 5 is Supplementary Figure S13. Older guides in this archive use the previous numbers.

`relay_figures.py` draws main-text Figures 4 and 5 from `artifacts/Fig3_source_data.csv` and `artifacts/Fig3_event_source_data.csv`. `test_relay_figures.py` checks both against the relay model.

Panel 3d draws only simulated normalized supply and equilibrium markers. The experimental comparison belongs to the Discussion. The 8 mV switching calculations use feedback in supply. See Historical_sources.md for the provenance of the sensitivity assumptions.

Use python -B revision_srep/drive_form/render_si.py from the archive root to render the complete Supplementary Information from the assembled HTML with Playwright and Chromium. The earlier supplement.py build function and template alone predate S13 and Table S11. The subsequent guides in SUPPLEMENTARY_README.txt describe the base analyses.
