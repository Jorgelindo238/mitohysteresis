# Respiratory sensitivity and yeast recovery

Respiratory and yeast comparisons and Fig. S8. From the extracted archive root with NumPy, SciPy, Matplotlib and Pillow, run

    python -B revision_srep/flux/constraint.py
    python -B revision_srep/flux/transfer.py
    python -B revision_srep/flux/figure.py

All three steps run offline using the bundled summaries and convergence/two_state.py. No experimental images are included. Fig. S8 uses analytic and simulated curves. The manuscript PDF is a reading copy. The editable manuscript is the DOCX.

## Input provenance

Kim, Ripple and Springett (2012), https://doi.org/10.1016/j.bpj.2012.02.003, Figs. 3, 4 and 8 and associated Results. kim.csv is an approximate hand transcription of summary points for analysis. Use reported endpoints where available. Linear axis anchors on the PMC rasters were 0–60 µM/min over y=219 to 9 in Fig. 3, 0–225 electrons/s over y=207 to 17 in Fig. 4 and 0–200 mV over y=640 to 18 in Fig. 8. The SD columns are descriptive readings in the same units. Rounding of total and components is independent. Baseline is retained for context and excluded from every fit. The underlying heme model uses turnover to infer the chemical component. No independent pH trace or individual records were available.

Nanda and Murray, https://doi.org/10.64898/2026.03.30.715437, v2. Code and data at https://doi.org/10.5281/zenodo.22019404 and https://github.com/piyushnanda-sysbio/mitochondrial_bistability/tree/7765d667054bc0faa9249dea2427f71386449268 . See nanda/sources.json for paths and Git blob identifiers. To recheck the source summaries with network access and requests use python -B revision_srep/nanda/audit.py and optionally python -B revision_srep/nanda/deposit.py for the Zenodo byte-range check. These scripts read arrays, text and saved notebook outputs without running external code. They cache files under tmp/lit/nanda. The interpretation of arrestors_fraction.npy remains conditional because arrestors_data.csv was absent. Keep only rows with visible=1 for comparisons. The up arm starts at zero inhibitor. The down arm starts at 2 mM. Recovery fractions equal one minus arrest. The three inferred blocks are given equal weight. The two other titrations have separate dose columns in independent.csv.

## Interpretation

bounds.csv varies the feedback centre, width and intervals. raster_low and raster_high are extrema on a 101 by 101 grid varying both endpoints by ±0.5 mV. They exclude biological and systematic uncertainty. drive_test.csv gives the critical lower-potential minus higher-potential drive change for equal supply. fit.csv profiles a free common drive and positive scale for each gain. The electrical-only case deliberately substitutes voltage for total force as a diagnostic. No statistical weights or biological parameter estimates are inferred.

transfer.csv uses fractions for recovery, gap and root mean square errors. Training uses Fig. 3D with four starts and limits L in [0,0.25], H in [0.4,1], width in [0.05,100] mV, k in [50,1500] µM and n in [0.25,8]. The OCR alternative uses k=229.5732902 µM and n=3.6673829 from a Hill fit to all ten Fig. 4C means, including negative high-dose readings. It uses the normalized shape only. A 0.001 mV grid inverts the equilibrium curve. T is a common hold in model cycles. The six dose pairs from Fig. 4A contribute only to descriptive errors. Earlier exploration of these data and the choice of example preclude prospective validation. The Radau check repeats the plotted scenario at the nine tabulated times with a tolerance of 10⁻⁶ in recovery fraction. LSODA is used throughout the grid.
