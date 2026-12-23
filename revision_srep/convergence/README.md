For Supplementary Table S5 and the yeast lineage calculation run python -B revision_srep/convergence/pulse_test.py from the extracted root. Requires NumPy and SciPy. The 192 simulations are deterministic. The lineage calculation uses published summary rates from Bagamery et al. (2020), doi 10.1016/j.cub.2020.08.092. Times in lineage_null.csv are hours. Times in pulse_test.csv are normalized cycles. A and B denote signed pulse order as in Table S5. Start -1 and +1 denote the shared low and high equilibrium, respectively. The two solvers independently repeat each case. The earlier convergence analysis follows below.

# Reproducing the convergence analysis

The two dynamic variables are membrane potential magnitude and Z times the pH gradient. Protonmotive force is their sum. Use Python 3.11+ with NumPy, SciPy, Matplotlib and Pillow. From the archive root run

    python -B revision_srep/convergence/two_state.py
    python -B revision_srep/convergence/challenge.py
    python -B revision_srep/convergence/offset.py
    python -B revision_srep/convergence/cycle.py
    python -B revision_srep/convergence/stability.py
    python -B revision_srep/convergence/verify.py
    python -B revision_srep/convergence/figure.py
    python -B revision_srep/convergence/periodic_figure.py

The checker can also be run first against the distributed tables. The plots and replays use simulated results only. Compare numerical values with tolerance across platforms. Check the archive manifest before regeneration. The analytical derivation, including units, is in Methods and Supplementary Table S4. The Supplementary Information uses revision_srep/supplement.py and the companion HTML. Pages 8 to 10 cover the prescribed slow-state comparator and the two-coordinate model.

| Current display | Source |
|---|---|
| Figure 1 | original Fig1 |
| Figure 2 | convergence/figure.py, using the six new tables and analytical curves |
| Figure 3 | drive_form/figure.py, with branch_flux.py and physical.py for Table S11 |
| Figures 4–5 | drive_form/relay_figures.py, using the original Fig3 orbit |
| Figure 6 | original Fig5 |
| Supplementary Fig. S13 | original Fig4 |
| Figure 7 | original mitosis/Fig7_simulated |
| Supplementary Figs. S1–S5 | unchanged history, recovery and mitotic benchmarks |
| Supplementary Fig. S6 | original Fig6 slow-state comparator |
| Supplementary Fig. S7 | convergence/periodic_figure.py, cycle.csv and return.csv. See stability.csv for the local multipliers. |

The historical file names and source-code comments in the comparison models use the previous numbering. In the new tables x and y are in mV, dph is in pH units and dp is the signed sum of the x and y differences. T denotes cycle units per ramp. The loop integral has units mV². D is normalized load. Centred = 1 means that the input centre shifts for the entire protocol. Diagnostic holds are separate copies. No trajectory is reset between consecutive challenges. The linear back-pressure contribution and hypothetical saturating source law apply locally. Neither the gain nor the dimensionless load is a measured cellular parameter.
