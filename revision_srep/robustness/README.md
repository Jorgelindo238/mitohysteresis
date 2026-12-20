# How energy demand can hide or eliminate mitochondrial hysteresis

Use the extracted code archive with Python 3.11+ and the dependencies in pyproject.toml. Run from its root. Check MANIFEST_SHA256.txt before regenerating files. Store new output in a separate location. Scripts without an output option should run in a disposable copy. The following commands cover the new revision and require no network after dependency installation.

    python -B revision_srep/robustness/replay.py
    python -B revision_srep/robustness/figure.py
    python -B revision_srep/persistence/figures.py
    python -B revision_srep/mitosis/plot.py
    python -B revision_srep/supplement.py Supplementary_Information.pdf

The first command checks the central comparison, direction constraints, noise tables, all six 40-cycle voltage series and the early M source test. For an abbreviated paired control use python -B revision_srep/mitosis/paired_replay.py --width 35 --out replay35. To regenerate period estimates run python -B review/dynamics/long_run.py in a disposable copy. Only the optional wider map in the repository under review/dynamics/map_grid.py requires Node.js 22. It is separate from the checks in this package. Rendering the PDF requires Playwright and Chromium.

## Supplementary Fig. S10

stress.py generates map.csv (full input width and centred equilibrium separation), accessibility.csv (prepared and settled states), retention.csv and readout.csv. Experiment labels use dimensionless D and β, mV for equivalent drive and observed force, and normalized cycles. For the grid test a uniformly offset grid covers the window with probability min(1, width / spacing) away from scan boundaries. Coverage does not guarantee branch selection.

The random drive uses independent zero-mean Gaussian values held for each block, shared by the two arms. The same standard draws are reused across matched parameter comparisons. N counts independent realizations per condition. The first sampled crossing of the original midpoint by either arm ends uninterrupted retention. A blank first50 denotes a censored median or a single-equilibrium control. A blank retained field denotes a single-equilibrium control. The final count distinct_after_washout scores the two states after restoring the unperturbed midpoint for 2,000 cycles, following 500 perturbed cycles only. Zero denotes no separated pairs. The 95% Wilson limits describe Monte Carlo uncertainty for uninterrupted retention. For monostable controls we start at pulse release to retain the slow transient. Independent Gaussian readout errors are added only to sampled endpoints. above2 counts a signed difference greater than 2 mV, a diagnostic chosen for these comparisons. These are hypothetical amplitudes and times.

respiration.py tests every adjacent pair with independent bounded reading errors. The exact extrema of the source over each potential interval include endpoints and stationary points. The yield ratio is the lower-potential divided by higher-potential pumping yield required for an increase under the most adverse oxygen readings. required_drive is the smallest nonnegative extra equivalent drive to attain equality in the most favourable potential case if the predicted direction is reversed. Interpret it only where the oxygen increase is preserved. No individual data or confidence intervals were inferred.

## Mitotic comparator

mitosis/paired.csv contains both schedules at two tolerances. mitosis/source.csv holds supplementary single-cycle checks varying only the early M source. The older persistence/repeat.csv provides a separate reduced-demand resampling check. S5 and S3 now use paired.csv. The periodic means in review/dynamics/periods.csv use continuous phase integrals. They differ slightly from grid sampling. Paired replay never replaces the reference tables.

The supplementary studies in the remaining guide retain their original file names. The earlier number sequence maps to current figures as shown in revision_srep/convergence/README.md. All biological comparisons are exploratory.
