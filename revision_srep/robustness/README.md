# Hidden and lost hysteresis in a model of mitochondrial energetics

Use the extracted code archive with Python 3.11+ and the dependencies in pyproject.toml. Run from its root. Check MANIFEST_SHA256.txt before regenerating files. Store new output in a separate location. Scripts without an output option should run in a disposable copy. The following commands cover the new revision and require no network after dependency installation.

    python -B revision_srep/robustness/replay.py
    python -B revision_srep/robustness/sigma50.py --out independent50
    python -B revision_srep/robustness/check_sigma50.py independent50
    python -B revision_srep/robustness/noise_origin.py --out origin_check
    python -B revision_srep/robustness/check_origin.py origin_check
    python -B revision_srep/robustness/plot_origin.py
    python -B revision_srep/robustness/plot_sigma50.py
    python -B revision_srep/robustness/figure.py
    python -B revision_srep/persistence/figures.py
    python -B revision_srep/mitosis/plot.py
    python -B revision_srep/supplement.py Supplementary_Information.pdf

The first command checks the central comparison, direction constraints, noise tables, all six 40-cycle voltage series and the early M source test. For an abbreviated paired control use python -B revision_srep/mitosis/paired_replay.py --width 35 --out replay35. To regenerate period estimates run python -B review/dynamics/long_run.py in a disposable copy. Only the optional wider map in the repository under review/dynamics/map_grid.py requires Node.js 22. It is separate from the checks in this package. Rendering the PDF requires Playwright and Chromium.

## Supplementary Fig. S12 and Table S10

The input-location test uses D = 0.75, three gains, 500 normalized cycles and five-cycle blocks. It starts on opposite equilibria after preparation. The noise is additive in the rate equations and piecewise constant in time. There are no state jumps, readout errors or additional dynamical variables.

Each drive offset s times a standard normal random draw contributes a total instantaneous rate SD of B times s, where B = K [f/2 + (1-f)/5.4]. Voltage-only and chemical-only forcing route that rate through one coordinate. In the pH equation the corresponding SD in pH units per cycle is the rate SD divided by 61.5. The grid uses the archived drive estimate multiplied by K divided by the dot product of the forcing vector and the two response times. This matches the scale of the steady forcing for grid placement. All reported rate comparisons use the same instantaneous normalization. No horizontal rescaling is fitted to the outcomes.

The 15 amplitudes, including zero, are evaluated with four batches of 128 Gaussian sequences. For each sequence, one upper-arm trajectory is paired with a lower arm driven by the same draws and separately with one driven by independent draws. The signed score equals (original minus reversed) divided by n. It is a difference in marginal high-branch probabilities. Independent arms can end on different branches even when the initial order has no predictive value. Shared and independent scores have the same expectation since changing correlation preserves each marginal. Counts and intervals from matched runs are correlated.

noise_origin_curves.csv contains all 270 outcome counts. In noise_origin.csv, sd_equiv_mV refers to the equivalent drive s at R = 0.5. low and high are pointwise percentile limits in the same units. Multiply these by B to obtain the intervals in Table S10. sd_rate_mV_cycle is the rate SD in mV per normalized cycle. sd_pH_cycle is applicable only to direct chemical forcing. changed counts discrepancies on halving the step. max_up is the largest positive step in the empirical score. confirm fields use fresh sequences at each interpolated amplitude. All six scenarios reuse the Gaussian schedules for matched comparisons. The three sources use fresh draws relative to Table S8.

The numerical check recomputes crossings from counts, checks units, and compares the regenerated files with the archive. Plotting and SI generation read the archived data. The simulation can run with --jobs 1. The optional plot command writes figures in place and should run in a disposable extraction.

## Supplementary Fig. S11 and Table S8

Run the second and third commands above to regenerate and compare 96 estimates and 2,304 curve points without touching the reference inputs. Use --jobs 1 to limit the number of worker processes. The plotting script and SI renderer use the archived tables. The earlier replay.py covers the preceding checks only.

sigma50.py varies the SD in mV of a Gaussian offset on the drive, held constant within blocks. Each arm begins on its own stable branch at the midpoint, after successful preparation. The starting equilibria are computed from the same parameters. A single Gaussian history drives both arms. The grid uses gains 1.05, 1.15, 1.35 and loads 0.65, 0.75, 0.85. There is no bistable interval at 1.05 and 0.85, so both measures are undefined there. Time is in normalized cycles. One experiment of 500 cycles supplies both the 100-cycle prefix and the full record. A copy is classified at each endpoint without altering subsequent exposure.

The recovered endpoint tests distinct final basins after removal of the perturbation. The potential test in “Classifying recovery after the drive returns to its midpoint” immediately above Supplementary Table S9 avoids long integrations once a basin is certain. The uninterrupted endpoint is a separate diagnostic based only on the signs at block boundaries. Never treat this as continuous event detection. Both endpoint estimates use fresh pilot, estimation and confirmation draws. Sequences are paired across amplitudes, gains and loads within each stage and block duration. Different exposure windows are correlated. The 1,000 bootstrap samples resample whole columns of the success matrix. The intervals capture Monte Carlo variation conditional on the selected grid, excluding interpolation and biological uncertainty.

sigma50.csv gives the first linearly interpolated downward crossing, its percentile limits, largest upward step in the measured fraction, number of endpoint changes on step refinement, and confirmation count at the interpolated SD. sigma50_curves.csv gives the raw counts at each tested amplitude. Parameter combinations are not biological replicates. For Fig. S11 and Table S8, read these tables together with the unnumbered Supplementary Methods on retention. The table of relay constants formerly in the main article is Supplementary Table S9.

## Supplementary Fig. S10

stress.py generates map.csv (full input width and centred equilibrium separation), accessibility.csv (prepared and settled states), retention.csv and readout.csv. Experiment labels use dimensionless D and β, mV for equivalent drive and observed force, and normalized cycles. For the grid test a uniformly offset grid covers the window with probability min(1, width / spacing) away from scan boundaries. Coverage does not guarantee branch selection.

The random drive uses independent zero-mean Gaussian values held for each block, shared by the two arms. The same standard draws are reused across matched parameter comparisons. N counts independent realizations per condition. The first sampled crossing of the original midpoint by either arm ends uninterrupted retention. A blank first50 denotes a censored median or a single-equilibrium control. A blank retained field denotes a single-equilibrium control. The final count distinct_after_washout scores the two states after restoring the unperturbed midpoint for 2,000 cycles, following 500 perturbed cycles only. Zero denotes no separated pairs. The 95% Wilson limits describe Monte Carlo uncertainty for uninterrupted retention. For monostable controls we start at pulse release to retain the slow transient. Independent Gaussian readout errors are added only to sampled endpoints. above2 counts a signed difference greater than 2 mV, a diagnostic chosen for these comparisons. These are hypothetical amplitudes and times.

respiration.py tests every adjacent pair with independent bounded reading errors. The exact extrema of the source over each potential interval include endpoints and stationary points. The yield ratio is the lower-potential divided by higher-potential pumping yield required for an increase under the most adverse oxygen readings. required_drive is the smallest nonnegative extra equivalent drive to attain equality in the most favourable potential case if the predicted direction is reversed. Interpret it only where the oxygen increase is preserved. No individual data or confidence intervals were inferred.

## Mitotic comparator

mitosis/paired.csv contains both schedules at two tolerances. mitosis/source.csv holds supplementary single-cycle checks varying only the early M source. The older persistence/repeat.csv provides a separate reduced-demand resampling check. Supplementary Fig. S5 and Supplementary Table S3 use paired.csv. The periodic means in review/dynamics/periods.csv use continuous phase integrals. They differ slightly from grid sampling. Paired replay never replaces the reference tables.

The supplementary studies in the remaining guide retain their original file names. The earlier number sequence maps to current figures as shown in revision_srep/convergence/README.md. All biological comparisons are exploratory.
