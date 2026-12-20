# Mitotic polarization across threshold widths and demand levels

Numerical addendum for [PR 1, commit 536d698](https://github.com/Jorgelindo238/mitohysteresis/tree/536d698e265977cfd6ac5c2f509339cc0e102e3c). This analysis addresses the repeated-cycle and integration questions from [Santiago](https://github.com/Jorgelindo238/mitohysteresis/pull/1#pullrequestreview-6419736868) and [Claude](https://github.com/Jorgelindo238/mitohysteresis/pull/1#pullrequestreview-6424149622).

## Which features survive parameter changes?

**The contrast is more reproducible than the exact long periods.** At 45 mV under nominal demand the period-123 orbit attracts nearby states at fixed parameters. Yet even in the smallest parameter grid, only 9 of 121 points reproduced that period. Another 47 had different periods and 65 remained unresolved. All 56 resolved points showed at least one positive early mitotic contrast and a negative period mean. Only five reproduced both period 123 and the count of 43 positive cycles.

![Period map and sensitivity of the six reference cases](Bifurcation.png)

[Download the figure](Bifurcation.pdf) · [Counts for all 18 grids](summary.csv) · [Reference orbits](periods.csv)

Each column gives the number of points matching the centre period out of 121, including the centre. Column headings give half-widths in mV and percentage points of nominal early M demand. The grids sample deterministic parameters. These counts are neither probabilities nor independent biological replicates.

| Width | Demand | Centre period | ±0.25 mV, ±1 pp | ±0.025 mV, ±0.1 pp | ±0.0025 mV, ±0.01 pp |
|---:|---:|---:|---:|---:|---:|
|25 mV|100%|4|80|121|121|
|25 mV|50%|4|110|121|121|
|35 mV|100%|1|121|121|121|
|35 mV|50%|16|3|46|121|
|45 mV|100%|123|1|2|9|
|45 mV|50%|28|6|44|89|

- **25 mV.** At fixed width, all 61 sampled demand levels gave period 4. Varying width as well reduced the match rate in the widest grids.
- **35 mV.** The period-one region spanned sampled widths 27.25–36.25 mV at nominal demand and 28.50–34.75 mV at half demand. At 35 mV every sampled demand from 57% through 105% gave period 1. At 50%, period 16 was confined to a small neighbourhood. In the widest reduced-demand grid, 75 of 87 resolved responses had positive excursions and all 87 had negative means. At nominal demand all 121 responses there were negative every cycle.
- **45 mV.** Every resolved point in the widest grids showed positive excursions with a negative mean under both nominal (78/78) and reduced (89/89) conditions. The exact recurrence interval was highly sensitive to small parameter changes. The unresolved points limit any generalization beyond these counts.

### Period map protocol

We varied the symmetric threshold separation at fixed midpoint 172.5 mV in steps of 0.25 mV from 22.5 to 47.5 mV. We multiplied the early M demand of 0.82 by 0.45 to 1.05 in steps of 0.01. Only the interval [0.80, 0.90) changed. Three nested 11 × 11 grids around each reference pair used the half-widths above. Each run restarted from the same state given below, without continuation from a neighbouring point. The 6,161 regular and 2,166 local pairs overlap at 54 points, giving 8,273 distinct parameter pairs.

The accelerated Taylor implementation in [scan.js](scan.js) tested the recurrence criteria below at 1,024, 2,048, 4,096, 8,192 and 16,384 cycles, stopping at the first successful check. We repeated every point with the smaller step and higher degree. Period labels agreed at all points. For resolved points, switch totals and positive counts agreed and the largest change in a period mean or extreme was below 2 × 10⁻¹⁰ mV. A total of 4,823 regular points had an identified period. The other 1,338 regular and 359 local points failed to resolve within the lag and time limits. Slow convergence, longer periods and aperiodicity remain possible.

This finite-time survey locates sampled regimes. It does not determine exact bifurcation curves, rule out later transients, or test whether the same forcing admits multiple stable orbits. The stability calculations below apply to the six centre cases only. A response period alone cannot distinguish an imposed relay from a continuous bistable mechanism.

## Six reference orbits

**The apparent irregularity at 45 mV resolves into long periodic responses.** At the specified parameters and starting state, all six responses converge numerically to locally attracting periodic orbits. The clearest change occurs at 35 mV. Under nominal demand, polarization decreases during early M every cycle. Under reduced demand, three consecutive increases recur once every 16 cycles.

![Initial 40 cycles and limiting orbits](Attractors.png)

Let C denote mean |ΔΨm| over [0.80, 0.90) minus its mean over [0.70, 0.80), in mV. The period counts forcing cycles. The last column is the largest modulus of the eigenvalues of the full-period return map.

| Width (mV) | Demand | C in cycle 1 | C > 0 in cycles 21–40 | Period | Switches per period | C > 0 per period | Mean C per period | Range of C per period | Radius |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
|25|Nominal|+6.92|10/20|4|10|2/4|+0.35|−5.05 to +6.64|0.617|
|25|Reduced|+7.97|10/20|4|10|2/4|+1.15|−4.29 to +7.81|0.533|
|35|Nominal|−4.67|0/20|1|2|0/1|−4.67|−4.67 to −4.67|0.850|
|35|Reduced|−3.66|3/20|16|30|3/16|−2.17|−4.42 to +7.52|0.212|
|45|Nominal|−5.06|7/20|123|170|43/123|−1.70|−5.91 to +8.98|0.765|
|45|Reduced|−3.98|8/20|28|38|11/28|−0.52|−4.56 to +9.34|0.403|

The first two numerical columns follow the original 4,000-interval left-endpoint convention. The limiting contrasts use continuous window integrals. A cycle is a serial model output. The fractions above are descriptive counts, with no interpretation as cell frequencies or independent observations.

- **25 mV.** Both schedules settle onto a four-cycle sequence with 2, 3, 2 and 3 switches. The sign alternations already occur under nominal demand. The change in demand shifts the mean without changing the period.
- **35 mV.** Under reduced demand the initial positive runs occur at cycles 13–15 and 29–31. The limiting three positive contrasts are approximately +0.93, +6.44 and +7.52 mV. The average remains negative. The 20-cycle window captures only one run.
- **45 mV.** The nominal orbit contracts weakly per cycle (equivalent factor 0.99782). For lag 123, the maximum recurrence discrepancy over the last 128 cycles decreases from 0.1107 at cycle 1,024 to 0.000115 at 4,096 and below 4 × 10⁻¹² at 12,288. The reduced orbit approaches period 28. The first 40 cycles alone cannot establish either period.

## Paired perturbation on the nominal orbit

For each width we took every phase-zero state of its converged nominal orbit, including q. We applied the nominal and reduced schedules separately from the identical state. This isolates the immediate effect of changing demand, whereas comparing settled orbits also includes accumulated history. For each new reduced trajectory we then allowed 1,024 cycles and compared an entire period with the reference reduced orbit, allowing cyclic rotation. All 128 starts returned within 4 × 10⁻¹² mV in both coordinates with matching q.

| Width | Starting states | Mean paired change in C (mV) | Range (mV) | Immediate sign changes |
|---:|---:|---:|---:|---:|
|25|4|+1.00|+0.70 to +1.16|0|
|35|1|+1.02|+1.02 to +1.02|0|
|45|123|+0.86|−0.99 to +1.26|1|

The one sign change at 45 mV is small (+0.051 to −0.095 mV). At 35 mV a single perturbation attenuates depolarization, while repeated perturbations reorganize the switching sequence. The paired tests cover the nominal orbits only. They do not exhaust all possible initial states.

## Numerical checks

1. **Full reintegration.** Each of the six runs starts at 126.0748890975138 mV, ΔpH = 0.5999568054471845 and q = 1. The shared initial state comes from the nominal 35 mV orbit. Other first cycles can be transients. The midpoint stays at 172.5 mV, with thresholds 160/185, 155/190 or 150/195 mV. Demand is 0.82 in M except for the reduced 0.41 input over [0.80, 0.90). Source and late demand are identical across loads. We ran the original event-localized DOP853 implementation for 40 cycles twice, first with relative and absolute tolerances 10⁻¹⁰ and 10⁻¹² and maximum step 1/64 cycle, then 10⁻¹² and 10⁻¹⁴ with maximum step 1/256. We kept the output grid fixed. All 120 archived reduced contrasts were reproduced. Across 240 comparisons the largest change was 1.96 × 10⁻¹¹ mV. No sign, endpoint command or event count changed. Switch times differed by at most 3.7 × 10⁻¹³ cycle.
2. **Separate integration method.** In the visited interior, write x = |ΔΨm| and y = ZT ΔpH in mV. Let a = 1000[0.05 + 0.95q(1 + 0.5S)] and g = 0.22 + 0.82D. Then 2x′ = 0.78a[1 − (x+y)/240] − gx and 5.4y′ = 0.22a[1 − (x+y)/240] − gy. On each forcing segment the coefficients are affine in time. We propagated local Taylor polynomials of degrees 18 and 22 with maximum steps of 0.10 and 0.05 cycle, respectively. The controller switches at the located root of the active guard. Steps are subdivided if the polynomial derivative bound cannot exclude an unresolved crossing. This is a numerical check without rigorous interval bounds on the series remainder. Integrating x within each window instead of averaging the sampled grid changed the 40-cycle contrasts by up to 0.01675 mV, with no sign changes. Numerical integration and sampling errors are distinct.
3. **Period detection.** We used 2,048 cycles per configuration and extended the slowly converging nominal 45 mV case to 12,288 cycles. Over the final 768 cycles we selected the smallest lag from 1 to 256 with both phase-zero coordinates and C recurring within 10⁻⁷ mV, matching q and switch counts, and switch phases within 10⁻⁸ cycle. Both Taylor runs selected the same periods. No contrast changed sign under refinement. To verify closure independently, we restarted the original SciPy hybrid segments at the beginning of each settled period, then propagated the entire period without state resets. DOP853 used tolerances 2 × 10⁻¹³ and 2 × 10⁻¹⁵ and maximum step 1/128. Four-point Gauss integration on each dense substep gave a maximum contrast discrepancy below 1.7 × 10⁻¹¹ mV over all 176 orbit cycles. This last check is one complete period per case, not 12,288 DOP853 cycles.
4. **Local stability.** We multiplied the event-resolved one-cycle Jacobians along each orbit, using central differences of 10⁻⁴, 10⁻⁵ and 10⁻⁶ mV in both coordinates with the initial q fixed. Full-period central differences gave matching spectral radii within 10⁻⁵. The perturbations preserved the switching itinerary. Positive and negative perturbations of 10⁻⁵ mV along either axis shrank after six periods. The maximum norm of the residual relative to the starting perturbation was below 0.46. The 45 mV nominal orbit approaches within 0.030 mV of the active threshold at a segment edge. Parameter sensitivity near segment boundaries remains a separate question.

**Scope.** The periods describe the deterministic forced system at these parameter values. These results establish neither biological hysteresis nor a 123-division physiological cycle. We applied no biological time conversion or noise and did not exhaustively search the basins of attraction.

## Proposed Results paragraph

> At a threshold width of 25 mV, nominal and reduced demand both produced a four-cycle response, with two positive early mitotic contrasts per period. At 35 mV, nominal forcing produced a negative contrast every cycle. Repeated reductions in demand produced three consecutive positive contrasts every 16 cycles, although the period average remained negative. At 45 mV, the apparently irregular early trajectories approached periods of 123 and 28 cycles under nominal and reduced demand, respectively. The long nominal transient made a 40-cycle record insufficient to identify this regime. All six periodic orbits were locally attracting in the numerical return-map analysis.

> The response at 35 mV retained period one throughout the widest grid around nominal demand. At half demand, period 16 occurred at only 3 of 121 points in that grid, although 75 of 87 resolved responses showed positive excursions. At 45 mV under nominal demand, only 9 of 121 points in the narrowest grid reproduced period 123. Positive excursions with a negative period mean persisted at all 56 resolved points in this grid. These simulations suggest that the sign pattern provides a more robust prediction than the precise recurrence interval.

## Reproduction

The paired comparison now appears in Fig. S5 and Table S3. For the submission replay see revision_srep/robustness/README.md. The wider parameter map remains a separate repository analysis. Run from `review/dynamics` in the full repository. The calculations use the model in `src` and the schedule and reference tables in `revision_srep`. We used Python 3.14.11, NumPy 2.4.3, SciPy 1.17.1, Matplotlib 3.10.7 and Node.js 22.14. No network access is needed once dependencies are installed. The full sequence overwrites derived outputs.

```sh
python -B reintegrate.py
python -B long_run.py
python -B verify_orbits.py
python -B analyse.py
python -B paired.py
python -B validate.py
python -B plot.py
python -B map_grid.py
python -B check_map.py
python -B plot_map.py
```

For a quick check, run `python -B validate.py` and `python -B check_map.py`. They replay the limiting orbits, check both stored grids, repeat 12 parameter pairs at both resolutions and compare four additional demand settings with the Python propagator.

- [Regular grid](grid.csv), [refined integration](grid_fine.csv), [local grids](local.csv) and [refined local integration](local_fine.csv). Period 0 denotes unresolved recurrence. Switch and positive counts and contrast statistics cover one period for resolved runs or the final 768 cycles otherwise. The first contrast is integrated continuously. In [summary.csv](summary.csv), sign statistics include only resolved points.

- [Proposed Table S3](Table_S3_proposed.csv), [proposed figure](Attractors.pdf), [40-cycle trajectories](dop853.csv) and [window statistics](windows.csv).
- [Long trajectories](long.csv), [periods](periods.csv), [convergence](convergence.csv) and [one period per configuration](orbits.csv). Event times in each row are phases within the cycle. The chemical state is in mV. The edge margin is the distance to the active threshold at the end of a segment.
- [Integration checks](robustness.csv), [independent orbit replay](orbit_check.csv), [stability](stability.csv) and [paired starts](paired.csv). The blank archive column for nominal demand indicates no corresponding 40-cycle series in the prior package.
