# Independent reviewer report: statistical inference, identifiability, and reproducibility

**Journal:** PLOS Computational Biology  
**Review type:** Anonymous, independent domain review  
**Scope:** Current `manuscript/manuscript_plos_source.md`, the corresponding `step9_current.docx`, implementation, tests, formal-analysis scripts, frozen artifacts, figures, manifest, and `S1_Code_and_Data.zip`. Prior reviewer reports were not consulted.

## Overall recommendation

**Major revision.** I did not identify a fatal contradiction in the reported frozen numerical results: the 65/128 count and the quoted Spearman coefficients agree with the supplied artifacts, all 128 recorded runs succeeded, the test suite passes, and the manuscript is unusually careful about distinguishing a constructed mechanism from biological evidence. However, the current public-repository statement is false for the version reviewed, the robustness fraction has no sampling/design uncertainty analysis, and the Fisher-information correlation display is not statistically interpretable for a rank-deficient FIM. These are remediable, but the public copy-of-record problem is a **submission blocker**.

## Summary assessment

The manuscript presents a deterministic, manually parameterized, periodically forced model and asks whether feedback can produce path-dependent mitochondrial energetic trajectories. Its strongest computational evidence is the coexistence and local stability of two periodic solutions in the reference parameterization, continuation through an intervening repelling segment, selector-feedback ablation, and a conditional parameter ensemble. The authors appropriately state that no biological data were fitted and that the mechanism is hypothesis-generating.

The statistical layer is weaker than the dynamical layer. The Latin-hypercube experiment is a useful screening pilot, not a quantified robustness probability. The information analysis is a local sensitivity-rank calculation under assumed independent errors, not structural or practical identifiability. The manuscript often says this correctly, but Figure 5F and some concise headline language still invite stronger interpretation than the analysis supports.

## Major concerns, ranked

### 1. [Fatal for the present submission package] The cited public repository is not the reviewed work

The Data Availability statement says that all current code and source data “are maintained at” `https://github.com/Jorgelindo238/mitohysteresis` (`manuscript/manuscript_plos_source.md:585–587`). On 2026-07-23, that public repository contained one commit and an older README with materially different numerical results (for example, mean PMF 182.8, switching at 0.8/0.1, branch means 181.5/127.6) and stated that formal continuation and global sensitivity remained future work. The current local tree has extensive modified and untracked source, analysis, test, and artifact files relative to commit `c209b0bfaf70dbe7bfac328de7341a7daff63ded`. There is no release or permanent DOI.

PLOS Computational Biology requires the code underlying the findings to be available to reviewers and requires the Data Availability Statement to identify the repository and, ordinarily, a DOI or other persistent identifier. The local S1 archive is helpful but does not make the GitHub claim accurate.

**Required remediation:** commit the exact reviewed state; tag a release; archive it in Zenodo or another versioned repository; record the commit and DOI in the manuscript, S1 README, and manifest; and verify that the public release reproduces the manuscript numbers. Do not submit while the URL resolves to the older model. Relevant policy: https://journals.plos.org/ploscompbiol/s/submission-guidelines.

### 2. [Major, remediable] “65 of 128” is reproducible descriptively but is not uncertainty-quantified robustness

The artifact contains 128 successful rows and exactly 65 rows meeting the declared `W gap > 0.50` and `P gap > 20 mV` rule, so the reported 50.8% is arithmetically correct (`manuscript/...source.md:99`; `analysis/formal_dynamics.py:1275–1329`). Nevertheless:

- only one 128-point Latin hypercube and one design seed were used;
- the 12 independently uniform ranges are expert-chosen sensitivity intervals, not distributions supported by measurement;
- many other parameters are fixed;
- dependencies and physically admissible joint constraints among parameters are ignored;
- no replicated Latin hypercubes or convergence analysis establish stability of the fraction or parameter ranking;
- no uncertainty interval is reported; a merely illustrative binomial-style Wilson interval would be 42.2–59.3%, although ordinary binomial inference is not formally justified for a single Latin-hypercube design;
- the classification threshold sensitivity is not reported. In the frozen sample the count is 66 at `P gap > 15`, 65 at `>20`, 62 at `>25`, and 55 at `>30 mV` (the W threshold from 0.40 to 0.60 changes none of these counts).

The strongest associations are plausible and match the artifact, but 24 unadjusted Spearman tests are produced and nonlinear interactions are not assessed (`analysis/formal_dynamics.py:1334–1355`). The code also computes `coexistence_fraction` over successful runs only (`analysis/formal_dynamics.py:1323–1329`), contrary to the Methods statement that failures count as non-successes. This does not change the current 65/128 result because all runs succeeded, but it is a latent reporting bug.

**Required remediation:** present 65/128 as a conditional design fraction, not a probability that the mechanism is robust; repeat several independently seeded/scrambled designs and report convergence across sample sizes; show threshold sensitivity; justify or nondimensionalize ranges; report failures in the denominator; and either add an interaction-capable global sensitivity design (Morris/Sobol, with adequate sample size) or explicitly limit inference to exploratory marginal rank associations. Multiple-testing-adjusted intervals or bootstrap uncertainty for correlations should be supplied.

### 3. [Major, remediable] The ensemble does not formally verify coexistence or numerical quality for each sampled parameter set

Each sample is integrated from two fixed, named seeds and classified from mean gaps (`analysis/formal_dynamics.py:1293–1319`). The row output does not retain cycles-to-closure, endpoint and waveform closure errors, bound contacts, saturation fractions, branch distances, or local Floquet multipliers. Thus, the archive demonstrates two seed-dependent closed responses under a loose operational rule, but it does not verify for each successful sample that two distinct locally attracting periodic roots were refined and retained under tighter integration, alternative solvers, phase shifts, or nearby seeds.

This matters because the high-selector reference orbit is actuator-limited for the entire cycle (`manuscript/...source.md:83`), and the model contains clipping/boundary operations. Classification and derivatives may change at active-set transitions.

**Required remediation:** export closure and saturation diagnostics per sample; repeat at least a stratified subset (near the classification boundary and at extreme gaps) with tighter tolerances and DOP853/Radau; perturb phase and all five initial-state coordinates around each seed; and refine/compute Floquet multipliers for a representative subset. The manuscript should call the 65 cases “two-seed operational coexistence” unless this stronger verification is performed.

### 4. [Major, remediable] Figure 5F treats a singular-FIM pseudoinverse as an ordinary parameter-correlation matrix

The combined phase-resolved FIM has numerical rank 11 of 12; its smallest eigenvalue is `2.32×10^-6`, below the implemented threshold, and the manuscript acknowledges one unresolved direction (`manuscript/...source.md:111–115, 493`). Nevertheless, the code applies `pinv(FIM)` and converts it to a covariance correlation matrix (`analysis/formal_dynamics.py:1359–1385`). For a structurally/local-rank-deficient information matrix, the inverse covariance is not finite in the null direction. A Moore–Penrose pseudoinverse discards that direction and can yield deceptively finite “correlations.” For example, the supplied matrix gives correlations of 0.99995 between the cristae and leak geometry gains and 0.992 between chemical exchange and counterion conductance, but these should not be read as estimable parameter correlations.

**Required remediation:** relabel the panel as a correlation/cosine matrix of sensitivity columns, or display the identifiable-subspace geometry and null vector. Do not label `pinv(FIM)` as a parameter covariance without a prior or regularized likelihood. Name and interpret the unresolved linear combination.

### 5. [Major, remediable] The information-rank claim lacks numerical and design robustness

The FIM uses one ±1% log-parameter step, one rank cutoff (`10^-10 max(λmax,1)`), assumed independent homoscedastic errors, and only 12 selected parameters (`analysis/formal_dynamics.py:1472–1584`; Methods at line 493). No step-size convergence, rank-threshold profile, correlated/phase-dependent noise, missing observations, or alternative parameter scaling is assessed. The high branch lies on a controller saturation surface, where central derivatives may be nonsmooth. Moreover, 12 phase observations per variable are compared with one mean per variable, so the higher information trace is partly a consequence of a larger assumed independent observation budget; the manuscript acknowledges this but the Abstract’s shorter claim does not.

This is not structural identifiability, practical identifiability, or validation. It is useful experimental-design evidence if presented narrowly.

**Required remediation:** repeat sensitivities at several perturbation sizes and solver tolerances; report singular values/rank over a reasonable threshold range; test plausible temporal/error correlations and an equal-budget comparison; check that perturbed high-branch simulations remain on the same branch and active set; show the least-informed parameter combination; and replace “more parameter information” in the Abstract with “higher local sensitivity rank under the stated synthetic design,” unless the stronger analysis is added.

### 6. [Major but compatible with a hypothesis paper] There is no empirical model validation

No observations, likelihood, calibration, out-of-sample prediction, posterior predictive check, or external dataset support the numerical parameterization. The manuscript clearly says so (`manuscript/...source.md:115, 147–149`), which prevents a fatal inferential error. Still, “organizing principle” in the title and “supports the hypothesis” in the Conclusion may be read biologically, whereas the work currently establishes mathematical possibility in one model family.

**Required remediation:** either add empirical validation/calibration, or consistently say “the model supports mathematical plausibility and yields a falsifiable hypothesis.” The title and Conclusion should not imply an established mitochondrial function.

## Minor concerns

1. The four `Fig3_source_data.csv`–`Fig6_source_data.csv` files are not included in S1, despite the Data Availability wording; underlying panel data are present under other filenames. Figure 5 and Figure 6 each draw from several files, while their named source CSVs are incomplete aliases. Add a panel-to-file map and make the statement exact.
2. The README reproduction command uses `--reuse-static` (`README.md:62–77`), which reuses prior Floquet and identifiability blocks. This verifies a frozen artifact but is not a clean regeneration. Provide separate `reproduce-from-scratch` and `verify-frozen` commands.
3. The manifest records versions, hashes, parameters, and solver settings, which is strong, but omits Git commit/tag, complete command lines, random seeds as a dedicated provenance block, expected runtimes/hardware, and status of a clean working tree.
4. Current CI runs tests and basic generation but not the formal workflow, artifact audit, or package integrity. Add at least formal smoke tests and frozen-output verification.
5. The robustness CSV should include error fields for all rows, closure diagnostics, and explicit units/definitions in a data dictionary.
6. Report confidence intervals for Spearman coefficients and label raw versus adjusted p-values; p-values are secondary for a deterministic screening design.

## Reproducibility audit

| Item | Finding | Status |
|---|---|---|
| Unit/integration tests | `python -m pytest -q`: **25 passed** locally | Pass |
| Manuscript/artifact audit | `python analysis/audit_outputs.py`: **pass**; 55 native equations, no empty math arguments | Pass |
| 65/128 claim | Independently recounted from `robustness_ensemble.csv`: **65/128**, all 128 marked successful | Pass, conditional |
| Spearman values | Top P-gap correlations reproduce: threshold −0.5130, authority loss 0.4295, self-feedback 0.4193 | Pass |
| FIM ranks | Frozen combined design reproduces ranks 7/12 (means) and 11/12 (phase-resolved) | Pass, interpretation limited |
| Environment | Exact core dependency lock; frozen manifest records Python 3.14/Windows and package versions | Good |
| Provenance | SHA-256 source/artifact manifest exists | Good but lacks commit/commands |
| Supporting archive | Contains model, analyses, tests, frozen artifacts, and MIT license | Good |
| From-scratch regeneration | Published recipe reuses static blocks; expensive end-to-end clean build not demonstrated in this review | Partial |
| Public availability | GitHub is public but materially stale and has no release/DOI | **Fail / submission blocker** |
| Empirical validation | No biological data or likelihood | Absent by design |

## Required analyses/code/manuscript edits

**Before submission:** synchronize and permanently archive the repository; correct Data Availability; fix the FIM correlation panel/label; correct the failure denominator; expose per-sample numerical diagnostics; add replicated-LHS and classification-threshold analyses; and narrow the Abstract/Conclusion information and robustness wording.

**Strongly recommended during major revision:** equal-budget and noise-correlation information analyses; finite-difference/rank-threshold stability; representative Floquet confirmation across the ensemble; an interaction-capable global sensitivity design; and a clean, automated, hash-checked reproduction target.

**Optional future work:** formal structural-identifiability analysis of a smooth, observation-specific model; profile-likelihood or Bayesian practical identifiability once data exist; stochastic/heterogeneity extensions; and prospective experimental validation.

## Prioritized acceptability checklist

- [ ] **P0:** Public release exactly matches the manuscript and S1; versioned DOI/commit appears in Data Availability and manifest.
- [ ] **P0:** Figure 5F no longer presents a singular-FIM pseudoinverse as an estimable covariance correlation matrix.
- [ ] **P1:** Replicated parameter designs, convergence with sample size, and threshold sensitivity bound the 65/128 claim.
- [ ] **P1:** Failed ensemble runs use the total-sample denominator; every row records closure, saturation, and bound-contact diagnostics.
- [ ] **P1:** FIM rank is stable to perturbation size, solver tolerance, rank cutoff, and reasonable error correlation; equal-budget results are shown.
- [ ] **P1:** Abstract, title, and Conclusion consistently distinguish mathematical plausibility from biological validation.
- [ ] **P2:** A clean from-scratch command regenerates all tables, figures, manuscript claims, and hashes without reading frozen analytical blocks.
- [ ] **P2:** CI covers formal smoke tests and artifact/package audits.
- [ ] **P2:** S1 provides a data dictionary and exact panel-to-source-file mapping.

**Acceptability threshold:** I would support publication after the P0 items and the principal P1 uncertainty/numerical-diagnostic items are resolved. Empirical fitting is not an absolute prerequisite if the article remains explicitly a hypothesis-generating computational study.
