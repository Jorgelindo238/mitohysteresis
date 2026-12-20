_Comment copy. Use the [reading PDF](02_Manuscript_Reading_Copy.pdf) for equations, figures and typeset tables._

# How energy demand can hide or eliminate mitochondrial hysteresis

Jorgelindo da Veiga Moreira¹,⁎, Laurent Schwartz², Mario Jolicoeur¹

¹ Research Laboratory in Applied Metabolic Engineering, Department of Chemical Engineering, Polytechnique Montréal, Montréal, Québec, Canada

² Assistance Publique–Hôpitaux de Paris, Avenue Victoria, Paris, France

⁎Correspondence to Jorgelindo da Veiga Moreira (jorgelindo.daveiga@polymtl.ca).

## Abstract

Two mitochondria can recover to the same protonmotive force after different exposures. Does convergence imply that they have lost the capacity for hysteresis? We modelled membrane potential and the pH gradient with an assumed reinforcing feedback on proton supply. Increasing ATP-linked proton return first shifted the range supporting two stable responses and then eliminated it. At intermediate load, changing only the recovery input revealed a 3.81 mV separation within an input window 0.028 mV wide. At higher load, only one equilibrium remained at every constant input. Even while bistability persisted, shared fluctuations could drive both histories onto the same branch. At intermediate load, increasing feedback gain from 1.05 to 1.35 raised the drive standard deviation at 50% retention from 0.0645 to 0.6951 mV for five-cycle fluctuations over 500 normalized cycles. The time and noise scales remain uncalibrated in cells. Slow relaxation also produced transient loops that vanished as stimulation slowed. Macrophage respiration measurements challenged the required feedback under fixed drive and proton yield. These results distinguish loss of bistability from failure to reveal or retain distinct responses.

Keywords: mitochondrial bioenergetics, protonmotive force, membrane potential, pH gradient, hysteresis, bistability

## Introduction

Mitochondria use redox energy to pump protons across the inner membrane [1]. Proton return through ATP synthase couples this gradient to ATP production [2]. The protonmotive force Δp combines an electrical component ΔΨm and a chemical component ZTΔpH. Their proportions can change while the total remains nearly constant [3,4].

After a perturbation, two mitochondria can reach the same Δp with different contributions from membrane charging [5] and proton buffering. If the components relax at different rates, their total forces can diverge again. This transient effect complicates the search for persistent differences.

Cell-cycle progression changes mitochondrial demand. Hyperfusion near G1/S accompanies increased ΔΨm and ATP output [6]. Cyclin B1–Cdk1 stimulates complex I respiration [7], Aurora kinase A (AURKA) interacts with ATP synthase [8] and Drp1 phosphorylation promotes fission [9]. Reports range from transient mitotic depolarization [10] and heterogeneous ΔΨm in cancer cells [11] to increased oxidative capacity in G1 [12]. These findings motivate the illustrative schedule in Fig. 1. Earlier work proposed coupled redox oscillators [13] and measured cell-cycle variation in intracellular pH and redox metabolites [14]. Whether cytosolic pH coordinates metabolism [15] is distinct from whether the mitochondrial proton gradient retains a history of prior stress.

Figure 1. Illustrative phase-associated mitochondrial morphology used to contextualize the nominal computational schedule. The schematic summarizes one experimentally motivated fusion–fission sequence across G1, G1/S, S/G2, and M, motivated by G1/S hyperfusion [6] and mitotic Drp1-mediated fission and M-phase depolarization [9,10]. It is a qualitative, system-dependent hypothesis rather than a quantitative or universal phase program. Morphology remains outside the electrochemical state vector, and no morphology-to-respiration transfer function is assumed.

Mitochondrial bioenergetic state also feeds back on cell-cycle progression and organelle quality control. In budding yeast, reduced ΔΨm delayed G1/S progression and potential restoration rescued timing, supporting a retrograde bioenergetic signal [16]. In mammalian cells, selective fission and fusion segregate depolarized mitochondria for autophagic removal when recovery fails [17,18].

Partial depolarization elicited transient PINK1 pulses and repeated stronger exposures drove Parkin accumulation [19]. Desmaison and Bertolin [20] ask how to distinguish functional subclasses from transient states. Could recent exposure alone place one mitochondrion in different energetic states at the same phase?

We distinguish two reasons why different histories can lead to the same outcome. Hysteresis may be inaccessible because the recovery protocol misses the range in which two stable responses coexist. Alternatively, increased load may eliminate that range entirely. We define persistent hysteresis by coexistence over an interval and a loop of nonzero area in the limit of slow stimulation.

Mitochondrial oscillations, pore hysteresis and bistable succinate oxidation [21–23] motivate testing this distinction at the level of the proton gradient.

The relevant measurements require care. Electrical probes are sensitive to loading, quenching and plasma membrane potential [2,24]. Estimating ΔpH requires a reference on the opposite side of the inner membrane [4,25,26]. Individual cristae can support different potentials [27,28], and ATP demand can reorganize mitochondrial subpopulations [29]. A bulk average may obscure a persistent difference within an organelle.

Detailed models resolve transport and redox reactions [30]. We model proton supply and return with two variables and compare their dynamics with a relay under cell-cycle forcing.

## Results

### The same recovery outcome can conceal bistability or reflect its loss

Membrane potential and the chemical contribution of the pH gradient relax at different rates. Their sum, Δp, feeds back on proton supply with gain β. Load D controls ATP-linked proton return.

At β = 1.05, two trajectories started together and received identical pulses in opposite orders. At D = 0.65 their protonmotive forces remained 6.23 mV apart after recovery at zero drive. At both higher loads the gap was below 0.001 mV (Table 1).

We repeated recovery from each release state, changing only the common drive. At D = 0.75 an equivalent drive of 5.283 mV revealed a 3.81 mV gap. Moving it by 0.020 mV either way closed the gap. The bistable interval was only 0.028 mV wide, down from 0.118 mV at D = 0.65. At D = 0.85 the adjusted gap remained below 0.001 mV.

At intermediate load two folds still enclosed a region with two attractors and a saddle (Fig. 2a). At D = 0.75 the limiting loop area was 0.1045 mV² for a sweep spanning both folds. At the fixed midpoint drive for this load, changing D by 0.001 in either direction moved the drive outside the bistable interval (Supplementary Table S4 and accompanying analysis). The folds merged at D ≈ 0.8133. Above this load, every constant drive had one attracting equilibrium. We chose the source strength to centre the reference interval at zero drive.

Table 1. Recovery after opposite pulse orders at three loads.

| Load D | Adjusted drive (mV) | Δp gap at zero drive (mV) | Δp gap after adjustment (mV) | Interpretation |
| --- | --- | --- | --- | --- |
| 0.65 | 0.000 | 6.228 | 6.228 | Bistability accessible |
| 0.75 | 5.283 | <0.001 | 3.807 | Bistability hidden at zero drive |
| 0.85 | 10.566 | <0.001 | <0.001 | Bistability lost |

Gaps are absolute differences after 5,000 cycles. Each row compares separate holds from the same pair of release states. The adjusted drive u₀ centres the recovery test on the equilibrium curve. The stability analysis determines whether bistability exists.

Figure 2. Increasing load narrows and then removes the range of bistability. a Equilibrium Δp versus equivalent drive relative to the centre at each load, at β = 1.05. Solid and dotted segments denote attracting states and saddles. b Absolute Δp difference after two input orders from one initial state. c Absolute integral of Δp against drive over a triangular sweep. Panels b and c use D = 0.65. d Signed differences from an unperturbed trajectory after transient redistribution at β = 0. Opposite electrical and chemical differences initially cancel. All panels show simulations. Time is normalized to a cycle.

At fixed load, shifting the feedback centre moved both folds outside the sweep. Translating the input range by −26.99 mV revealed a 16.98 mV gap at β = 1.35 (Supplementary Fig. S9).

### Preparation and drive fluctuations limit access to stable responses

At β = 1.35, the critical load rose to 1.793. At D = 0.75, the bistable interval widened to 1.745 mV, yet the original pulses led both histories to the lower equilibrium even with recovery at the midpoint. Shifting both preparation and recovery revealed a 15.91 mV gap (Supplementary Fig. S10).

To isolate retention from preparation, we started the two arms on opposite stable branches and applied the same random fluctuations to the drive alone. At D = 0.75 and β = 1.05, all 256 pairs recovered to different branches after 500 cycles of half-cycle fluctuations with a standard deviation of 0.1 mV. Only 15 did so for five-cycle blocks. At β = 1.35, all 256 pairs recovered separately in both tests. With five-cycle blocks, none recovered separately at 0.3 mV for β = 1.05 or at 1 mV for β = 1.35.

We estimated the drive standard deviation at which half the pairs recovered separately (σ₅₀). At D = 0.75 with five-cycle blocks over 500 cycles, σ₅₀ rose from 0.0645 mV (95% bootstrap interval 0.0619–0.0665) at β = 1.05 to 0.2851 mV (0.2793–0.2907) at β = 1.15 and 0.6951 mV (0.6847–0.7056) at β = 1.35 (Supplementary Fig. S11 and Supplementary Table S8). At β = 1.05, lowering D to 0.65 raised σ₅₀ to 0.1379 mV. At D = 0.85 this gain supported only one equilibrium, so σ₅₀ was undefined. Within each bistable setting, longer blocks and longer exposure both lowered σ₅₀.

Stronger feedback also preserved the initial branch ordering against fluctuations applied directly to the voltage or pH equation (Supplementary Fig. S12 and Supplementary Table S10). At β = 1.15, the initial ordering score fell to 0.5 at a shared perturbation SD of 0.362 mV per cycle for voltage and 0.154 mV per cycle for pH, measured as contributions to the rate of change of Δp. Under independent pH fluctuations at the largest amplitude tested for this gain, 270 of 512 pairs ended on different branches, but 139 of these pairs had exchanged positions. Separation alone then conveyed little about the original ordering.

### Slow relaxation produces a loop that shrinks towards zero

At the critical gain β = 1 and reference load, the gap fell from 2.03 to 0.063 mV between 100 and 100,000 cycles (Fig. 2b). As sweep duration increased from 10 to 10⁶ cycles per leg, loop area fell from 172.89 to 0.019 mV² (Fig. 2c).

At β = 1.35 the gap approached 16.98 mV. The slowest sweep gave 33.43 mV², close to the limiting area of 33.32 mV². Across three blocks of six challenges, lowering β to 0.90 and restoring it to 1.35 removed and restored the gap without resetting the state.

At β = 1.05 and 1.35, five cycles per exposure separated trajectories starting together on either attracting branch, on the saddle or ±1 mV from the centre. Among the five initial conditions tested, only the saddle gave persistent separation with 0.1 cycle per exposure. Switching within one mitosis therefore remains unresolved.

### A common pulse can erase a past difference while preserving bistability

Starting from either shared stable equilibrium at β = 1.05, we separated the trajectories by reversing pulse order. Raising D from 0.65 to 0.75 for half a cycle preserved the 6.23 mV gap after recovery. A full cycle selected the lower equilibrium for both trajectories. Lowering D to 0.55 for one cycle selected the upper one. Repeating the original pulses in opposite orders restored the gap (Supplementary Table S5).

Two controls limited this effect. Compensating the shift in drive during the one-cycle pulse preserved the gap. At stronger feedback (β = 1.35), the same uncompensated pulse at D = 0.75 preserved a 16.98 mV gap. Here erasure means convergence after recovery. The two trajectories still differed at pulse release.

### Equal protonmotive force does not establish equal recovery

Redistributing proton supply for one cycle produced differences of +2.41 mV in ΔΨm and −0.0393 units in ΔpH at matched Δp (Fig. 2d). The total difference reached −0.354 mV after 1.95 cycles before decaying. This transient required no positive feedback.

### A relay can distinguish histories even when both coordinates match

In the two-coordinate model, matching ΔΨm and ΔpH fixes the complete state and therefore the subsequent trajectory under common inputs. A hidden relaxing command can produce transient divergence after both coordinates match (Supplementary Fig. S1). We also tested a relay that retains a binary pump command q between 155 and 190 mV (Fig. 3). The critical load in Table 1 applies only to the two-coordinate model.

Figure 3. Relay benchmark under cell-cycle forcing. The phase schedule prescribes the source gain and ATP-linked load. A fall to 155 mV activates the regulated source and a rise to 190 mV deactivates it. Within that interval the last crossing determines q. A residual fraction of 0.05 remains when q = 0. Both components contribute to the total Δp sensed by the relay. The capacitor represents charge separation and the chemical balance represents buffering and redistribution. The continuous model in Fig. 2 uses neither q nor the two thresholds.

### Cell-cycle forcing produced a recurring relay response

The event-resolved fixed-phase solution was bounded and recurrent (Fig. 4). Mean ΔΨm was 134.64 mV, spanning 118.82–150.50 mV. Mean ΔpH was 0.615, spanning 0.588–0.642. Their combination produced a mean Δp of 172.49 mV and a 155.00–190.00 mV range. The relay switched twice and occupied q=1 for 34.9% of the normalized cycle. Tracking the gradients separately revealed changes in their relative contributions to Δp.

The phase-specific means of Δp were 177.51 mV in G1, 186.13 mV in G1/S, 171.25 mV in S/G2 and 158.47 mV in M (Fig. 5a–d). The regulated component remained off throughout S/G2. Pumping persisted through the residual source.

Figure 4. Prescribed inputs and event-resolved recurring electrochemical response. a Normalized ETC-source-gain sc and ATP-linked proton-return-load Dc inputs. b ΔΨm and matrix-minus-intermembrane-space ΔpH displayed on independent axes. Visual proximity does not imply numerical equivalence. c Derived Δp, lower and upper thresholds, and root-localized directed switching events. d Latent relay command q and normalized jpump, including the fixed b0=0.05 term when q=0. Shaded bands delimit the imposed G1, G1/S, S/G2, and M intervals.

Figure 5. Phase-resolved outputs, perturbation responses, and period-2 subharmonic locking. a–c Within-phase means (symbols) and minimum-to-maximum ranges (whiskers) for ΔΨm, ΔpH, and derived Δp under the nominal schedule. d Within-phase q=1 occupancy fraction (bars, left axis) and mean jpump (points, right axis). Residual b0=0.05 keeps jpump nonzero when q=0. e Switch count per cycle, relay-on duty and mean Δp across five perturbation scenarios. f Period-2 orbit at 60% of the nominal ETC source (1:2 subharmonic locking, 1.0 switch/cycle, 68.0% duty, mean Δp=176.28 mV, mean jpump=0.1345), alternating an unswitched charging cycle with a two-switch discharging cycle.

With constant inputs the reference relay oscillated with a period of 1.09 cycle units. With phase-dependent forcing, the nominal upper and lower crossings occurred at phases 0.263 and 0.914. Altering the phase sequence changed their assignments. Reducing source capacity to 60% produced an alternating two-cycle response (Fig. 5). At 30%, Δp remained below the upper switching threshold with the command engaged.

A seeded seven-parameter screen gave 69 two-switch period-one responses among 128 bounded simulations. Thirteen closed after two to four cycles. The remaining 46 did not meet the short-period criteria within the observation window. These counts describe the sampled parameter sets.

With identical phase, forcing, ΔΨm = 135 mV and ΔpH = 0.6095, assigning opposite admissible commands produced a maximum sampled Δp gap of 34.0 mV at phase 0.8625 (Fig. 6b). The maximum fell to 1.29 mV during cycle 6. This control tests sensitivity to the initial command. It leaves open whether distinct histories can produce opposite commands from a common start.

Central differentiation of the fixed-phase return map and independent variational propagation with saltation matrices gave multipliers of 0.561680 and 0.849609 [31]. The Jacobians differed by 1.34 × 10⁻⁹ in infinity norm. Three finite-difference scales gave consistent results. Both multipliers support local stability while the transverse two-event sequence persists. The imposed clock is excluded from this map. Other event sequences and attractors remain possible.

### Synthetic data constrain the relay under specified observations

With independent noise of 2 mV in ΔΨm and 0.02 in ΔpH, all ten fits reached the noise floor (median weighted mean squared residual 0.891, range 0.826–1.097). Median absolute relative errors were 3.59% and 5.92% for the storage times, 11.48% and 3.98% for leak and ATP conductances, 14.60% for source gain and 0.30% and 0.27% for the two thresholds (Fig. 6e). The correlation between conductances limits inference [32,33]. Conditional recovery does not establish structural identifiability from partial observations.

We fitted the relay, an instantaneous sigmoid and a relaxing single-threshold controller to 128 synthetic observations using the same five adjustable plant parameters. Each fit began independently of the generating values.

In a separate blind comparison each generating controller ranked first on its own held-out synthetic example (Fig. 6c,d,f). This comparison uses one example per family and assumes a closed set of candidate laws.

Figure 6. Transient relay history dependence, blind broad-start model discrimination, and parameter recovery. a Quasistatic Δp sweep showing distinct activation (pon=155 mV) and deactivation (poff=190 mV) thresholds. b Matched-state simulations initialized inside the hysteresis band (ΔΨm=135 mV, ΔpH=0.6095) with opposite admissible commands q(0)=0 or 1 reach a 34.0 mV maximum sampled Δp separation at cycle phase 0.8625 after one switch in each trajectory. The gap falls below 2 mV by cycle 6. c,d Blind broad-start refitted controller predictions for ΔΨm and ΔpH. The baseline spans t = 1 to 2 cycles and the held-out triangular source ramp spans t = 2 to 5 cycles (points carry 2 mV and 0.02 pH synthetic noise). e Ten-replicate blind parameter recovery achieving 10/10 Gaussian noise-floor convergence (wMSR 0.826–1.097) and per-parameter absolute relative errors. f Symmetric 3×3 blind cross-recovery confusion matrix (held-out ΔNLL relative to row winner. One synthetic example per generating family, three diagonal wins).

### Reversible controllers reproduced both short-pulse signatures

We initialized all arms at the electrochemical coordinates of Fig. 6b with q = 1. Reversing two input blocks preserved integrated loads and pump multipliers. At phase 0.75 the relay trajectories reached ΔΨm = 137.988 mV and ΔpH = 0.615369 with opposite commands. At phase 0.80 their Δp values differed by 6.17 mV. We selected the inputs for the relay match. Relaxation and smooth bistability already differed between arms by −20.86 and −19.84 mV at phase 0.75 (Supplementary Fig. S1). In a separate protocol selected to match both coordinates at phase 0.80, the relaxing commands still differed by 0.00590. With identical constant inputs, the absolute Δp gap reached 0.0884 mV after 0.20 cycle and fell below 10⁻⁶ mV after 40 cycles. Transient divergence alone cannot identify a relay.

An ideal clamp imposed matched coordinates at release for every controller. This simulation assumes both gradients can be fixed independently. Its feasibility in intact mitochondria remains unknown. We measured the low-minus-high Δp recovery gap after one pulse (G₁) or six pulses of equal cumulative duration (G₆). The relay yielded 7.136 mV for both. Smooth bistability yielded 7.119 and 0.00048 mV. After high exposure, q was 0.301 or 0.720 at the last pulse end and 0.001 or 0.999 at release. Matching the static folds to the relay thresholds preserved the contrast. Simple relaxation gave 0.335 and 0.260 mV (Supplementary Fig. S2 and Supplementary Table S2).

The difference G₁ − G₆ exceeded 5 mV for 22 of 64 bistable time constants at the reference duration and for all 64 at one or more of five durations. With one noisy pair per condition, 54.1% of relay tests also exceeded this exploratory cutoff. Averaging eight pairs reduced the fraction to 0.67% (Supplementary Fig. S3). Supplementary Table S1 reports a separate test of template assignment under local parameter variation.

Fast bistability (τ = 0.004 cycle) resembled the relay and slow bistability (τ = 0.5 cycle) resembled relaxation. We therefore tested whether reversible kinetics could reproduce the apparent switching signatures. A rapid response with slow return gave 6.985 mV after either pattern. Filtering the input before the same response gave 6.987 and less than 0.001 mV. Both controllers have a unique equilibrium at each fixed Δp.

### Long holds and slow sweeps distinguished persistent branches

With each exposure pattern fixed, extending the common hold from 0.4 to 100 cycles reduced G₁ from 6.987 to 0.048 mV for the filtered controller. The relay retained 7.136 mV and smooth bistability approached 7.120 mV (Supplementary Fig. S4). These long holds probe a mathematical limit.

We next swept Δp up and down. Increasing each ramp from 1 to 10,000 cycles reduced the area between the command branches from 48.48 to 0.13 mV for filtered relaxation. Its limiting area is zero. The relay area remained 35 mV. The bistable area approached a calculated limit of 20.40 mV, or 34.84 mV with matched folds. Thus a large loop during a rapid sweep can arise from reversible kinetics.

The relay response also depended on how the pump was represented. Period-one switching persisted at residual source fractions of 0, 0.025 and 0.05 and failed at 0.075 and 0.10. Nonlinear leak [34] and saturating ATP return had smaller effects near the nominal orbit. As a separate positive control, we imposed a slow variable with two basins (Supplementary Fig. S6). Its recovery depended on the duration of a second exposure by construction.

### Periodic load can bring different histories onto the same response

We applied the same repeating load schedule to both histories in the two-coordinate model, with the drive held constant (Supplementary Fig. S7). At β = 1.35 the histories approached two locally attracting periodic responses, separated by 15.87 mV at the end of cycle 160. Halving the load in early M in every cycle brought both trajectories to 182.50 mV at the same phase. The gap was still 13.51 mV after ten cycles but fell below 0.001 mV by cycle 80. Restoring nominal load alone left both trajectories on the upper response. Reapplying the two pulse orders from a common state recovered the original separation. The two histories had converged without a permanent loss of the capacity to distinguish new exposures.

At β = 0.90 and 1.05 the two histories converged under either schedule. These trajectory tests establish accessibility from the chosen histories. The constant-input convergence proof does not extend directly to arbitrary periodic forcing.

### Mitotic polarization depended on threshold width in the relay benchmark

We halved the imposed ATP demand during early M and restored it for late M (Fig. 7a). At a threshold width of 35 mV, the ratio of mean ATP-linked proton return in early M to that in late S/G2 fell from 1.092 under nominal demand to 0.550 under reduced demand (Fig. 7b).

The first-cycle ΔΨm contrast at 35 mV changed from −4.67 to −3.66 mV. At 25 mV it was positive under both schedules (Fig. 7c). Halving or increasing the early M source by 50% preserved all six signs (Supplementary Table S7).

In a separate test with opposite initial pump commands, the maximum Δp gap at 35 mV fell from 34.03 to 33.21 mV under reduced demand (Fig. 7d). Across the six simulations of paired trajectories, doubling the sampling resolution and halving the maximum integration step changed the peak gaps by less than 0.002 mV.

Across cycles 21–40, early M polarization exceeded late S/G2 in 10, 0 and 7 cycles under nominal demand at widths of 25, 35 and 45 mV, respectively, and in 10, 3 and 8 under reduced demand (Supplementary Fig. S5 and Supplementary Table S3). At 35 mV the recurrent mean remained negative under both schedules (−4.67 and −2.17 mV). At 45 mV the nominal period exceeded the 40-cycle window.

Figure 7. Sensitivity to a transient reduction in mitotic demand. a Demand remained at 0.82 throughout M in the nominal simulation. In the alternative schedule it fell to 0.41 in early M and returned to 0.82 in late M. b,c First-cycle ratio of mean ATP-linked proton return (b) and difference in mean ΔΨm (c) comparing early M with late S/G2. All runs in b and c began at phase zero of the nominal 35 mV orbit. The first cycles at 25 and 45 mV therefore include transients. d Maximum sampled absolute Δp difference over one cycle between trajectories starting at the same ΔΨm and ΔpH with opposite pump commands. Symbols denote deterministic simulations. Supplementary Fig. S5 compares both schedules over 40 consecutive cycles.

The periodic tests assess responses to repeated forcing. The distinction in Table 1 concerns recovery at constant drive.

## Discussion

A recovery experiment can miss bistability in two ways. The hold may fall outside a narrow interval, or the preparation may leave both histories on the same branch. Longer fluctuations can erase an established difference even if the unperturbed law retains two attractors. The estimated σ₅₀ describes an exposure protocol. It measures neither a bifurcation nor the intrinsic noise of a mitochondrion. The greater sensitivity to pH forcing at matched rates depends on the unequal response times and the choice of units. It does not establish a dominant source of cellular noise. Only the equilibrium analysis established loss of bistability. The time scales and drive resolution needed in cells remain unknown.

This distinction matters for mitochondrial subclasses. Desmaison and Bertolin [20] emphasize reproducible traits, persistence and specialization. Ryu et al. [29] distinguished mitochondria enriched in ATP synthase from those containing pyrroline-5-carboxylate synthase filaments. Testing recovery within each group could separate effects of specialization from those of recent exposure.

Kang et al. [35] reported early mitotic hyperpolarization in L1210 cells and inferred ATP synthesis near half the G2 rate. At the nominal width of 35 mV our relay did not reproduce this hyperpolarization. Reduced demand was imposed, so lower ATP-linked return offers little independent evidence about synthesis.

Higher oligomycin-resistant respiration [35] could reflect a change in leak or supply. Gradient partition can also vary [3,4]. A reported 20–30 mV electrical contrast in prostate cell mitochondria depended on confluence [36].

The continuous model fixes the electrical fraction at equilibrium. Subcellular heterogeneity [27–29], SLC25A13-dependent ATP organization [37] and the dependence of prohibitin effects on MRS2 [38] remain unresolved.

Organelle fate provides a separate readout. Prohibitin 1 supports Nix-dependent mitophagy in intestinal epithelium [39], and perturbing the AURKA–PHB2 interaction affects mitophagy in breast cancer cells [40]. Measuring clearance and energetic recovery in the same lineage could establish whether history contributes information beyond the initial depth of depolarization [19].

The closed comparison in Fig. 6 and selection over five pulse durations are exploratory. Conductance correlations [32,33] and changes in multiple fluxes under osmotic [41] or metabolic stress [42,43] limit inference. Carbon flux models [44] could help separate supply and return.

Voltage calibration requires corrections for plasma membrane potential, binding, probe redistribution, mitochondrial mass and quenching [2,24,45]. ΔpH requires calibrated reporters on both sides of the membrane [4,25,26]. Converting corrected oxygen consumption [46] to proton supply requires an experiment-specific yield [2,47,48].

Placental tomography resolved distinct crista architectures across differentiation [49]. DeepCristae [50] and spatially resolved AURKA biosensors [51] could help relate structural and functional traits to recovery.

Assign phase independently [52] and counterbalance exposures within organelle lineages [17,18]. Censor unresolved fusion or fission events. Test whether markers predict recovery after accounting for phase, exposure and clustering within cells. Specialization [20] could coexist with switching within each subclass.

Tkatch et al. [53] reported similar depolarization after continuous and interrupted illumination. Bowling et al. [19] observed interval-dependent clearance or aggregation after CCCP pulses with different cumulative exposures. Both observations motivate measuring the delivered Δp waveform.

Switching may require uninterrupted stimulation [54]. Rat brain mitochondria retained lower oxidant production after electrical recovery [55]. Calcium and EGTA additions induced depolarization and recovery [22] without defining Δp thresholds.

In HeLa cells, electrical recovery sometimes lagged behind matrix pH flashes [56]. During succinate oxidation the electrical contribution rose from 141 to 181 mV with nigericin [57]. These observations motivate resolving both components.

Respiratory endpoints [58] constrain flux levels. Feedback estimation requires a slope at fixed drive.

Tottori and Kobayashi [59,60] describe transitions between memoryless and memory-based strategies under resource constraints. Restricted inputs can make the same mitochondrial model appear memoryless by limiting access to one branch. This analogy does not establish a change in cellular strategy.

In yeast, HAP4 overexpression increased respiration, approximately halved growth lag and weakened its dependence on prior glucose exposure. Respiratory impairment strengthened that dependence [61].

Switching between recovery and arrest [62] can attenuate population differences (Supplementary Information, “Switching within yeast lineages”). In a preprint, Nanda and Murray [63] reported history-dependent recovery after 18 h at a common chloramphenicol concentration. Protein import could reinforce respiratory capacity over time. Its effective gain and timing remain unknown.

In HeLa cells, histamine priming of mitochondrial ATP production persisted for 30 min, declined after an hour and was abolished by oligomycin pretreatment [64]. One delayed difference cannot establish bistability.

In oligomycin-treated macrophages [65], higher respiration at lower Δp requires β below about 0.79 for the selected pair at the original centre, assuming fixed drive and proton yield. Nominal bistability requires β > 1. Allowing reading errors across all eight steps still excluded a full loop within the tested input range (Supplementary Table S6 and Supplementary Information, “Sensitivity of the respiratory directions”). At equilibrium the model fixes ΔΨm/Δp at 0.78, outside the range of 0.818–0.910 reconstructed from the macrophage data. The full steady-state model therefore failed this comparison. The sequential doses may not have reached equilibrium, and the inferred chemical contribution depended on turnover. Phosphate [66] and respiratory inhibition [67] can change supply. The respiratory comparison provides a conditional test of the source law and cannot identify β in cells.

Both slow relaxation and persistent hysteresis approximated the yeast recovery contrast [63] near 0.5 mM (Supplementary Figs. S8–S9). We chose this dose after inspection and aligned the bistable interval with it. At 125 µM, the reconstructed contrast was −6.34 percentage points, whereas the transient and bistable simulations gave +24.87 and zero, respectively. Neither comparison explained the full dose response. Recovery fractions do not measure Δp, and the mapping from dose to drive lacks independent calibration.

Experiments should vary both preparation and recovery, track both gradients and extend the holds. Where separation persists, progressively slower sweeps can test for a residual loop. A negative result remains limited by the accessible inputs and measurement precision.

## Methods

### State variables and scope

The primary model uses two states. We express membrane potential as a positive magnitude and define ΔpH as matrix pH minus intermembrane-space pH. Time is measured in normalized cycle units. No model coefficient was fitted to a biological time course. Supplementary Table S9 identifies the shared observables and the parameters of the relay benchmark. Only the comparisons in Figs. 3–7 and Supplementary Information introduce additional state variables.

At T=310 K, the Nernst voltage per pH unit and the reported outputs were

_Equation in the reading PDF._

The states are not raw fluorescence signals. Quantitative use requires in situ probe calibration, explicit background and mass corrections, and paired compartment-specific pH measurements. Cytosolic pH is an acceptable proxy for intermembrane-space pH only after protocol-specific validation. Δp is derived from the two calibrated channels and is not a third independent measurement.

### Continuous two-coordinate model

Write x = ΔΨm, y = ZΔpH and p = x + y, with Z rounded to 61.5 mV per pH unit. The source allocation f is 0.78. The time constants τₓ and τᵧ are 2 and 5.4 cycles. A linear return coefficient g = 0.22 + 0.82D combines leak and the imposed ATP-linked load D. The equations in mV are

τₓ dx/dt = f J(p) − g x,          τᵧ dy/dt = (1 − f) J(p) − g y.

J(p) = A(1 − p/V) + K {u + βw tanh[(p − c)/w]}.

Here c = 172.5 mV, V = 240 mV, w = 8 mV and u is a drive expressed in equivalent mV. At D₀ = 0.65, g₀ = 0.753. We set A = g₀c/(1 − c/V) = 461.84 mV and K = g₀ + A/V = 2.67733. These constants remain fixed when D changes. The saturating term is a phenomenological hypothesis for reinforcement in the net balance. Its scale w and dimensionless gain β are illustrative. We do not identify a molecular origin for the feedback. We checked positive components, positive supply and p below V for simulated trajectories.

### Convergence and the fold condition

For constant inputs and 0 < f < 1, the equations describe gradient descent with a positive diagonal mobility. Define the potential

Φ = (g/2) [x²/f + y²/(1 − f)] − ∫₀ᵖ J(s) ds.

Its time derivative is −τₓ(dx/dt)²/f − τᵧ(dy/dt)²/(1 − f). The potential grows quadratically at large state magnitude. Every bounded trajectory therefore approaches the stationary set, and the isolated equilibria imply convergence to one point. This proof concerns the mathematical continuation of the law. Its physiological interpretation is restricted to the positive operating range. Sustained oscillations under constant inputs would falsify this description.

Equilibria have x = fp and y = (1 − f)p. Define H = 1 + (g − g₀)/K and the centre u₀ = (g − g₀)c/K. The equilibrium curve is

u − u₀ = H (p − c) − βw tanh[(p − c)/w].

For β ≤ H this curve is strictly increasing, including the isolated horizontal tangent at equality. At equality and u = u₀ the leading restoring term is cubic. For β > H the folds lie at p = c ± w arcosh √(β/H). The determinant of the Hessian of Φ has the sign of g − J′(p). The positive-slope branches are minima and the negative-slope branch is a saddle. The two folds meet at β = H and u = u₀. Holding β fixed gives the critical D = D₀ + K(β − 1)/0.82. Changing the time constants or allocation changes the transients while leaving this criterion intact.

### Testing accessibility independently of preparation

Both arms began at (fc, (1 − f)c) and received −8 and +8 mV for five cycles each in opposite orders. For Table 1 we kept these pulses fixed, copied each release state and independently applied a common drive of 0, u₀ or u₀ ± 0.020 mV for 5,000 cycles. No hold followed another hold. We checked both final coordinates against the equilibrium roots and repeated every case with LSODA and Radau. Differences between solvers were below 10⁻⁶ mV. In a separate control (Supplementary Table S4), we translated the entire sequence including the hold by u₀ and repeated the tests with (f, τᵧ) = (0.70, 1.998) and (0.90, 10.8).

At D₀ we compared holds up to 10⁵ cycles. For the initial-state tests we preserved f at each offset, varied the duration of each exposure from 0.1 to 1 or 5 cycles and held both arms for 2,000 cycles. In the 18 repeated challenges, one trajectory continued after 40 cycles at zero drive while diagnostic copies were held for 1,000 cycles. For Fig. 2d we solved for a drive of −3.02028 mV during redistribution and held the control at its initial equilibrium.

We computed the absolute value of the signed loop integral |∮(p − c) du| over the third recorded triangular sweep between −8 and +8 mV. The initial hold was 1,000 cycles at −8 mV. Eight additional sweeps preceded recording for the shortest ramp. Maximum final state mismatch across recorded third sweeps was below 3 × 10⁻⁸ mV. The limiting area integrates the separation of the two attracting branches between the folds. We used LSODA with relative and absolute tolerances of 2 × 10⁻¹¹ and 2 × 10⁻¹² for holds and 2 × 10⁻¹⁰ and 2 × 10⁻¹² for sweeps. Radau independently checked holds, redistribution, load challenges and selected sweeps.

### Drive fluctuations and readout uncertainty

We mapped 101 gains from 0.90 to 1.40 and 101 loads from 0.50 to 1.00. We tested six gain–load combinations with precomputed Gaussian drive perturbations shared by two histories. Independent draws lasted 0.5 or 5 cycles. Each condition used 256 paired realizations. We recorded midpoint crossings and scored final separation after restoring quiet conditions. Independent endpoint noise tested measurement error separately. Supplementary Fig. S10 and its accompanying text specify the preparation, controls and time-step checks.

For σ₅₀ we tested three gains (1.05, 1.15, 1.35), three loads (0.65, 0.75, 0.85), three block durations (0.5, 2, 5 cycles) and two exposure durations (100, 500 cycles). We excluded the monostable gain–load combination. Starting at opposite equilibria, we perturbed the shared midpoint drive and classified the final branch of each trajectory after restoring that drive. We separately tested whether either trajectory crossed the midpoint at a sampled block boundary. We interpolated the first downward 50% crossing across 24 amplitudes using 512 paired histories per condition. We resampled whole noise sequences and tested the estimates with 256 new pairs (Supplementary Table S8).

To test where fluctuations enter, we repeated the 500-cycle comparison at D = 0.75 with five-cycle blocks. Gaussian offsets entered the drive, dΔΨm/dt or dΔpH/dt. We matched their instantaneous contributions to dΔp/dt, converting pH units to mV. Both arms received either the same draws or independent draws. We scored each recovered pair as +1 for the original branch order, −1 for reversed order and 0 for a common branch. We interpolated the amplitude at which the mean score R first fell to 0.5. This score equals the separated fraction in the absence of reversals (Supplementary Table S10).

For the transient load test, both arms started on the same attracting branch. We repeated the test from the other branch. Opposite pulse orders (±8 mV, five cycles each) preceded a common hold at zero drive. Both arms then received the same load pulse and returned to D₀ before a second order challenge. Holds lasted 2,000 cycles. Supplementary Table S5 gives the controls and numerical checks.

### Relay benchmark under periodic forcing

The modeled ETC source was opposed by ATP-linked and leak returns:

_Equation in the reading PDF._

Writing eΨ=ΔΨm/Δp and eH=ZTΔpH/Δp (clipped to [0,1]), substituting these fractions cancels Δp from the return terms, rendering each fixed-relay continuous subsystem piecewise-affine on the positive sub-reversal branch with exact V0 rescaling gauge invariance. The state balance equations were

_Equation in the reading PDF._

The fast model used the following hysteretic relay rule.

_Equation in the reading PDF._

Thus, for pon<Δp<poff, the same continuous state admits either command according to the preceding trajectory. The nominal schedule divided a normalized cycle into G1, G1/S, S/G2, and M intervals [0,0.25), [0.25,0.40), [0.40,0.80), and [0.80,1]. Within each interval, sc and Dc were linearly interpolated between declared endpoints. These inputs are synthetic forcing scenarios, not universal measurements of cell-cycle phases.

Adaptive DOP853 integration treated forcing boundaries exactly and localized relay crossings by directed terminal root finding. Default tolerances were rtol=10⁻¹⁰ and atol=10⁻¹² (maximum internal step 1/64 cycle). Periodic-point refinement and Fig. 4 used rtol=10⁻¹¹, atol=10⁻¹³, maximum step 1/128 cycle, 4,000 output intervals per cycle, and state scaling (35 mV, 0.055 pH units) for the scaled fixed-point residual. Matched-state trajectories (Fig. 6b) sampled 2,000 intervals per cycle. Perturbation scenarios ran for 32 cycles at 1,200 intervals per cycle, detected closed periodic orbits across candidate periods k∈{1,2,3,4} cycles, and computed cycle averages by trapezoidal quadrature over the full detected periodic orbit with root-localized relay duty. The 128-draw boundedness and closure screen used a seeded 7D Latin-hypercube design (scipy.stats.qmc.LatinHypercube, seed 20260727) integrated for 20 cycles.

For the separate two-coordinate periodic test, we applied only the benchmark demand sequence, keeping u = 0. The load was 0.46 in G1 and 0.72 in G1/S, then rose linearly from 0.64 to 0.74 during S/G2. We used the two M schedules defined below. The initial pair came from the opposite pulse orders at D₀. We propagated 160 cycles without resets using LSODA and DOP853 with relative and absolute tolerances of 2 × 10⁻¹⁰ and 2 × 10⁻¹¹. We estimated local stability by central differences of the one-cycle map at the final phase with steps of 0.01 and 0.001 mV.

### Sensitivity to transient mitotic demand

We compared two synthetic schedules at threshold widths of 25, 35 and 45 mV centered on 172.5 mV. Both schedules followed the same source trajectory and the same demand up to M entry. Nominal demand remained at 0.82 throughout M. For the perturbation, we halved this dimensionless input to 0.41 at phase 0.80 and restored it to 0.82 at phase 0.90. The factor of two was an illustrative sensitivity test. No experimental measurements entered the simulation.

For Fig. 7b,c, all six trajectories began at the phase-zero state of Fig. 4 (ΔΨm = 126.074889 mV, ΔpH = 0.599956805, q = 1). We compared early M [0.80, 0.90) with late S/G2 [0.70, 0.80) using a ratio for mean ATP-linked proton return and a difference for mean ΔΨm. For Fig. 7d we instead used the paired initial conditions of Fig. 6b. We sampled 4,000 equal intervals per cycle, using left endpoints for means and both cycle endpoints for maxima. We repeated the calculations with 8,000 intervals and reduced the maximum integration step from 1/64 to 1/128 cycle.

For Supplementary Fig. S5, both schedules ran for 40 cycles without resetting. We repeated the integrations with relative tolerance 10⁻¹², absolute tolerance 10⁻¹⁴ and maximum step 1/256 cycle. We analysed serial contrasts separately from full recurrent orbits. For the first-cycle sensitivity test, only the early M source changed from 0.12 to 0.06 or 0.18 (Supplementary Table S7).

### Stability, inference, and controller comparison

Local recurrence was assessed on the fixed-phase Poincaré map. Event derivatives used the saltation matrix

_Equation in the reading PDF._

The dominant return-map multiplier was calculated by centered finite differences and verified against continuous variational propagation combined with identity-reset saltation matrices. Exploratory threshold-width response scanning, one-parameter sweeps, 7D Latin-hypercube screening, and local multiscale sensitivity evaluated recurrence, reachability, boundedness, and coefficient confounding. These calculations establish local nominal stability and finite-horizon behavior, not global hybrid stability or structural identifiability.

For synthetic parameter recovery, we generated ten independent realizations of noisy ΔΨm and ΔpH (independent Gaussian noise, standard deviations 2 mV and 0.02 pH units) under four protocols (baseline and pulses of leak, source capacity, and ATP-linked load). Seven parameters were estimated per realization without ground-truth initialization using a blind two-stage optimizer: seeded global differential evolution initialized by Latin-hypercube sampling over broad bounds, followed by derivative-free Nelder–Mead and Powell refinement and exact DOP853 trust-region reflective polishing (noise-floor criterion wMSR<2.0). In controller discrimination, the two-threshold relay was compared with an instantaneous sigmoid and a single-threshold relaxing controller,

_Equation in the reading PDF._

using identical plant equations, solver tolerances, and Gaussian noise across families. Five shared plant parameters and each controller's parameters were fitted blindly (no oracle starts) over broad bounds across five deterministic basins to n=128 calibration observations from two one-cycle transients (leak and source pulses) and scored without refitting on n=128 held-out observations across two protocols (a triangular source ramp and a mixed sequence) by Gaussian NLL and trajectory NRMSE. Structural-choice sensitivity evaluated a 5-cycle baseline and a 4-cycle held-out source ramp. Symmetric 3×3 cross-recovery repeated blind fitting and held-out scoring with synthetic truth generated by each family in turn. Unknown-q(0) scoring evaluated four in-band held-out cases (Δp(0)=172.52 mV, two protocols × q(0)∈{0,1}) under known, misspecified, marginalized, and cycle-0 prefix-selected initial commands.

### Common-start histories and pulse fragmentation

We compared the relay with two continuous controllers using the same balances. With p = Δp in mV, τ dq/dt = σ((172.5 + F(q − 0.5) − p)/k) − q, where σ denotes the logistic function. Relaxation used (F, k, τ) = (0 mV, 6 mV, 0.4 cycle) and smooth bistability used (42 mV, 3 mV, 0.05 cycle). Solving q(1 − q) = k/F at the static folds and setting F = 58.497197 mV aligned them with 155 and 190 mV. These fixed-parameter simulations are separate from the fitted comparisons in Fig. 6.

All primary arms began with ΔΨm = 135 mV, ΔpH = 37.5 mV/ZT (approximately 0.60954 pH units) and q = 1. We reversed two blocks of prescribed ATP load and pump multiplier, (0.180386, 1.867863) and (1.801861, 0.104256), over phases 0.05–0.30 and 0.30–0.55. The nominal programme then resumed without resets. Full-precision inputs selected for a relay match at phase 0.75 are provided in Supplementary Code and Data.

In the separate clamp test, each low or high arm received 140 or 205 mV during active intervals and 172.5 mV otherwise. One 0.060-cycle pulse followed a 0.225-cycle wait. Six 0.010-cycle pulses had five gaps of 0.045 cycle. Both patterns ended at 0.285 cycle. We held both coordinates at their initial values for 0.40 cycle while q evolved, released with source gain 0.6 and load 0.65, and measured Δp after 0.05 cycle. We subtracted the high-arm value from the low-arm value for each pattern.

We multiplied all clamped durations by 0.1, 0.3, 1, 3 and 10, retaining the release delay. The longest clamp lasted 6.85 normalized cycles, a mathematical stress test. We added τ = 0.01, 0.05 and 0.15 to 61 logarithmically spaced values from 0.004 to 0.5 cycle. For each τ and averaging level we simulated 1,000 independent tests with Gaussian endpoint errors of 2 mV and 0.02 pH units per arm, taking the maximum timing contrast across durations after adding noise. The relay used 64 noise batches. Supplementary Information describes selection, numerical checks and failures.

### Reversible controls and slow sweeps

With a = (Δp − 172.5 mV)/(32.5 mV), the direct control used u = a. The filtered control used 0.02 du/dt = a − u with u(0) = 0. Both obeyed dq/dt = (0.5 − q)/T + A(1 − q) − Bq, where A = 500σ[−60(u + 0.75)] and B = 500σ[60(u − 0.75)] per normalized cycle. At fixed Δp, u approaches a and the limiting command is (0.5/T + A)/(1/T + A + B). We chose T = 20 cycles to challenge specificity and varied it from 0.4 to 20. These controls have no biological calibration.

We varied the final midpoint hold alone from 0.04 to 100 cycles. Separate triangular clamps started at q = 1, held Δp at 140 mV for one cycle, then swept linearly to 205 mV and back. Each leg took 1 to 10,000 cycles. We integrated the ascending minus descending command over Δp. This area has units of mV because q is dimensionless. Supplementary Information derives its quasistatic limit and reports numerical checks.

### Exploratory comparisons with respiratory and recovery data

We compared the sign of a finite difference in J with the direction of mitochondrial oxygen consumption during uncoupling [65]. We fixed the source parameters except for β and profiled a common drive and positive conversion factor at each gain. The Supplementary Information on respiratory responses describes the use of published means and sensitivity to the chosen interval. For yeast [63], we fitted static dose and observation functions to a separate titration, then compared two histories at six common doses (Supplementary Fig. S8). No history contrast entered the fit. We inspected the contrasts before selecting illustrative simulations. All times in these simulations remain in normalized cycles. For the centre test, we replaced c only inside the hyperbolic tangent by h. We kept A, K, load, width, initial conditions and the observation midpoint fixed. We compared all adjacent respiratory means and used both dose mappings from the β = 0.75, U = 8 mV analysis without refitting. The Supplementary Information on feedback centres gives the exclusion intervals, stability checks and slow sweeps. The sensitivity analysis in the Supplementary Information tests all adjacent pairs against bounded errors in both potential and oxygen readings.

### Software and reproducibility

The earlier benchmark used Python 3.14.10 and subsequent analyses used 3.14.11. We used NumPy 2.4.3, SciPy 1.17.1, Matplotlib 3.10.7, Pillow 11.3.0, python-docx 1.2.0 and pytest 9.0.2. OpenAI Codex assisted with literature searches, mathematical analysis, implementation, numerical checks and drafting. Carbon, an AI assistant, contributed to the computational review of continuous feedback.

### Code availability

The Supplementary Code and Data archive contains the model, numerical tables, figure generators and verification scripts. Start with SUPPLEMENTARY_README.txt and revision_srep/README.md. The SHA-256 digest of MANIFEST_SHA256.txt begins with e139b6149903d9a9. The model source and analysis scripts for this version are available at https://github.com/Jorgelindo238/mitohysteresis/tree/f73a459e7c4bf0e8ab87c435b064d75f61453c95.

## Data availability

The Supplementary Code and Data archive includes model outputs, summary values read from published plots [65] and derived yeast summaries [62,63]. The yeast data and notebooks are available at https://doi.org/10.5281/zenodo.22019404. The Supplementary Information documents the reconstruction and its limitations. The recovery-only comparison is provided in revision_srep/access/recovery.csv.

## References

1.  Mitchell, P. Coupling of phosphorylation to electron and hydrogen transfer by a chemi-osmotic type of mechanism. Nature 191, 144–148 (1961). https://doi.org/10.1038/191144a0

2.  Brand, M. D. & Nicholls, D. G. Assessing mitochondrial dysfunction in cells. Biochem. J. 435, 297–312 (2011). https://doi.org/10.1042/BJ20110162

3.  Dzbek, J. & Korzeniewski, B. Control over the contribution of the mitochondrial membrane potential (ΔΨ) and proton gradient (ΔpH) to the protonmotive force (Δp). In silico studies. J. Biol. Chem. 283, 33232–33239 (2008). https://doi.org/10.1074/jbc.M802404200

4.  Santo-Domingo, J. & Demaurex, N. Perspectives on: SGP symposium on mitochondrial physiology and medicine: the renaissance of mitochondrial pH. J. Gen. Physiol. 139, 415–423 (2012). https://doi.org/10.1085/jgp.201110767

5.  Padmaraj, D., Pande, R., Miller, J. H. Jr, Wosik, J. & Zagozdzon-Wosik, W. Mitochondrial membrane studies using impedance spectroscopy with parallel pH monitoring. PLoS One 9, e101793 (2014). https://doi.org/10.1371/journal.pone.0101793

6.  Mitra, K., Wunder, C., Roysam, B., Lin, G. & Lippincott-Schwartz, J. A hyperfused mitochondrial state achieved at G1–S regulates cyclin E buildup and entry into S phase. Proc. Natl. Acad. Sci. U.S.A. 106, 11960–11965 (2009). https://doi.org/10.1073/pnas.0904875106

7.  Wang, Z. et al. Cyclin B1/Cdk1 coordinates mitochondrial respiration for cell-cycle G2/M progression. Dev. Cell 29, 217–232 (2014). https://doi.org/10.1016/j.devcel.2014.03.012

8.  Sharma, R. K., Chafik, A. & Bertolin, G. Aurora kinase A/AURKA functionally interacts with the mitochondrial ATP synthase to regulate energy metabolism and cell death. Cell Death Discov. 9, 203 (2023). https://doi.org/10.1038/s41420-023-01501-2

9.  Taguchi, N., Ishihara, N., Jofuku, A., Oka, T. & Mihara, K. Mitotic phosphorylation of dynamin-related GTPase Drp1 participates in mitochondrial fission. J. Biol. Chem. 282, 11521–11529 (2007). https://doi.org/10.1074/jbc.M607279200

10.  Hirusaki, K., Yokoyama, K., Cho, K. & Ohta, Y. Temporal depolarization of mitochondria during M phase. Sci. Rep. 7, 16044 (2017). https://doi.org/10.1038/s41598-017-15907-3

11.  Rovini, A. et al. Quantitative analysis of mitochondrial membrane potential heterogeneity in unsynchronized and synchronized cancer cells. FASEB J. 35, e21148 (2021). https://doi.org/10.1096/fj.202001693R

12.  Schieke, S. M., McCoy, J. P. Jr & Finkel, T. Coordination of mitochondrial bioenergetics with G1 phase cell cycle progression. Cell Cycle 7, 1782–1787 (2008). https://doi.org/10.4161/cc.7.12.6067

13.  da Veiga Moreira, J. et al. Cell cycle progression is regulated by intertwined redox oscillators. Theor. Biol. Med. Model. 12, 10 (2015). https://doi.org/10.1186/s12976-015-0005-2

14.  Moreira, J. D. et al. The redox status of cancer cells supports mechanisms behind the Warburg effect. Metabolites 6, 33 (2016). https://doi.org/10.3390/metabo6040033

15.  Schwartz, L., Peres, S., Jolicoeur, M. & da Veiga Moreira, J. Cancer and Alzheimer’s disease: intracellular pH scales the metabolic disorders. Biogerontology 21, 683–694 (2020). https://doi.org/10.1007/s10522-020-09888-6

16.  Gorospe, C. M. et al. Mitochondrial membrane potential acts as a retrograde signal to regulate cell cycle progression. Life Sci. Alliance 6, e202302091 (2023). https://doi.org/10.26508/lsa.202302091

17.  Twig, G. et al. Fission and selective fusion govern mitochondrial segregation and elimination by autophagy. EMBO J. 27, 433–446 (2008). https://doi.org/10.1038/sj.emboj.7601963

18.  Kleele, T. et al. Distinct fission signatures predict mitochondrial degradation or biogenesis. Nature 593, 435–439 (2021). https://doi.org/10.1038/s41586-021-03510-6

19.  Bowling, J. L. et al. Temporal integration of mitochondrial stress signals by the PINK1:Parkin pathway. BMC Mol. Cell Biol. 20, 33 (2019). https://doi.org/10.1186/s12860-019-0220-5

20.  Desmaison, P.-J. & Bertolin, G. How mitochondrial heterogeneity fuels a dynamic organelle ecosystem. Commun. Biol. 9, 1248 (2026). https://doi.org/10.1038/s42003-026-11029-7

21.  Aon, M. A., Cortassa, S., Marbán, E. & O'Rourke, B. Synchronized whole cell oscillations in mitochondrial metabolism triggered by a local release of reactive oxygen species in cardiac myocytes. J. Biol. Chem. 278, 44735–44744 (2003). https://doi.org/10.1074/jbc.M302673200

22.  Wacquier, B., Combettes, L. & Dupont, G. Dual dynamics of mitochondrial permeability transition pore opening. Sci. Rep. 10, 3924 (2020). https://doi.org/10.1038/s41598-020-60177-1

23.  Markevich, N. I., Galimova, M. H. & Markevich, L. N. Hysteresis and bistability in the succinate-CoQ reductase activity and reactive oxygen species production in the mitochondrial respiratory complex II. Redox Biol. 37, 101630 (2020). https://doi.org/10.1016/j.redox.2020.101630

24.  Kowaltowski, A. J. & Abdulkader, F. How and when to measure mitochondrial inner membrane potentials. Biophys. J. 123, 4150–4157 (2024). https://doi.org/10.1016/j.bpj.2024.03.011

25.  Abad, M. F. C., Di Benedetto, G., Magalhães, P. J., Filippin, L. & Pozzan, T. Mitochondrial pH monitored by a new engineered green fluorescent protein mutant. J. Biol. Chem. 279, 11521–11529 (2004). https://doi.org/10.1074/jbc.M306766200

26.  Porcelli, A. M. et al. pH difference across the outer mitochondrial membrane measured with a green fluorescent protein mutant. Biochem. Biophys. Res. Commun. 326, 799–804 (2005). https://doi.org/10.1016/j.bbrc.2004.11.105

27.  Wolf, D. M. et al. Individual cristae within the same mitochondrion display different membrane potentials and are functionally independent. EMBO J. 38, e101056 (2019). https://doi.org/10.15252/embj.2018101056

28.  Rieger, B., Arroum, T., Borowski, M.-T., Villalta, J. & Busch, K. B. Mitochondrial F1FO ATP synthase determines the local proton motive force at cristae rims. EMBO Rep. 22, e52727 (2021). https://doi.org/10.15252/embr.202152727

29.  Ryu, K. W. et al. Cellular ATP demand creates metabolically distinct subpopulations of mitochondria. Nature 635, 746–754 (2024). https://doi.org/10.1038/s41586-024-08146-w

30.  Beard, D. A. A biophysical model of the mitochondrial respiratory system and oxidative phosphorylation. PLoS Comput. Biol. 1, e36 (2005). https://doi.org/10.1371/journal.pcbi.0010036

31.  Kong, N. J., Payne, J. J., Zhu, J. & Johnson, A. M. Saltation matrices: the essential tool for linearizing hybrid dynamical systems. Proc. IEEE 112, 585–608 (2024). https://doi.org/10.1109/JPROC.2024.3440211

32.  Raue, A. et al. Structural and practical identifiability analysis of partially observed dynamical models by exploiting the profile likelihood. Bioinformatics 25, 1923–1929 (2009). https://doi.org/10.1093/bioinformatics/btp358

33.  Villaverde, A. F., Barreiro, A. & Papachristodoulou, A. Structural identifiability of dynamic systems biology models. PLoS Comput. Biol. 12, e1005153 (2016). https://doi.org/10.1371/journal.pcbi.1005153

34.  Krishnamoorthy, G. & Hinkle, P. C. Non-ohmic proton conductance of mitochondria and liposomes. Biochemistry 23, 1640–1645 (1984). https://doi.org/10.1021/bi00303a009

35.  Kang, J. H. et al. Monitoring and modeling of lymphocytic leukemia cell bioenergetics reveals decreased ATP synthesis during cell division. Nat. Commun. 11, 4983 (2020). https://doi.org/10.1038/s41467-020-18769-y

36.  Panov, A. & Orynbayeva, Z. Bioenergetic and antiapoptotic properties of mitochondria from cultured human prostate cancer cell lines PC-3, DU145 and LNCaP. PLoS ONE 8, e72078 (2013). https://doi.org/10.1371/journal.pone.0072078

37.  Caron, C., Jolivet, N. Y., Kantar, D., Coyaud, É. & Bertolin, G. Mitochondrial inner membrane partners of Aurora kinase A/AURKA and PHB2 shape organelle metabolic heterogeneity. iScience 29, 118279 (2026). https://doi.org/10.1016/j.isci.2026.118279

38.  Maity, S. et al. Prohibitin controls MRS2-mediated mitochondrial Mg²⁺ uptake to shape bioenergetics. Cell Rep. 45, 117873 (2026). https://doi.org/10.1016/j.celrep.2026.117873

39.  Alula, K. M. et al. Inner mitochondrial membrane protein Prohibitin 1 mediates Nix-induced, Parkin-independent mitophagy. Sci. Rep. 13, 18 (2023). https://doi.org/10.1038/s41598-022-26775-x

40.  Djehal, A. et al. Development of capsaicin-derived prohibitin ligands to modulate the Aurora kinase A/PHB2 interaction and mitophagy in cancer cells. Commun. Biol. 9, 320 (2026). https://doi.org/10.1038/s42003-026-09573-3

41.  da Veiga Moreira, J. et al. Hyperosmolarity triggers the Warburg effect in Chinese hamster ovary cells and reveals a reduced mitochondria horsepower. Metabolites 11, 344 (2021). https://doi.org/10.3390/metabo11060344

42.  Montégut, L., Martínez-Basilio, P. C., da Veiga Moreira, J., Schwartz, L. & Jolicoeur, M. Combining lipoic acid to methylene blue reduces the Warburg effect in CHO cells: from TCA cycle activation to enhancing monoclonal antibody production. PLoS ONE 15, e0231770 (2020). https://doi.org/10.1371/journal.pone.0231770

43.  da Veiga Moreira, J., Schwartz, L. & Jolicoeur, M. Singlet oxygen-induced mitochondrial reset in cancer: a novel approach for ovarian cancer therapy. Metabolites 14, 648 (2024). https://doi.org/10.3390/metabo14120648

44.  da Veiga Moreira, J. et al. Metabolic therapies inhibit tumor growth in vivo and in silico. Sci. Rep. 9, 3153 (2019). https://doi.org/10.1038/s41598-019-39109-1

45.  Gerencser, A. A. et al. Quantitative measurement of mitochondrial membrane potential in cultured cells: calcium-induced de- and hyperpolarization of neuronal mitochondria. J. Physiol. 590, 2845–2871 (2012). https://doi.org/10.1113/jphysiol.2012.228387

46.  Gerencser, A. A. et al. Quantitative microplate-based respirometry with correction for oxygen diffusion. Anal. Chem. 81, 6868–6878 (2009). https://doi.org/10.1021/ac900881z

47.  Mookerjee, S. A., Gerencser, A. A., Nicholls, D. G. & Brand, M. D. Quantifying intracellular rates of glycolytic and oxidative ATP production and consumption using extracellular flux measurements. J. Biol. Chem. 292, 7189–7207 (2017). https://doi.org/10.1074/jbc.M116.774471

48.  Mookerjee, S. A., Gerencser, A. A., Nicholls, D. G. & Brand, M. D. Correction: Quantifying intracellular rates of glycolytic and oxidative ATP production and consumption using extracellular flux measurements. J. Biol. Chem. 293, 12649–12652 (2018). https://doi.org/10.1074/jbc.AAC118.004855

49.  Acharya, S. et al. Electron tomography reveals mitochondrial network and cristae remodelling during cell differentiation in the human placenta. Nat. Commun. 17, 8407 (2026). https://doi.org/10.1038/s41467-026-75408-8

50.  Papereux, S. et al. DeepCristae, a CNN for the restoration of mitochondria cristae in live microscopy images. Commun. Biol. 8, 320 (2025). https://doi.org/10.1038/s42003-025-07684-x

51.  Jolivet, N. Y. et al. Combining FRET and super-resolution microscopy reveals kinase activation and mitochondrial activity at the nanoscale. Adv. Sci. 13, e22243 (2026). https://doi.org/10.1002/advs.202522243

52.  Grant, G. D., Kedziora, K. M., Limas, J. C., Cook, J. G. & Purvis, J. E. Accurate delineation of cell cycle phase transitions in living cells with PIP-FUCCI. Cell Cycle 17, 2496–2516 (2018). https://doi.org/10.1080/15384101.2018.1547001

53.  Tkatch, T. et al. Optogenetic control of mitochondrial metabolism and Ca²⁺ signaling by mitochondria-targeted opsins. Proc. Natl. Acad. Sci. U.S.A. 114, E5167–E5176 (2017). https://doi.org/10.1073/pnas.1703623114

54.  Millat, T. et al. The role of dynamic stimulation pattern in the analysis of bistable intracellular networks. Biosystems 92, 270–281 (2008). https://doi.org/10.1016/j.biosystems.2008.03.007

55.  Selivanov, V. A. et al. Bistability of mitochondrial respiration underlies paradoxical reactive oxygen species generation induced by anoxia. PLoS Comput. Biol. 5, e1000619 (2009). https://doi.org/10.1371/journal.pcbi.1000619

56.  Santo-Domingo, J., Giacomello, M., Poburko, D., Scorrano, L. & Demaurex, N. OPA1 promotes pH flashes that spread between contiguous mitochondria without matrix protein exchange. EMBO J. 32, 1927–1940 (2013). https://doi.org/10.1038/emboj.2013.124

57.  Lambert, A. J. & Brand, M. D. Superoxide production by NADH:ubiquinone oxidoreductase (complex I) depends on the pH gradient across the mitochondrial inner membrane. Biochem. J. 382, 511–517 (2004). https://doi.org/10.1042/BJ20040485

58.  Nelson, M. A. M. et al. Intrinsic OXPHOS limitations underlie cellular bioenergetics in leukemia. eLife 10, e63104 (2021). https://doi.org/10.7554/eLife.63104

59.  Tottori, T. & Kobayashi, T. J. Resource limitations induce phase transitions in biological information processing. Phys. Rev. Res. 7, L042012 (2025). https://doi.org/10.1103/nz4j-tyv1

60.  Tottori, T. & Kobayashi, T. J. Theory for optimal estimation and control under resource limitations and its applications to biological information processing and decision-making. Phys. Rev. Res. 7, 043048 (2025). https://doi.org/10.1103/gvl6-cvby

61.  Cerulus, B. et al. Transition between fermentation and respiration determines history-dependent behavior in fluctuating carbon sources. eLife 7, e39234 (2018). https://doi.org/10.7554/eLife.39234

62.  Bagamery, L. E., Justman, Q. A., Garner, E. C. & Murray, A. W. A putative bet-hedging strategy buffers budding yeast against environmental instability. Curr. Biol. 30, 4563–4578.e4 (2020). https://doi.org/10.1016/j.cub.2020.08.092

63.  Nanda, P. & Murray, A. W. Translational antagonism enables bet-hedging in yeast via mitochondrial bistability. bioRxiv, Preprint, version 2 (2026). https://doi.org/10.64898/2026.03.30.715437

64.  Jouaville, L. S., Pinton, P., Bastianutto, C., Rutter, G. A. & Rizzuto, R. Regulation of mitochondrial ATP synthesis by calcium: evidence for a long-term metabolic priming. Proc. Natl Acad. Sci. USA 96, 13807–13812 (1999). https://doi.org/10.1073/pnas.96.24.13807

65.  Kim, N., Ripple, M. O. & Springett, R. Measurement of the mitochondrial membrane potential and pH gradient from the redox poise of the hemes of the bc1 complex. Biophys. J. 102, 1194–1203 (2012). https://doi.org/10.1016/j.bpj.2012.02.003

66.  Bose, S., French, S., Evans, F. J., Joubert, F. & Balaban, R. S. Metabolic network control of oxidative phosphorylation: multiple roles of inorganic phosphate. J. Biol. Chem. 278, 39155–39165 (2003). https://doi.org/10.1074/jbc.M306409200

67.  Brown, G. C. & Brand, M. D. Changes in permeability to protons and other cations at high proton motive force in rat liver mitochondria. Biochem. J. 234, 75–81 (1986). https://doi.org/10.1042/bj2340075

## Acknowledgements

The authors prepared the schematic illustrations in Figures 1 and 3 using Matplotlib.

## Funding

This research received no specific external funding. Laurent Schwartz is supported by the NAOS Foundation (France).

## Author contributions

Author initials: Jorgelindo da Veiga Moreira (JdVM), Laurent Schwartz (LS), and Mario Jolicoeur (MJ). JdVM: Conceptualization, Methodology, Software, Formal analysis, Investigation, Visualization, Writing – original draft, Writing – review & editing. LS: Conceptualization, Writing – original draft, Writing – review & editing. MJ: Methodology, Software, Formal analysis, Validation, Writing – review & editing. JdVM designed the study, ran the simulations, and wrote the manuscript. LS reviewed the study and wrote parts of the manuscript. MJ reviewed the study and implemented the mathematical descriptions and control-theory aspects.

## Additional Information

### Competing interests

Jorgelindo da Veiga Moreira, Laurent Schwartz and Mario Jolicoeur declare no competing interests.
