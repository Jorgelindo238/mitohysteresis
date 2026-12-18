_Comment copy. Use the [reading PDF](02_Manuscript_Reading_Copy.pdf) for equations, figures and the parameter table._

# A two-threshold model of mitochondrial energetic hysteresis under cell-cycle forcing

Jorgelindo da Veiga Moreira¹,⁎, Laurent Schwartz², Mario Jolicoeur¹

¹ Research Laboratory in Applied Metabolic Engineering, Department of Chemical Engineering, Polytechnique Montréal, Montréal, Québec, Canada

² Assistance Publique–Hôpitaux de Paris, Avenue Victoria, Paris, France

⁎Correspondence to Jorgelindo da Veiga Moreira (jorgelindo.daveiga@polymtl.ca).

## Abstract

Can mitochondrial energetic hysteresis be distinguished from slow relaxation during the cell cycle? We modeled membrane potential and the transmembrane pH gradient under periodic forcing. A prescribed two-threshold relay produced a transient protonmotive force gap of 34.0 mV between simulations with opposite initial pump commands. From identical initial states, reversing two perturbations produced a 6.17 mV gap after both electrochemical coordinates had matched. Under an ideal clamp, splitting one exposure into six pulses preserved the relay recovery gap and reduced the smooth bistable gap from 7.12 mV to below 0.001 mV. Two controllers with a unique equilibrium at fixed input reproduced these respective patterns. Extending the common hold and slowing voltage sweeps separated reversible responses from persistent hysteresis in the tested models. Halving early mitotic demand reduced ATP-linked proton return. The direction of the membrane potential change depended on the threshold interval and the cycle sampled. These results define tests of energetic history dependence within mitochondria and clarify why recovery differences alone cannot establish distinct functional subclasses.

Keywords: Mitochondrial bioenergetics; protonmotive force; membrane potential; hysteresis; cell cycle; mitochondrial quality control

## Introduction

Mitochondria convert redox free energy into a transmembrane electrochemical proton gradient. Within the chemiosmotic framework [1], electron transport chain complexes I, III, and IV translocate protons from the matrix to the intermembrane space, and proton return through ATP synthase couples stored free energy to ATP synthesis [2]. The resulting protonmotive force, Δp, comprises an electrical component, ΔΨm, and a chemical pH-gradient component, ZTΔpH. Experimental studies and mechanistic models show that the partition between these contributions can vary while total Δp remains constrained [3,4]. A reduced description must therefore resolve ΔΨm and ΔpH separately before combining them into Δp.

Impedance spectra of isolated mitochondrial suspensions have been interpreted with an equivalent circuit containing an effective inner membrane capacitance [5]. This motivates a reduced control-theoretic plant in which a normalized ETC proton-pumping drive equivalent supplies the circuit analogue and inner membrane capacitance represents charge separation. Proton return through ATP synthase lowers Δp while coupling that free-energy transfer to ATP synthesis, whereas passive proton leak dissipates Δp without ATP production. In the reduced model, ΔpH follows a separate phenomenological balance representing proton buffering, redistribution, and counter-ion effects.

Cell-cycle progression changes mitochondrial demand. Hyperfusion near G1/S accompanies increased ΔΨm and ATP output [6]. Cyclin B1–Cdk1 stimulates complex I respiration [7], Aurora kinase A (AURKA) interacts with ATP synthase [8] and Drp1 phosphorylation promotes fission [9]. Reports range from transient mitotic depolarization [10] and heterogeneous ΔΨm in cancer cells [11] to increased oxidative capacity in G1 [12]. These findings motivate the illustrative schedule in Fig. 1. Earlier work proposed coupled redox oscillators [13] and measured cell-cycle variation in intracellular pH and redox metabolites [14]. Whether cytosolic pH coordinates metabolism [15] is distinct from whether the mitochondrial proton gradient retains a history of prior stress.

Figure 1. Illustrative phase-associated mitochondrial morphology used to contextualize the nominal computational schedule. The schematic summarizes one experimentally motivated fusion–fission sequence across G1, G1/S, S/G2, and M, motivated by G1/S hyperfusion [6] and mitotic Drp1-mediated fission and M-phase depolarization [9,10]. It is a qualitative, system-dependent hypothesis rather than a quantitative or universal phase program. Morphology remains outside the electrochemical state vector, and no morphology-to-respiration transfer function is assumed.

Mitochondrial bioenergetic state also feeds back on cell-cycle progression and organelle quality control. In budding yeast, reduced ΔΨm delayed G1/S progression and potential restoration rescued timing, supporting a retrograde bioenergetic signal [16]. In mammalian cells, selective fission and fusion segregate depolarized mitochondria for autophagic removal when recovery fails [17,18].

Mitochondrial quality control depends on the timing of energetic stress. Partial depolarization at 5 μM CCCP elicited transient PINK1 pulses, whereas repeated exposures to 10 μM CCCP drove stepwise Parkin accumulation [19]. Desmaison and Bertolin [20] ask when mitochondrial heterogeneity warrants distinguishing stable functional subclasses from transient states. This distinction raises a question for the cell cycle. Could a single mitochondrion occupy different energetic states at the same phase solely because of its previous trajectory?

A two-threshold relay offers a simple mechanism. A fall in Δp to the lower threshold activates regulated proton pumping. A rise to the upper threshold deactivates it. Between thresholds the last crossing determines the command. We use finite-time history dependence for a difference after two input histories. Persistent hysteresis requires distinct responses that survive a sustained common input over a range of inputs and remain separated in the quasistatic limit. Slow relaxation can generate a loop at finite sweep rates.

Mitochondrial subsystems can display nonlinear oscillations, hysteresis, or bistability in other contexts. Triggered reactive oxygen species release drives synchronized whole-cell ΔΨm oscillations in cardiac myocytes [21], coupled modeling and experiments support hysteretic mitochondrial permeability transition pore opening [22], and a mechanistic Complex II model predicts bistable succinate oxidation and ROS production [23]. The cell-cycle relay studied here is a distinct hypothesis evaluated by its dynamical consequences and controller-discriminating predictions.

This distinction matters because the principal observables are difficult to quantify and spatially heterogeneous. Potentiometric probes require calibration for mitochondrial mass, probe redistribution, quenching, and plasma-membrane potential [2,24], and matrix pH reporters require in situ calibration with a defined intermembrane-space reference [4,25,26]. Furthermore, individual cristae can sustain independent membrane potentials and local protonmotive forces [27,28], and cellular ATP demand can establish metabolically distinct mitochondrial subpopulations [29]. Experimental model discrimination therefore requires an explicit separation of measured observables, derived quantities, latent states, imposed inputs, and adjustable parameters.

Detailed mitochondrial models impose mass, charge, substrate, redox and thermodynamic constraints [30]. Our reduced model retains both components of Δp. We prescribed phase-dependent inputs and tested whether recovery depends on how the same state was reached. Under an ideal clamp, a reproducible effect of pulse fragmentation after matched threshold crossings and release conditions would challenge the instantaneous relay. Failure to resolve two thresholds is inconclusive if the observations cannot distinguish the commands.

Figure 2. Minimal electrochemical control model for mitochondrial energetic hysteresis. A normalized cell-cycle coordinate prescribes dimensionless ETC-source-gain sc and ATP-linked proton-return-load Dc factors; the fusion–fission sequence provides qualitative context and is not a model state. The latent relay q commands the regulated part of one modeled ETC proton-source term: it activates when inactive and Δp≤pon, deactivates when active and Δp≥poff, and otherwise retains its preceding value. The plant resolves positive inner-membrane-potential magnitude ΔΨm and matrix-minus-intermembrane-space ΔpH; their sum Δp=ΔΨm+ZTΔpH closes the feedback loop. The schematic shows the nominal a(t)=1 protocol with dimensional return terms jATP=gATP Dc Δp/V0 and jleak=gL Δp/V0; declared perturbations multiply the source by an external scale a(t). A fixed residual-source term b0=0.05 remains inside jpump when q=0 as a high-contrast convention rather than an estimate that physiological ETC activity falls to 5%. The capacitor symbol denotes charge separation, whereas τΨ and τH are coarse-grained phase-envelope response scales in normalized cycle units. The seven adjustable parameters are τΨ, τH, gL, gATP, kc, pon, and poff; b0, fΨ, Δprev, and V0 are fixed structural conventions examined by sensitivity analyses. Here [x]+=max(x,0), and reverse transport is not represented.

We first tested whether the relay in Fig. 2 generates a stable recurring response. We then asked which observations distinguish relay hysteresis, smooth bistability and reversible kinetics. Finally, we varied the demand for ATP during early mitosis and tested whether the predicted change in polarization persisted across cycles.

## Results

### A minimal electrochemical model generated a recurring two-switch response

The fast state vector comprised the positive magnitude of the mitochondrial inner membrane potential, ΔΨm, and the matrix-minus-intermembrane-space pH difference, ΔpH. At 310 K, the Nernst conversion was 61.5 mV per pH unit, and the positive protonmotive-force magnitude was Δp=ΔΨm+ZTΔpH. A normalized ETC proton-source term increased both components, whereas ATP-synthase-associated return and passive leak decreased them. The nominal source law included a fixed residual-source term b0=0.05 within jpump, so q=0 removed the regulated contribution but not the complete modeled source. This value creates a high-contrast command state in normalized units and is not a physiological estimate of residual ETC activity. The nominal computational schedule prescribed phase-conditioned ETC-source gain and ATP-linked proton-return load. Morphology supplied qualitative context only and did not determine either input.

The event-resolved fixed-phase solution was bounded and recurrent (Fig. 3). Mean ΔΨm was 134.64 mV, spanning 118.82–150.50 mV. Mean ΔpH was 0.615, spanning 0.588–0.642. Their combination produced a mean Δp of 172.49 mV and a 155.00–190.00 mV range. The relay switched twice and occupied q=1 for 34.9% of the normalized cycle. Resolving both components was necessary because ΔΨm and the pH-gradient contribution changed concurrently while only their sum triggered the relay.

Figure 3. Prescribed inputs and event-resolved recurring electrochemical response. a Normalized ETC-source-gain sc and ATP-linked proton-return-load Dc inputs. b ΔΨm and matrix-minus-intermembrane-space ΔpH displayed on independent axes; visual proximity does not imply numerical equivalence. c Derived Δp, lower and upper thresholds, and root-localized directed switching events. d Latent relay command q and normalized jpump, including the fixed b0=0.05 term when q=0. Shaded bands delimit the imposed G1, G1/S, S/G2, and M intervals.

Phase averages reflected the imposed scenario. Mean Δp was 177.51 mV in G1, 186.13 mV in G1/S, 171.25 mV in S/G2, and 158.47 mV in M. The q=1 fractions were 100.0%, 8.5%, 0.0%, and 43.0%, respectively. Mean jpump remained nonzero during q=0 because the residual-source term is part of the source law. These phase values are conditional synthetic outputs, not calibration targets or universal mammalian constants.

The event-localized periodic-point calculation reduced the maximum scaled one-cycle residual to 8.07×10−15. Along that solution, the weighted balance

_Equation in the reading PDF._

held with a maximum absolute residual of 5.55×10−17. This identity verifies internal normalized flux bookkeeping. It does not validate the component-allocation fractions, which remain a phenomenological closure assumption.

### Switching time and phase assignment depended on the imposed forcing schedule

We compared the nominal computational schedule with constant forcing, a permutation of the four phase-specific input segments, G2/M source activation, a stronger late-M depolarizing segment, and two alternative phase-duration schedules. Whenever a guard was crossed, event localization recovered the corresponding threshold to numerical precision. Each of the six periodically forced schedules admitted a root-refined period-one response, with a maximum one-cycle state-closure error of 4.44×10−16. Their mean Δp values spanned 172.49–173.14 mV and their q=1 fractions spanned 32.5–35.4%, but these similar cycle means concealed different event order, timing, phase assignment, duty, and component waveforms.

Five schedules retained the rising upper crossing followed by the falling lower crossing. The first event occurred in G1/S for the nominal, late-M and short-G1 schedules and in G1 for G2/M activation and long G1. The second occurred in M in all five. Under phase permutation, the lower crossing in G1/S preceded the upper crossing in S/G2. With constant input the autonomous oscillation had a period of 1.0900007 normalized time units. All seven responses crossed each threshold once, although their timing and phase assignments differed.

### A two-threshold relay made the modeled proton-pumping command history dependent

The controller activated the modeled ETC proton-pumping term by switching q to 1 when Δp fell to 155 mV and deactivated it by switching q to 0 when Δp reached 190 mV. Between these thresholds, Δp alone did not specify the command because the preceding relay state was retained. This prescribed two-threshold rule is the only source of hysteresis in the fast model (Fig. 2 and Methods).

The phase-resolved summaries made the conditional differences explicit (Fig. 4a–d). Mean ΔΨm was 139.2, 147.0, 133.5, and 122.0 mV across G1, G1/S, S/G2, and M; mean ΔpH was 0.622, 0.636, 0.614, and 0.594. Within-phase ranges crossed several phase boundaries, and the relay command could not be reconstructed from an instantaneous Δp value inside the 155–190 mV band. Figure 4d also separates q from jpump because the fixed residual-source term preserves a small modeled source when q=0.

Figure 4. Phase-resolved outputs, perturbation responses, and period-2 subharmonic locking. a–c Within-phase means (symbols) and minimum-to-maximum ranges (whiskers) for ΔΨm, ΔpH, and derived Δp under the nominal schedule. d Within-phase q=1 occupancy fraction (bars, left axis) and mean jpump (points, right axis); residual b0=0.05 keeps jpump nonzero when q=0. e Summary across the five perturbation scenarios showing detected period k, switch count per cycle, relay-on duty, mean Δp, and mean jpump (trapezoidal quadrature over full closed periodic orbits). f Live two-cycle period-2 (1:2 subharmonic) orbit under 60% ETC-source scaling (etc_source_0.6x; k=2 cycles, 1.0 switch/cycle, 68.0% duty, mean Δp=176.28 mV, mean jpump=0.1345), alternating an unswitched charging cycle with a two-switch discharging cycle.

Both thresholds were crossed under the nominal forcing (Fig. 5a).

With identical phase, forcing, ΔΨm = 135 mV and ΔpH = 0.6095, assigning opposite admissible commands produced a maximum sampled Δp gap of 34.0 mV at phase 0.8625 (Fig. 5b). The maximum fell to 1.29 mV during cycle 6. This control tests sensitivity to the initial command. It leaves open whether distinct histories can produce opposite commands from a common start.

### Event-resolved return-map and saltation analyses supported local asymptotic stability of the nominal fixed-phase response

The periodic point was computed with adaptive DOP853 integration and root-localized relay events. At G1 onset, the state was ΔΨm=126.075 mV and ΔpH=0.599957 with q=1; the maximum scaled fixed-point residual was 8.07×10−15. The nominal itinerary contained a transverse q:1→0 crossing at cycle phase 0.262706 in G1/S and a transverse q:0→1 crossing at phase 0.913852 in M. The maximum absolute guard residual was 2.78×10−17 V, and the minimum dwell time was 0.0861 cycle.

Central differentiation of the fixed-phase return map and independent variational propagation with saltation matrices gave multipliers of 0.561680 and 0.849609 [31]. The Jacobians differed by 1.34 × 10⁻⁹ in infinity norm. Three finite-difference scales gave consistent results. Both multipliers support local stability while the transverse two-event sequence persists. The imposed clock is excluded from this map. Other event sequences and attractors remain possible.

A directional scan of widths from 5 to 130 mV at midpoint 172.5 mV yielded two distinct two-switch period-one solutions (30 and 35 mV) among 17 records including a duplicate at 35 mV. One record gave a multi-switch fixed point and three remained continuously engaged. Ten failed the period-one criterion. Changes in event sequence depended on scan direction and initial command. These sampled transitions do not locate bifurcation boundaries.

### Perturbations separated period-1 compensation, period-2 subharmonic locking, and loss of upper-threshold reachability

Perturbation scenarios were integrated over 32 cycles and summarized by trapezoidal quadrature over the full detected periodic orbit (Fig. 4e). Moderate increases in proton return preserved closed period-1 (k=1) two-switch orbits while raising relay-on occupancy. Increasing proton leak by 80% raised the q=1 duty cycle from 0.349 to 0.462 (2 switches/cycle) at a mean Δp of 172.32 mV. Increasing ATP-linked proton return by 30% raised duty to 0.453 (2 switches/cycle) at a mean Δp of 172.24 mV. Both period-1 orbits satisfied cycle-averaged flux balance to within 1×10⁻⁵.

Reducing the normalized ETC-source scale to 60% broke 1:1 locking and produced a closed period-2 (1:2 subharmonic) orbit spanning two full cell cycles (k=2; Fig. 4e,f). One charge–discharge loop executed two switches per two-cycle period (1.0 switch/cycle), alternating an unswitched charging cycle at q=1 with a two-switch discharging cycle. Integrated over the full two-cycle period, relay-on duty nearly doubled from 34.9% to 68.0% (0.680), mean Δp was 176.28 mV, and mean jpump (0.1345) matched mean jreturn (0.1344) with a flux-balance residual below 1×10⁻⁴. Period-2 subharmonic locking thus extended duty-cycle compensation when a single cell cycle could no longer recharge Δp to poff.

At 30% of the nominal ETC-source scale, the orbit returned to period-1 (k=1) with zero switches: the relay remained continuously engaged (q=1, duty 1.0), Δp contracted to 158.66–163.41 mV (mean 161.87 mV), and the upper-threshold reachability margin fell to −26.59 mV relative to the 190 mV deactivation boundary. Loss of switching therefore reports insufficient normalized source drive to reach poff; biological interpretation requires concurrent corrected oxygen consumption rate (OCR), viability, and cell-state measurements.

### A 7D Latin-hypercube screen separated numerical boundedness from 1:1 periodic locking

We evaluated 128 parameter sets drawn from a seeded 7D Latin-hypercube design (scipy.stats.qmc.LatinHypercube) varying the five kinetic parameters by ±20%, threshold width by ±20%, and common threshold offset by ±5 mV over 20 prescribed cycles. All 128/128 draws (100.0%) remained within the prespecified numerical bounds (ΔΨm 80–200 mV, ΔpH 0.1–1.2, Δp 120–230 mV, ≤6 switches/cycle).

Only 69 of 128 draws (53.9%) retained period-one locking with two switches. Thirteen closed after two to four cycles and 46 remained unlocked or appeared aperiodic. These frequencies describe the numerical screen.

### Conditional coefficient identifiability and noisy synthetic recovery exposed the inference boundary

Across four synthetic protocols, all seven sensitivity directions were numerically independent, but condition numbers ranged from 626 to 2,956. Given q(t), inputs, scale and fixed structural constants, the electrical and chemical regressions each had rank four (condition numbers 20.57 and 64.43). They recovered τΨ, τH, gL, gATP and kc to numerical precision. The directed crossings identified both thresholds.

With independent noise of 2 mV in ΔΨm and 0.02 in ΔpH, all ten fits reached the noise floor (median weighted mean squared residual 0.891, range 0.826–1.097). Median absolute relative errors were 3.59% and 5.92% for the storage times, 11.48% and 3.98% for leak and ATP conductances, 14.60% for source gain and 0.30% and 0.27% for the two thresholds (Fig. 5e). The correlation between conductances limits inference [32,33]. Conditional recovery does not establish structural identifiability from partial observations.

### Held-out perturbations distinguished three fitted controllers in synthetic examples

We fitted the relay, an instantaneous sigmoid and a relaxing single-threshold controller to 128 synthetic observations using the same five adjustable plant parameters. Each fit began independently of the generating values.

For relay-generated data, held-out negative log likelihoods for the relay, relaxing controller and instantaneous sigmoid were −457.54, 746.33 and 1220.86, respectively (Fig. 5c,d). The corresponding mean normalized root mean square errors were 0.0308, 0.328 and 0.394. Tighter solver tolerances preserved the ranking.

Each generating family ranked first in its own test (Fig. 5f). In four separate cases with unknown initial command, an incorrect assignment increased negative log likelihood by 2222.04. Marginalizing over both commands cost only 2.77 units. An initial observation interval identified all four commands. An instantaneous single-threshold switch produced chattering and was excluded from ranking.

Figure 5. Transient relay history dependence, blind broad-start model discrimination, and parameter recovery. a Quasistatic Δp sweep showing distinct activation (pon=155 mV) and deactivation (poff=190 mV) thresholds. b Matched-state simulations initialized inside the hysteresis band (ΔΨm=135 mV, ΔpH=0.6095) with opposite admissible commands q(0)=0 or 1 reach a 34.0 mV maximum sampled Δp separation at cycle phase 0.8625 after one switch in each trajectory. The gap falls below 2 mV by cycle 6. c,d Blind broad-start refitted controller predictions for ΔΨm and ΔpH; cycles 1–2 show the pre-perturbation baseline and cycles 2–5 show the held-out triangular source ramp (points carry 2 mV and 0.02 pH synthetic noise). e Ten-replicate blind parameter recovery achieving 10/10 Gaussian noise-floor convergence (wMSR 0.826–1.097) and per-parameter absolute relative errors. f Symmetric 3×3 blind cross-recovery confusion matrix (held-out ΔNLL relative to row winner; one synthetic example per generating family, three diagonal wins).

### Reversible controllers reproduced both pulse signatures

We initialized all arms at the electrochemical coordinates of Fig. 5b with q = 1. Reversing two input blocks preserved integrated loads and pump multipliers. At phase 0.75 the relay trajectories reached ΔΨm = 137.988 mV and ΔpH = 0.615369 with opposite commands. At phase 0.80 their Δp values differed by 6.17 mV. We selected the inputs for the relay match. Relaxation and smooth bistability already differed between arms by −20.86 and −19.84 mV at phase 0.75 (Supplementary Fig. S1).

An ideal clamp then imposed matched coordinates at release for every controller. We measured the low-minus-high Δp recovery gap after one pulse (G₁) or six pulses of equal cumulative duration (G₆). The relay yielded 7.136 mV for both. Smooth bistability yielded 7.119 and 0.00048 mV. After high exposure, q was 0.301 or 0.720 at the last pulse end and 0.001 or 0.999 at release. Matching the static folds to the relay thresholds preserved the contrast. Simple relaxation gave 0.335 and 0.260 mV (Supplementary Fig. S2).

The difference G₁ − G₆ exceeded 5 mV for 22 of 64 bistable time constants at the reference duration and for all 64 at one or more of five durations. With one noisy pair per condition, 54.1% of relay tests also exceeded this exploratory cutoff. Averaging eight pairs reduced the fraction to 0.67% (Supplementary Fig. S3).

Fast bistability (τ = 0.004 cycle) resembled the relay and slow bistability (τ = 0.5 cycle) resembled relaxation. We therefore tested whether reversible kinetics could reproduce the apparent switching signatures. A rapid response with slow return gave 6.985 mV after either pattern. Filtering the input before the same response gave 6.987 and less than 0.001 mV. Both controllers have a unique equilibrium at each fixed Δp.

### Long holds and slow sweeps distinguished persistent branches

With each exposure pattern fixed, extending the common hold from 0.4 to 100 cycles reduced G₁ from 6.987 to 0.048 mV for the filtered controller. The relay retained 7.136 mV and smooth bistability approached 7.120 mV (Supplementary Fig. S4). These long holds probe a mathematical limit.

We next swept Δp up and down. Increasing each ramp from 1 to 10,000 cycles reduced the area between the command branches from 48.48 to 0.13 mV for filtered relaxation. Its limiting area is zero. The relay area remained 35 mV. The bistable area approached a calculated limit of 20.40 mV, or 34.84 mV with matched folds. Thus a large loop during a rapid sweep can arise from reversible kinetics.

### Structural choices materially affected the predicted trajectories

Electrical allocation and reversal potential produced the largest changes across baseline and held-out ramps (maximum normalized error 0.8590). Two-switch period-one locking persisted at b0 = 0, 0.025 and 0.05 and failed at 0.075 and 0.10. At b0 = 0.50, switching ceased at baseline and occurred twice on the ramp. Nonlinear leak and saturating ATP return had smaller effects near the nominal orbit [34]. The fixed-command balances are piecewise affine and invariant to rescaling V0.

### An imposed slow-state extension generated protocol-dependent persistence and reversal

To separate transient relay history dependence from slower persistence, we coupled the fast plant one way to a single latent state z∈[0,1] integrated with event-resolved DOP853 (maximum guard residual 1.11×10⁻¹⁶ V; Fig. 6a–d). Increasing z attenuated cell-cycle phase modulation via μ=1−z and blended the discrete relay into a continuous midpoint-balancing engagement qeff=(1−z)q+z qsteady. A restriction pulse pushed z above the imposed separatrix θ=0.5 and collapsed cycle-resolved Δp oscillations; after withdrawal, a short recovery pulse remained above z=0.5 whereas a longer pulse crossed below z=0.5 and restored two-switch cycling. Across 806 recovery protocols, 194 returned below z=0.5 after eight unforced cycles. Because bistability and one-way coupling are imposed by construction, this extension is a prospective protocol map rather than evidence for a biological slow state.

Figure 6. Event-resolved prospective slow-state extension generating protocol-dependent persistence and reversal. a Restriction and recovery inputs ures(t) and urec(t) in normalized coordinates. b Latent slow state z and its imposed zero-input basin boundary z=0.5. c Derived Δp relative to fast-relay thresholds pon and poff integrated with event-resolved DOP853 (maximum guard residual 1.11×10⁻¹⁶ V). d Per-cycle spans of ΔΨm, ΔpH, and Δp normalized to pre-pulse baseline. Short and long recovery pulses end in opposite basins by construction; this panel is a prospective protocol map rather than evidence for a biological slow state.

### The predicted direction of mitotic polarization depended on cycle and threshold width

We halved the imposed ATP demand during early M and restored it for late M (Fig. 7a). At a threshold width of 35 mV, the ratio of mean ATP-linked proton return in early M to that in late S/G2 fell from 1.092 under nominal demand to 0.550 under reduced demand (Fig. 7b).

Lower demand attenuated the first-cycle decrease in mean ΔΨm at 35 mV, from 4.67 to 3.66 mV. At 25 mV, ΔΨm rose under both schedules, by 6.92 and 7.97 mV, respectively (Fig. 7c). Thus the threshold width could reverse the direction of the response even when the imposed demand was unchanged.

In a separate test with opposite initial pump commands, the maximum Δp gap at 35 mV fell from 34.03 to 33.21 mV under reduced demand (Fig. 7d). Across the six simulations of paired trajectories, doubling the sampling resolution and halving the maximum integration step changed the peak gaps by less than 0.002 mV.

We repeated the reduced-demand schedule for 40 cycles without resetting the state. During cycles 21–40, ΔΨm rose in early M relative to late S/G2 in 10, 3 and 8 cycles at widths of 25, 35 and 45 mV, respectively (Supplementary Fig. S5 and Table S3). At 25 mV, the change ranged from −4.29 to +7.81 mV. All 120 signs were unchanged on a fourfold coarser sampling grid.

Figure 7. Sensitivity to a transient reduction in mitotic demand. a Demand remained at 0.82 throughout M in the nominal simulation. In the alternative schedule it fell to 0.41 in early M and returned to 0.82 in late M. b,c First-cycle ratio of mean ATP-linked proton return (b) and difference in mean ΔΨm (c) comparing early M with late S/G2. d Maximum sampled absolute Δp difference over one cycle between trajectories starting at the same ΔΨm and ΔpH with opposite pump commands. Symbols denote deterministic simulations. Supplementary Fig. S5 shows repeated cycles.

## Discussion

Reversing two perturbations produced a 6.17 mV recovery difference from a common start. The 34.0 mV maximum in Fig. 5b required opposite initial commands within a prescribed 35 mV band. Neither value measures the distance between mitochondrial subclasses. A single modeled unit can visit both command states. Even a controller with only one equilibrium at fixed Δp can preserve a detectable difference throughout a short observation.

Desmaison and Bertolin [20] emphasize reproducible identification, a coherent set of traits, temporal persistence and functional specialization. A snapshot could group mitochondria by position along a common energetic trajectory. Our equations assign no morphology to q and predict no distribution of organelles. In contrast, Ryu et al. [29] distinguished mitochondria enriched in ATP synthase from those containing pyrroline-5-carboxylate synthase (P5CS) filaments. Such markers could test whether recovery tracks specialization or recent exposure.

Kang et al. [35] observed mitochondrial hyperpolarization in early mitosis in mouse L1210 cells while their circuit model inferred a fall in ATP synthesis to about half the G2 rate. Our simulation imposed a reduction in ATP demand. The resulting decrease in ATP-linked proton return therefore provides little independent evidence about synthesis. The direction of polarization offers a more discriminating comparison. At 35 mV, ΔΨm fell under both schedules in the first cycle. At 25 mV it rose under both, but the increase recurred in only half of cycles 21–40 under reduced demand. Agreement in a single cycle cannot identify the threshold width.

An alternative explanation is a shift in proton leakage or substrate supply during mitosis. Kang et al. [35] found higher oligomycin-resistant respiration in arrested mitotic cells, but this measurement alone cannot identify the responsible flux. Separating ΔΨm and ΔpH is critical because their contributions to Δp can vary [3,4]. Panov and Orynbayeva found 20–30 mV higher ΔΨ in isolated prostate cancer mitochondria than in PrEC controls, a difference absent at high confluence [36]. That cross-sectional electrical contrast cannot validate a within-cell Δp gap or distinguish switching from delayed relaxation.

The model constrains ΔΨm/Δp to 0.767–0.793 on the nominal orbit. Its effective time constants describe changes over a cycle, and its linear leak law approximates nonlinear conductance [34]. It averages over crista-specific potentials [27,28] and ATP-demand-dependent subpopulations [29]. Caron et al. linked SLC25A13 depletion to lower mitochondrial ATP production and altered ATP microdomains in an AURKA–PHB2 interaction network [37]. Maity et al. found that PHB1 overexpression suppressed respiration in wild-type hepatocytes but had little additional effect without MRS2 [38]. Thus a bulk respiratory change may reflect local ATP organization or magnesium transport. Resolving such mechanisms requires additional states [30].

Local stability of the nominal orbit [31] coexisted with loss of period-one locking at b0=0.075. Only 69 of 128 parameter draws retained the two-switch pattern. At 60% of nominal source capacity the model alternated between cycles (Fig. 4f). A single-cycle measurement could therefore obscure persistent differences in pump engagement.

Failure to reach the upper threshold indicates incomplete energetic recovery in the model. Fission and mitophagy require separate observations [17,18]. In intestinal epithelium, PHB1 supports Nix-dependent mitophagy independently of Parkin [39]. In breast cancer cells, modulation of the AURKA–PHB2 interaction inhibited mitophagy [40]. Comparing recovery with clearance in the same lineage would test whether energetic history predicts organelle fate beyond the depth of depolarization [19].

Each fitted family in Fig. 5 ranked first on its own synthetic example. The additional pulse tests used fixed parameters. Their performance after joint refitting remains open. Conductance correlations limit inference [32,33]. Hyperosmotic stress [41] and metabolic treatments [42,43] can affect several fluxes. A carbon metabolism model [44] could separate changes in substrate supply from proton return.

An explicit observation contract is essential for experimental testing. Quantitative ΔΨm requires calibrated potentiometric-probe modeling correcting for plasma-membrane potential, mitochondrial mass, redistribution, binding, and quenching [2,24,45]. ΔpH requires contemporaneously calibrated matrix and intermembrane-space reporters because cytosolic pH is not automatically an intermembrane-space substitute [4,25,26]. Corrected OCR [46] constrains the ETC-source flux only through an experiment-specific H+/O2 stoichiometry and cannot be equated directly with q or ATP synthesis [2,47,48].

Placental tomography resolved distinct crista architectures across differentiation [49]. DeepCristae [50] and spatially resolved AURKA biosensors [51] could help relate structural and functional traits to recovery.

The slow state z in Fig. 6 has an imposed separatrix. It represents neither a molecular identity nor a subclass frequency. In the pulse tests, smooth feedback acts directly on q. Under free release the relay can switch again. Persistent command differences under a clamp do not imply two stable free-running voltages.

A longitudinal test would assign cell-cycle phase independently [52] and track individual organelles through challenges in counterbalanced order [17,18]. Fusion and fission would terminate a track unless lineage could be resolved. Within each track, test whether reversing the order changes recovery while markers remain stable. Across tracks, ask whether markers predict local ATP supply after accounting for phase and exposure, with organelles nested within cells and experiments. A reproducible functional difference after recovery would support specialization [20]. Reversible switching could still occur within each subclass.

Tkatch et al. [53] found no significant difference in depolarization between one 10 s light pulse and successive 1, 3 and 6 s pulses in HeLa cells. Their endpoint differs from recovery after matching both coordinates. Conversely, Bowling et al. [19] reported aggregated or cleared mitochondria in 80% versus 36% of cells with 30 versus 120 min intervals between CCCP pulses. Cumulative exposure also differed. Timing effects can thus arise downstream of voltage. Measuring the delivered Δp waveform and separating early recovery from clearance are essential.

A finite switching time can favor uninterrupted stimulation [54]. Selivanov et al. [55] combined respiratory-chain modeling with measurements of reactive oxygen species and membrane potential in isolated mitochondria. In mitochondria isolated from rat hepatocytes, Wacquier et al. [22] followed pore opening during calcium loading and closure during calcium chelation. Their observations support hysteresis of the permeability transition pore. Our relay assigns two thresholds to proton pumping as a function of Δp. The pore experiments cannot establish either threshold.

A delay between electrical and chemical recovery can also mimic hysteresis. In HeLa cells, Santo-Domingo et al. [56] observed depolarization during all 64 matrix pH flashes examined. In some events, ΔΨm recovered later than matrix pH. Such a delay could produce a loop when one signal is plotted against the other, even if both return to a single steady state. In our simulations, the loop for filtered relaxation shrank as the sweep slowed, whereas the relay and continuous bistable model retained separate branches (Supplementary Fig. S4). Testing this distinction during mitosis requires measuring the pH gradient across the inner membrane as well as ΔΨm.

The most informative experiment would first bound relaxation using independent subthreshold perturbations. Vary the common hold separately from the pulse duration and measure both coordinates at release. A gap that decays within the calibrated envelope is compatible with relaxation. Persistent branch separation as sweeps slow would strengthen the case for hysteresis. A finite experiment cannot exclude arbitrarily slow return, and the latent command would require an independently validated readout.

## Methods

### Scope and observation contract

The fast model is a deterministic hybrid system with two continuous states, positive inner-membrane potential magnitude ΔΨm and matrix-minus-intermembrane-space pH difference ΔpH, and one binary command q. Table 1 summarizes the experimental status, nominal values, and operational definitions of all model states, derived quantities, inputs, and parameters. Time is normalized to a prescribed cell-cycle scenario; response constants therefore describe phase-envelope dynamics rather than millisecond membrane charging, and flux terms are dimensionless drive equivalents rather than calibrated molar currents. Geometry, cristae architecture, adenine nucleotides, oxygen, redox state, calcium, reactive oxygen species, and differentiation lie outside the state vector. No parameter was fitted to biological data.

Table 1. Experimental status and operationalization of the principal model quantities.

At T=310 K, the Nernst voltage per pH unit and the reported outputs were

_Equation in the reading PDF._

The states are not raw fluorescence signals. Quantitative use requires in situ probe calibration, explicit background and mass corrections, and paired compartment-specific pH measurements; cytosolic pH is an acceptable proxy for intermembrane-space pH only after protocol-specific validation. Δp is derived from the two calibrated channels and is not a third independent measurement.

### Fast electrochemical model and relay

The modeled ETC source was opposed by ATP-linked and leak returns:

_Equation in the reading PDF._

Writing eΨ=ΔΨm/Δp and eH=ZTΔpH/Δp (clipped to [0,1]), substituting these fractions cancels Δp from the return terms, rendering each fixed-relay continuous subsystem piecewise-affine on the positive sub-reversal branch with exact V0 rescaling gauge invariance. The state balance equations were

_Equation in the reading PDF._

The fast model used the following hysteretic relay rule.

_Equation in the reading PDF._

Thus, for pon<Δp<poff, the same continuous state admits either command according to the preceding trajectory. The nominal schedule divided a normalized cycle into G1, G1/S, S/G2, and M intervals [0,0.25), [0.25,0.40), [0.40,0.80), and [0.80,1]. Within each interval, sc and Dc were linearly interpolated between declared endpoints. These inputs are synthetic forcing scenarios, not universal measurements of cell-cycle phases.

Adaptive DOP853 integration treated forcing boundaries exactly and localized relay crossings by directed terminal root finding. Default tolerances were rtol=10⁻¹⁰ and atol=10⁻¹² (maximum internal step 1/64 cycle); periodic-point refinement and Fig. 3 used rtol=10⁻¹¹, atol=10⁻¹³, maximum step 1/128 cycle, 4,000 output intervals per cycle, and state scaling (35 mV, 0.055 pH units) for the scaled fixed-point residual. Matched-state trajectories (Fig. 5b) sampled 2,000 intervals per cycle. Perturbation scenarios ran for 32 cycles at 1,200 intervals per cycle, detected closed periodic orbits across candidate periods k∈{1,2,3,4} cycles, and computed cycle averages by trapezoidal quadrature over the full detected periodic orbit with root-localized relay duty. The 128-draw boundedness and closure screen used a seeded 7D Latin-hypercube design (scipy.stats.qmc.LatinHypercube, seed 20260727) integrated for 20 cycles.

### Sensitivity to transient mitotic demand

We compared two synthetic schedules at threshold widths of 25, 35 and 45 mV centered on 172.5 mV. Both schedules followed the same source trajectory and the same demand up to M entry. Nominal demand remained at 0.82 throughout M. For the perturbation, we halved this dimensionless input to 0.41 at phase 0.80 and restored it to 0.82 at phase 0.90. The factor of two was an illustrative sensitivity test. No experimental measurements entered the simulation.

For Fig. 7b,c, all six trajectories began at the phase-zero state of Fig. 3 (ΔΨm = 126.074889 mV, ΔpH = 0.599956805, q = 1). We compared early M [0.80, 0.90) with late S/G2 [0.70, 0.80) using a ratio for mean ATP-linked proton return and a difference for mean ΔΨm. For Fig. 7d we instead used the paired initial conditions of Fig. 5b. We sampled 4,000 equal intervals per cycle, using left endpoints for means and both cycle endpoints for maxima. We repeated the calculations with 8,000 intervals and reduced the maximum integration step from 1/64 to 1/128 cycle.

For Supplementary Fig. S5 we propagated each reduced-demand trajectory continuously for 40 cycles. To check sensitivity to sampling, we recomputed the same contrast using every fourth point. We summarized the last 20 cycles as serial outputs without assuming independence or convergence to an asymptotic orbit.

### Stability, inference, and controller comparison

Local recurrence was assessed on the fixed-phase Poincaré map. Event derivatives used the saltation matrix

_Equation in the reading PDF._

The dominant return-map multiplier was calculated by centered finite differences and verified against continuous variational propagation combined with identity-reset saltation matrices. Exploratory threshold-width response scanning, one-parameter sweeps, 7D Latin-hypercube screening, and local multiscale sensitivity evaluated recurrence, reachability, boundedness, and coefficient confounding. These calculations establish local nominal stability and finite-horizon behavior, not global hybrid stability or structural identifiability.

For synthetic parameter recovery, we generated ten independent realizations of noisy ΔΨm and ΔpH (independent Gaussian noise, standard deviations 2 mV and 0.02 pH units) under four protocols (baseline and pulses of leak, source capacity, and ATP-linked load). Seven parameters were estimated per realization without ground-truth initialization using a blind two-stage optimizer: seeded global differential evolution initialized by Latin-hypercube sampling over broad bounds, followed by derivative-free Nelder–Mead and Powell refinement and exact DOP853 trust-region reflective polishing (noise-floor criterion wMSR<2.0). In controller discrimination, the two-threshold relay was compared with an instantaneous sigmoid and a single-threshold relaxing controller,

_Equation in the reading PDF._

using identical plant equations, solver tolerances, and Gaussian noise across families. Five shared plant parameters and each controller's parameters were fitted blindly (no oracle starts) over broad bounds across five deterministic basins to n=128 calibration observations from two one-cycle transients (leak and source pulses) and scored without refitting on n=128 held-out observations across two protocols (a triangular source ramp and a mixed sequence) by Gaussian NLL and trajectory NRMSE. Structural-choice sensitivity evaluated a 5-cycle baseline and a 4-cycle held-out source ramp. Symmetric 3×3 cross-recovery repeated blind fitting and held-out scoring with synthetic truth generated by each family in turn. Unknown-q(0) scoring evaluated four in-band held-out cases (Δp(0)=172.52 mV, two protocols × q(0)∈{0,1}) under known, misspecified, marginalized, and cycle-0 prefix-selected initial commands.

### Common-start histories and pulse fragmentation

We compared the relay with two continuous controllers using the same balances. With p = Δp in mV, τ dq/dt = σ((172.5 + F(q − 0.5) − p)/k) − q, where σ denotes the logistic function. Relaxation used (F, k, τ) = (0 mV, 6 mV, 0.4 cycle) and smooth bistability used (42 mV, 3 mV, 0.05 cycle). Solving q(1 − q) = k/F at the static folds and setting F = 58.497197 mV aligned them with 155 and 190 mV. These fixed-parameter simulations are separate from the fitted comparisons in Fig. 5.

All primary arms began with ΔΨm = 135 mV, ΔpH = 37.5 mV/ZT (approximately 0.60954 pH units) and q = 1. We reversed two blocks of prescribed ATP load and pump multiplier, (0.180386, 1.867863) and (1.801861, 0.104256), over phases 0.05–0.30 and 0.30–0.55. The nominal programme then resumed without resets. Full-precision inputs selected for a relay match at phase 0.75 are provided in Supplementary Code and Data.

In the separate clamp test, each low or high arm received 140 or 205 mV during active intervals and 172.5 mV otherwise. One 0.060-cycle pulse followed a 0.225-cycle wait. Six 0.010-cycle pulses had five gaps of 0.045 cycle. Both patterns ended at 0.285 cycle. We held both coordinates at their initial values for 0.40 cycle while q evolved, released with source gain 0.6 and load 0.65, and measured Δp after 0.05 cycle. We subtracted the high-arm value from the low-arm value for each pattern.

We multiplied all clamped durations by 0.1, 0.3, 1, 3 and 10, retaining the release delay. The longest clamp lasted 6.85 normalized cycles, a mathematical stress test. We added τ = 0.01, 0.05 and 0.15 to 61 logarithmically spaced values from 0.004 to 0.5 cycle. For each τ and averaging level we simulated 1,000 independent tests with Gaussian endpoint errors of 2 mV and 0.02 pH units per arm, taking the maximum timing contrast across durations after adding noise. The relay used 64 noise batches. Supplementary Information describes selection, numerical checks and failures.

### Reversible controls and slow sweeps

With a = (Δp − 172.5 mV)/(32.5 mV), the direct control used u = a. The filtered control used 0.02 du/dt = a − u with u(0) = 0. Both obeyed dq/dt = (0.5 − q)/T + A(1 − q) − Bq, where A = 500σ[−60(u + 0.75)] and B = 500σ[60(u − 0.75)] per normalized cycle. At fixed Δp, u approaches a and the limiting command is (0.5/T + A)/(1/T + A + B). We chose T = 20 cycles to challenge specificity and varied it from 0.4 to 20. These controls have no biological calibration.

We varied the final midpoint hold alone from 0.04 to 100 cycles. Separate triangular clamps started at q = 1, held Δp at 140 mV for one cycle, then swept linearly to 205 mV and back. Each leg took 1 to 10,000 cycles. We integrated the ascending minus descending command over Δp. This area has units of mV because q is dimensionless. Supplementary Information derives its quasistatic limit and reports numerical checks.

### Prospective slow-state extension

A one-state, one-way extension tested whether an imposed slow coordinate could generate post-perturbation persistence. A latent state z∈[0,1] evolved with commitment time τz=2.5 cycles, separatrix θ=0.5, and quasistatic saddle-node threshold ucrit=0.25 under

_Equation in the reading PDF._

with positive invariance on [0,1] for all ures(t)≥0 and urec(t)≥0 without artificial clamping and with no feedback from the fast plant onto z. Increasing z attenuated cell-cycle phase modulation via μ=1−z, interpolating sc and Dc toward their cycle means (0.562 and 0.663), and blended the discrete relay into a derived midpoint-balancing continuous engagement qeff=(1−z)q+z qsteady (without attenuating maximal ETC source capacity). Both coupled trajectories and the 806-point recovery amplitude–duration scan were integrated using adaptive event-resolved DOP853 (rtol=10⁻¹⁰, atol=10⁻¹², maximum guard residual 1.11×10⁻¹⁶ V). Because bistability, coupling direction, and threshold are imposed assumptions, this extension provides a falsifiable protocol map rather than evidence for a biological slow state.

### Software and reproducibility

Simulations, analyses, figures, and manuscript packaging used Python 3.14.10 (https://www.python.org), NumPy 2.4.3 (https://numpy.org), SciPy 1.17.1 (https://scipy.org), Matplotlib 3.10.7 (https://matplotlib.org), Pillow 11.3.0 (https://python-pillow.org), python-docx 1.2.0 (https://python-docx.readthedocs.io), and pytest 9.0.2 (https://docs.pytest.org). The Supplementary Code and Data archive contains random seeds, software versions, numerical tables, figure generators and tests. OpenAI Codex assisted literature searches, implementation, numerical checks and manuscript drafting. Carbon assisted the computational review of continuous feedback. The pulse and mitotic demand simulations used Python 3.14.11. We generated the supplementary figures from simulation outputs.

## Data Availability

All numerical results in this study were generated by simulation. The Supplementary Code and Data archive contains the input schedules, trajectories, derived contrasts and source data for the figures. No new biological samples were collected.

## Code Availability

The Supplementary Code and Data archive includes the model, input schedules, simulations, numerical checks and figure data. The repository at https://github.com/Jorgelindo238/mitohysteresis contains the original model and the code for this revision.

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

## Acknowledgements

Figures 1 and 2 were created programmatically by the authors in Matplotlib as original vector schematics.

## Funding

This research received no specific external funding. Laurent Schwartz is supported by the NAOS Foundation (France).

## Author contributions

Author initials: Jorgelindo da Veiga Moreira (JdVM), Laurent Schwartz (LS), and Mario Jolicoeur (MJ). JdVM: Conceptualization, Methodology, Software, Formal analysis, Investigation, Visualization, Writing – original draft, Writing – review & editing. LS: Conceptualization, Writing – original draft, Writing – review & editing. MJ: Methodology, Software, Formal analysis, Validation, Writing – review & editing. JdVM designed the study, ran the simulations, and wrote the manuscript. LS reviewed the study and wrote parts of the manuscript. MJ reviewed the study and implemented the mathematical descriptions and control-theory aspects.

## Additional Information

### Competing interests

Jorgelindo da Veiga Moreira, Laurent Schwartz and Mario Jolicoeur declare no competing interests.
