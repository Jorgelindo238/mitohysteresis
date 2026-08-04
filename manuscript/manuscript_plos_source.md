# Mitochondrial energetic hysteresis as a candidate organizing principle for cell-cycle-conditioned bioenergetic control

Short title: Candidate mitochondrial energetic hysteresis

Jorgelindo da Veiga Moreira¹, Laurent Schwartz², Mario Jolicoeur¹

¹ Research Laboratory in Applied Metabolic Engineering, Department of Chemical Engineering, Polytechnique Montréal, Montréal, Québec, Canada

² Assistance Publique–Hôpitaux de Paris, Avenue Victoria, Paris, France

Corresponding author: Jorgelindo da Veiga Moreira

# Abstract

Mitochondria adjust their electrical potential and pH gradient as cells grow and divide. Whether this energetic response depends on the path taken to reach the current state, rather than only on the current cell-cycle phase, remains unknown. We tested whether a minimal feedback rule with different activation and deactivation thresholds is sufficient to generate such history dependence. The model followed mitochondrial membrane-potential magnitude (ΔΨm) and the pH difference across the inner membrane (ΔpH), whose voltage-equivalent sum gives protonmotive force (Δp). Under an illustrative cell-cycle input schedule, the system settled into a recurring, locally stable response. Within the threshold interval, identical Δp values retained different source commands according to previous state; matched simulations consequently developed a maximum Δp separation of 34.0 mV. Moderate increases in proton return were compensated by longer source engagement, whereas severe source loss prevented recovery to the upper threshold. Switching phase and timing changed when the imposed schedule changed. In held-out synthetic tests, the two-threshold model predicted ΔΨm and ΔpH trajectories better than fitted controllers without two-threshold memory. These results establish computational sufficiency, not biological existence: a compact electrochemical feedback rule can generate measurable energetic history dependence. Global stability, structural identifiability under partial observation, and biological robustness remain unresolved.

# Author Summary

Mitochondria are often compared with rechargeable batteries, but their behavior depends on how energy production and use are regulated over time. We used a simplified computer model to ask whether a mitochondrion could respond differently to the same energetic condition depending on how it arrived there. The model contains an on–off rule resembling a thermostat: energy production turns on below one boundary and turns off above a second boundary. Between them, the previous state is retained. This simple rule created a short-lived form of memory and produced different future trajectories from otherwise identical starting conditions. It also allowed the model to compensate for moderate increases in energy use by remaining active longer, while severe loss of production capacity prevented recovery. The timing of these changes depended on the imposed cell-cycle program and therefore cannot be assumed to be universal. An additional exploratory variable produced a slower, more persistent state, analogous to longer-term memory. Such persistence could help frame hypotheses about differentiation and cellular reprogramming, but it was built into the model and was not discovered in data. The work therefore identifies measurements that could test mitochondrial energetic memory without claiming that this mechanism has already been observed in cells.

# Introduction

Mitochondria convert redox free energy into a transmembrane electrochemical proton gradient. In the chemiosmotic framework, electron transport chain complexes I, III, and IV translocate protons from the matrix to the intermembrane space, and proton return through ATP synthase couples the stored free energy to ATP synthesis [1]. The resulting protonmotive force, Δp, comprises an electrical component, ΔΨm, and a pH-gradient or chemical component, ZTΔpH. Experiments and mechanistic models show that the partition between these contributions can vary while total Δp remains constrained [2]. A reduced description must therefore resolve ΔΨm and ΔpH separately before combining them into Δp.

Impedance spectra of isolated mitochondrial suspensions have been interpreted with an equivalent circuit containing an effective inner membrane capacitance [3]. This motivates a reduced control-theoretic plant in which a normalized ETC proton-pumping drive equivalent supplies the circuit analogue and inner membrane capacitance represents charge separation. Proton return through ATP synthase lowers Δp while coupling that free-energy transfer to ATP synthesis, whereas passive proton leak dissipates Δp without ATP production. In the reduced model, ΔpH follows a separate phenomenological balance representing proton buffering, redistribution, and counter-ion effects.

Cell-cycle progression changes both mitochondrial demand and regulation, but published measurements do not define a universal bioenergetic phase program. Mitochondrial hyperfusion near G1/S has been associated with increased membrane potential and ATP output in one mammalian system [4], whereas Cyclin B1–Cdk1-dependent respiratory activation has been reported during G2/M progression [5]. Mitotic DRP1 phosphorylation and the associated fission program add morphological context [6], and transient depolarization has been observed near telophase and cytokinesis in another system [7]. Quantitative measurements in cancer cells found substantial intercellular ΔΨm heterogeneity without a simple association with cell-cycle phase [8]. Increased ΔΨm, respiration, and oxidative capacity have also been associated with G1 progression [9]. In lymphocytic leukemia cells, early mitosis was accompanied by mitochondrial hyperpolarization but an approximately 50% decrease in mitochondrial ATP synthesis [10]. These differences require cell type, synchronization, nutrient environment, and measurement modality to be treated as part of the experimental definition. They motivate testing phase-conditioned source and load inputs, but do not determine their order, amplitude, or duration.

![Fig 1](plos_figures/Fig1.png)

**Fig 1. Illustrative phase-associated mitochondrial morphology used to contextualize the nominal computational schedule.** The schematic summarizes one experimentally motivated fusion–fission sequence across G1, G1/S, S/G2, and M [4–7]. It is a qualitative, system-dependent hypothesis rather than a quantitative or universal phase program. Morphology remains outside the electrochemical state vector, and no morphology-to-respiration transfer function is assumed.

Mitochondrial bioenergetic state can also feed back on cell-cycle progression. In budding yeast, reduced mitochondrial membrane potential delayed G1/S progression and restoration of potential rescued timing, supporting a retrograde bioenergetic signal [11]. Although the corresponding mammalian control architecture remains unresolved, this observation makes the direction of causality experimentally relevant: mitochondria may not merely respond to cell-cycle signals but may contribute to whether progression remains bioenergetically permissible.

History dependence is one mechanism that can separate activation from deactivation. A controller with one switching threshold is vulnerable to repeated switching near that threshold. A two-threshold relay instead activates the modeled ETC proton-pumping term when Δp falls below a lower threshold and deactivates it only after Δp rises above an upper threshold. Within the hysteresis band, the instantaneous Δp value does not determine the relay state; the direction of travel and preceding state are also required. Throughout this study, hysteresis denotes this relay property, distinct from irreversible injury or a thermodynamic phase transition.

Mitochondrial subsystems can exhibit hysteresis or bistability in other contexts. Coupled modeling and experiments have supported hysteretic transitions in mitochondrial permeability transition pore opening [12], and a mechanistic respiratory complex II model predicted bistable succinate oxidation and reactive oxygen species production [13]. These systems establish precedent for mitochondrial multistability and history dependence. The cell-cycle relay considered here is a distinct mechanistic hypothesis, evaluated through its dynamical consequences and controller-discriminating predictions.

This distinction matters because the principal observables are difficult to quantify. Potentiometric probes require calibration and correction for mitochondrial mass, probe redistribution, quenching, and plasma membrane potential [14]. Matrix pH reporters require in situ calibration and a defined intermembrane-space or cytosolic reference. Δp is calculated from temporally aligned ΔΨm and ΔpH rather than measured as an independent channel. Oxygen consumption rate (OCR), ATP synthesis rate, and proton translocation flux are related but not interchangeable. Experimental model discrimination therefore requires explicit separation of measured observables, derived quantities, latent states, imposed inputs, and adjustable parameters.

Detailed mitochondrial models enforce mass, charge, substrate, redox, and thermodynamic constraints across oxidative phosphorylation [15]. Here, a minimal hybrid control model retains the two physical contributions to Δp and supports event-resolved stability, perturbation, coefficient-identifiability, forcing-scenario, and model-discrimination analyses. The phase-conditioned inputs are prescribed computational scenarios, not inferred biological programs. This reduced structure yields a specific falsification criterion: under protocols that resolve both directed crossings, failure of a fitted relay model to recover distinct activation and deactivation thresholds would falsify this relay implementation.

![Fig 2](plos_figures/Fig2.png)

**Fig 2. Minimal electrochemical control model for mitochondrial energetic hysteresis.** A normalized cell-cycle coordinate prescribes dimensionless ETC-source-gain sc and ATP-linked proton-return-load Dc factors; the fusion–fission sequence provides qualitative context but is not a model state. The latent relay q commands the regulated part of one modeled ETC proton-source term: it activates when inactive and Δp≤pon, deactivates when active and Δp≥poff, and otherwise retains its preceding value. The plant resolves positive inner-membrane-potential magnitude ΔΨm and matrix-minus-intermembrane-space ΔpH; their sum Δp=ΔΨm+ZTΔpH closes the feedback loop. The schematic shows the nominal a(t)=1 protocol; declared perturbations multiply the source by an external scale a(t), omitted from the boxes for clarity. A fixed normalized residual-source term b0=0.05 remains inside jpump when q=0. This is a high-contrast modeling convention, not an estimate that physiological ETC activity falls to 5%. The capacitor symbol denotes charge separation, whereas τΨ and τH are coarse-grained phase-envelope response scales in normalized cycle units, not measured membrane or proton-buffering relaxation constants. The j terms are dimensionless drive/return equivalents rather than electrical currents or calibrated molar proton fluxes. The seven adjustable parameters are τΨ, τH, gL, gATP, kc, pon, and poff; b0, source allocation fΨ, PMF-inhibition scale Δprev, and reference voltage V0 are fixed structural conventions examined by sensitivity analyses. Here [x]+=max(x,0), and reverse transport is not represented.

We tested whether a seven-parameter reduced plant with two Δp thresholds supports a recurrent PMF build-up–dissipation response, whether increased relay-on occupancy offsets moderate proton return until upper-threshold reachability is lost, whether the nominal fixed-phase response is locally stable, which conclusions survive alternative imposed phase schedules, and whether designed perturbations distinguish the relay from memoryless or single-threshold controllers.

# Results

## A minimal electrochemical model generated a recurring two-switch response

The fast state vector comprised the positive magnitude of the mitochondrial inner membrane potential, ΔΨm, and the matrix-minus-intermembrane-space pH difference, ΔpH. At 310 K, the Nernst conversion was 61.5 mV per pH unit, and the positive protonmotive-force magnitude was Δp=ΔΨm+ZTΔpH. A normalized ETC proton-source term increased both components, whereas ATP-synthase-associated return and passive leak decreased them. The nominal source law included a fixed residual-source term b0=0.05 within jpump, so q=0 removed the regulated contribution but not the complete modeled source. This value creates a high-contrast command state in normalized units and is not a physiological estimate of residual ETC activity. The nominal computational schedule prescribed phase-conditioned ETC-source gain and ATP-linked proton-return load. Morphology supplied qualitative context only and did not determine either input.

The event-resolved fixed-phase solution was bounded and recurrent (Fig 3). Mean ΔΨm was 134.64 mV, spanning 118.82–150.50 mV. Mean ΔpH was 0.615, spanning 0.588–0.642. Their combination produced a mean Δp of 172.49 mV and a 155.00–190.00 mV range. The relay switched twice and occupied q=1 for 34.9% of the normalized cycle. Resolving both components was necessary because ΔΨm and the pH-gradient contribution changed concurrently while only their sum triggered the relay.

![Fig 3](plos_figures/Fig3.png)

**Fig 3. Prescribed inputs and the event-resolved recurring electrochemical response.** (A) Normalized ETC-source-gain sc and ATP-linked proton-return-load Dc inputs. (B) ΔΨm and matrix-minus-intermembrane-space ΔpH, displayed on independent axes; visual proximity of the traces does not imply numerical equivalence. (C) Derived Δp, lower and upper thresholds, and root-localized directed switching events. (D) Latent relay command q and normalized jpump, including the fixed b0=0.05 term when q=0. Background bands delimit the imposed G1, G1/S, S/G2, and M intervals.

Phase averages reflected the imposed scenario. Mean Δp was 177.51 mV in G1, 186.13 mV in G1/S, 171.25 mV in S/G2, and 158.47 mV in M. The q=1 fractions were 100.0%, 8.5%, 0%, and 43.0%, respectively. Mean jpump remained nonzero during q=0 because the residual-source term is part of the source law. These phase values are conditional synthetic outputs, not calibration targets or universal mammalian constants.

The event-localized periodic-point calculation reduced the maximum scaled one-cycle residual to 8.07×10−15. Along that solution, the weighted balance

$$
\frac{\tau_{\Psi}}{V_0}\frac{d\Delta\Psi_m}{dt}
+
\frac{\tau_H}{V_0}\frac{d\left(Z_T\Delta pH\right)}{dt}
=j_{\mathrm{pump}}-j_{\mathrm{return}}
$$

held with a maximum absolute residual of 5.55×10−17. This identity verifies internal normalized flux bookkeeping. It does not validate the component-allocation fractions, which remain a phenomenological closure assumption.

## Switching time and phase assignment depended on the imposed forcing schedule

We compared the nominal computational schedule with constant forcing, a permutation of the four phase-specific input segments, G2/M source activation, a stronger late-M depolarizing segment, and two alternative phase-duration schedules. Whenever a guard was crossed, event localization recovered the corresponding threshold to numerical precision. Each of the six periodically forced schedules admitted a root-refined period-one response, with a maximum one-cycle state-closure error of 4.44×10−16. Their mean Δp values spanned 172.49–173.14 mV and their q=1 fractions spanned 32.5–35.4%, but these similar cycle means concealed different event order, timing, phase assignment, duty, and component waveforms.

The nominal schedule, G2/M-source-activation, late-M-depolarization, and both phase-duration scenarios retained a rising upper-threshold crossing followed by a falling lower-threshold crossing. Their phase assignments nevertheless differed: the first event occurred in G1/S for the nominal, late-M, and short-G1 schedules, but in G1 for the G2/M-activation and long-G1 schedules; the second event occurred in M in all five. The phase-permuted schedule instead produced a falling lower-threshold crossing in G1/S followed by a rising upper-threshold crossing in S/G2. Under constant forcing, the relay–plant subsystem converged to a guard-to-guard autonomous cycle with the rising-off–falling-on itinerary and a natural period of 1.0900007 normalized time units, rather than a response locked to the arbitrary unit cell-cycle coordinate. All seven recurrent responses contained one crossing of each directed guard, so event count was invariant within this tested set. Thus, directed threshold logic and exact guard satisfaction are properties of the hybrid mechanism, whereas entrainment, event order, event phase, duty, and electrochemical waveform are contingent on the imposed input schedule.

## A two-threshold relay made the modeled proton-pumping command history dependent

The controller activated the modeled ETC proton-pumping term by switching q to 1 when Δp fell to 155 mV and deactivated it by switching q to 0 when Δp reached 190 mV. Between these thresholds, Δp alone did not specify the command; the preceding relay state was retained. This prescribed two-threshold rule is the only source of hysteresis in the fast model (Fig 2 and Materials and methods).

The phase-resolved summaries made the conditional differences explicit (Fig 4). Mean ΔΨm was 139.2, 147.0, 133.5, and 122.0 mV across G1, G1/S, S/G2, and M; mean ΔpH was 0.622, 0.636, 0.614, and 0.594. These means generated the corresponding Δp values reported above, while within-phase ranges crossed some phase boundaries. The relay command could not be reconstructed from an instantaneous Δp value inside the 155–190 mV band because q retained its preceding state. Fig 4D also separates q from jpump: the fixed residual-source term preserves a small modeled source when q=0.

![Fig 4](plos_figures/Fig4.png)

**Fig 4. Phase-resolved outputs and relay engagement under the nominal computational schedule.** (A–C) Symbols show within-phase means and whiskers show minimum-to-maximum ranges for ΔΨm, matrix-minus-intermembrane-space ΔpH, and derived Δp. (D) Bars use the left axis for the q=1 fraction, whereas points use the right axis for mean jpump; their vertical proximity has no quantitative meaning. The fixed normalized residual-source term keeps jpump above zero when q=0. All values are conditional on the prescribed input schedule and nominal parameters; phase labels do not imply four non-overlapping biological states.

Hysteresis enters the fast model through the prescribed two-threshold control law. The numerical result shows that the electrochemical plant traverses both thresholds and sustains a bounded PMF build-up–dissipation response under the phase-linked scenario. Experimental support requires distinct activation and deactivation thresholds under controlled, reversible protocols, together with exclusion of delayed equilibration and toxicity as alternative sources of apparent history dependence.

The defining consequence was isolated without changing the continuous state or forcing (Fig 5A,B). Two simulations began inside the hysteresis band with identical ΔΨm=135 mV, ΔpH=0.6095, phase, inputs, and parameters, but with the two admissible relay histories q(0)=0 and q(0)=1. Their derived Δp trajectories separated by as much as 34.0 mV before subsequent threshold crossings reset the command. This matched-state calculation demonstrates rapid history dependence generated by the relay itself rather than by a hidden change in the electrochemical state.

## Event-resolved return-map and saltation analyses supported local asymptotic stability of the nominal fixed-phase response

The periodic point was computed with adaptive DOP853 integration and root-localized relay events. At G1 onset, the state was ΔΨm=126.075 mV and ΔpH=0.599957 with q=1; the maximum scaled fixed-point residual was 8.07×10−15. The nominal itinerary contained a transverse q:1→0 crossing at cycle phase 0.262706 in G1/S and a transverse q:0→1 crossing at phase 0.913852 in M. The maximum absolute guard residual was 2.78×10−17 V, and the minimum dwell time was 0.0861 cycle.

Central differentiation of the event-localized fixed-phase return map gave multipliers 0.561680 and 0.849609. Independently, continuous variational propagation combined with identity-reset saltation matrices gave the same multipliers. The two Jacobian matrices differed by 1.34×10−9 in infinity norm, and the result was stable across three finite-difference scales. Because both multiplier moduli were below one, these calculations support local asymptotic stability of the fixed point of the periodically forced, phase-zero map while the transverse two-event itinerary is retained [16]. The autonomous clock phase is not a state of this return map, so an autonomous time-shift-neutral multiplier is deliberately excluded. This local result neither proves global attraction nor excludes grazing, border-collision, or alternative-itinerary behavior elsewhere in parameter space.

An exploratory event-resolved threshold-width response scan varied poff−pon from 5 to 130 mV at a fixed 172.5-mV midpoint. Seventeen directional samples, including a duplicated nominal sample, were seeded outward from the 35-mV response. Three scan records—two unique widths because the nominal record was duplicated—refined to two-switch fixed points, one refined to a multi-switch fixed point, and three refined to continuously engaged fixed points. Ten attempted roots did not meet the period-one criterion; two of those sampled trajectories retained two switches and eight had nonstandard or non-period-one itineraries. Itinerary-change candidates were bracketed over 20–25, 15–20, 10–15, 40–45, and 70–85 mV, depending on scan direction and phase-zero relay state. These bounded samples are a response scan, not bifurcation or branch-continuation evidence, and do not establish bifurcation type, uniqueness, or global structure.

## Moderate proton return increased relay-on occupancy, whereas severe ETC-source reduction abolished upper-threshold reachability

Moderate perturbations changed how long q remained at 1 without abolishing the recurring response. Increasing proton leak by 80% raised the relay-on duty cycle from 0.349 to 0.462 while preserving two switches and a mean Δp of 172.32 mV. Increasing the ATP-linked proton-return load by 30% produced a similar increase to 0.454 and a mean Δp of 172.24 mV. In the model, a larger total proton-return term was offset by a longer regulated-source interval.

Reducing the normalized ETC-source scale to 60% preserved two switches. The mean modeled ETC proton-source term decreased, but mean Δp remained 173.31 mV because the relay adjusted event timing while the imposed program continued to modulate load. Compensation persisted at this scale but was lost after the stronger source reduction.

At 30% of the nominal ETC-source scale, the relay remained at q=1 for the entire cycle, switching disappeared, and the Δp range contracted to 158.64–163.39 mV with a mean of 161.85 mV. Even a continuously active regulated-source command left the upper-threshold reachability margin at −26.61 mV relative to the 190-mV deactivation boundary. Loss of switching therefore reports insufficient normalized source drive to reach the upper threshold; its biological interpretation would require concurrent corrected OCR, viability, and cell-state measurements.

## A finite-horizon parameter-ensemble screen preserved outputs within prespecified numerical bounds

We sampled 128 independent parameter sets around the nominal parameter vector. The five kinetic parameters varied independently by ±20%, threshold width varied by ±20%, and the threshold pair received a common shift of ±5 mV. After seven prescribed cycles, the final cycle of all 128 simulations remained within broad screening windows: ΔΨm 80–200 mV, ΔpH 0.1–1.2, Δp 120–230 mV, and no more than six switches.

None of the 128 draws violated the selected numerical bounds. This finite-horizon screen did not test recurrence, local stability, or alternative asymptotic itineraries and does not establish biological robustness: the sampling distribution was chosen for numerical stress testing, the limits were permissive, and the accepted fraction carries no population interpretation. Population-level inference requires calibrated hierarchical parameter distributions and explicit measurement-error models.

## Conditional coefficient identifiability and noisy synthetic recovery exposed the inference boundary

Under four persistently exciting synthetic protocols, multiscale numerical sensitivity matrices for the seven adjustable parameters retained full rank, but their condition numbers ranged from 626 to 2,956 and the threshold-sensitivity directions changed with finite-difference scale. The calculation was therefore ill-conditioned and scale-sensitive; full numerical rank alone did not imply precise practical inference. Conditional algebraic analysis separately expressed the electrical and chemical equations as four-column linear designs that included the known b0=0.05 contribution in the source regressor. Conditional on the complete q(t) itinerary, known phase-conditioned inputs and protocol scale, and fixed b0, fΨ, V0, and Δprev, both designs had rank 4. Their condition numbers were 20.57 and 64.43, respectively, and they recovered τΨ, τH, gL, gATP, and kc to numerical precision. Directed event roots recovered the 155- and 190-mV thresholds.

This establishes conditional uniqueness of lumped coefficients, not structural identifiability of the partially observed hybrid model. The result fails when q(t) is ambiguous, one directed crossing is absent, the forcing lacks persistent excitation, or b0, fΨ, V0, or Δprev is unknown. Under a correctly specified synthetic observation model with independent 2-mV ΔΨm and 0.02-unit ΔpH noise, all ten optimization replicates converged. Median absolute relative errors were 6.15% for τΨ, 10.85% for τH, 32.31% for gL, 8.92% for gATP, 14.80% for kc, 1.79% for pon, and 1.16% for poff. The reported 5th–95th percentile ranges are descriptive order statistics across ten Monte Carlo realizations, not confidence intervals. Thus, even this favorable synthetic design left some kinetic directions weakly constrained. The recovery experiment establishes only protocol- and model-conditional recoverability under its stated noise and initialization assumptions [17,18].

## Held-out synthetic protocols favored the generating relay over fitted memoryless controllers

The two-threshold relay, a memoryless sigmoid, and a smooth single-threshold controller with finite relaxation were jointly fitted with the same five plant nuisance parameters. Calibration used two noisy one-cycle synthetic transients conditioned on their observed initial ΔΨm and ΔpH and, where applicable, the initial controller state. Each family received five deterministic starts over the declared broad bounds and identical integration settings; synthetic truth was generated with tighter tolerances. Every selected fit satisfied the optimizer termination criteria. The fixed normalized residual-source coefficient was b0=0.05 in the generating model and every candidate family. These are bounded local fits rather than evidence of a global optimum.

Models were ranked on two held-out protocols by observation-level Gaussian negative log likelihood under independent 2-mV ΔΨm and 0.02-unit ΔpH noise. Under the held-out source-decrease-and-recovery protocol, the three fitted controllers produced visibly distinct predictions in both calibrated measurement channels (Fig 5C,D). Across both held-out protocols, the relay had a total NLL of −460.34 and a mean trajectory NRMSE of 0.0272. The finite-relaxation family ranked second, with an NLL increase of 1212.61, or 9.47 per held-out observation, and an NRMSE of 0.328. The memoryless sigmoid had an NLL increase of 1835.62, or 14.34 per observation, and an NRMSE of 0.409. Unmatched-event counts of 2, 10, and 12, respectively, were retained only as diagnostics and did not contribute to ranking. Refining solver tolerances, maximum internal step, and output density preserved the family order; the largest reference-to-tight change in total NLL was 0.140 and the largest change in mean NRMSE was 8.72×10−6. Boundary-adjacent fitted coefficients reinforce that the comparison is conditional on the declared families and bounds.

The ideal instantaneous single-threshold comparator was not ranked. Direct coupling of that discontinuous memoryless map to the plant creates a sliding/chattering singularity, so it was retained only as a static diagnostic rather than assigned a solver-dependent likelihood. The held-out result therefore establishes recovery of the generating relay only within this synthetic, observed-initial-state-conditional design; it is not evidence that biological mitochondria implement a relay.

![Fig 5](plos_figures/Fig5.png)

**Fig 5. A compact electrochemical relay is sufficient to generate rapid history dependence and controller-specific measurable trajectories.** (A) A quasistatic Δp sweep shows distinct activation and deactivation thresholds; within the shaded band, the same Δp is compatible with q=0 or q=1 according to the preceding trajectory. (B) Simulations initialized with identical ΔΨm=135 mV, ΔpH=0.6095, phase, forcing, and parameters, but different admissible q(0), develop a 34.0-mV maximum Δp separation before threshold crossings reset the command. (C,D) Under a held-out source-decrease-and-recovery protocol, the refitted relay, finite-relaxation, and memoryless-sigmoid families predict distinct ΔΨm and ΔpH trajectories; points are relay-generated synthetic observations with 2-mV and 0.02-pH-unit noise. These calculations establish computational sufficiency and experimentally distinguishable predictions, not biological relay existence.

## Structural choices materially affected the predicted trajectories

Prespecified structural alternatives varied electrical allocation, Δprev, phase boundaries, source-program amplitude, return-law form, and the fixed residual-source term. Electrical allocation and pump-reversal scale produced the largest trajectory changes in the analyzed set; trajectory NRMSE reached 0.8590 for the low-electrical-allocation baseline alternative. Residual-source choices also changed trajectories and switching itineraries. Under baseline forcing, b0=0.25 reduced the simulated event count from 10 to 5 over the analyzed interval, and b0=0.50 eliminated switching; under the held-out source triangle, the corresponding event counts were 5 and 2 rather than 8. Thus, the nominal b0=0.05 high-contrast convention materially influences the relay trajectory. Modest phase-boundary or forcing-amplitude shifts were smaller near the nominal response. The tested nonlinear return laws remained local alternatives rather than validated mechanisms: proton leak can be non-ohmic, so a proportional leak law is only an operating-range approximation [19]. Apparent robustness to adjustable-parameter perturbations therefore does not remove dependence on fΨ, Δprev, b0, or the return-law form; these choices require calibration, nested comparison, or explicit uncertainty analysis before biological parameter interpretation.

## An imposed slow-state extension generated protocol-dependent persistence and reversal

To separate rapid relay memory from a possible slower form of persistence, we coupled the fast plant one way to a single latent state z (Fig 6). A restriction pulse moved z above the imposed basin boundary and attenuated the phase-conditioned waveform. After withdrawal, a short recovery pulse ended above z=0.5 and did not restore the recurring response, whereas a longer pulse crossed below z=0.5 and restored it. In the amplitude–duration scan, 194 of 806 recovery protocols returned below the boundary after eight unforced cycles. These outcomes follow from the assumed bistable landscape and one-way coupling; they show that one additional slow coordinate is computationally sufficient to generate protocol-dependent energetic-state persistence and reversal, but they do not identify such a state in mitochondria.

![Fig 6](plos_figures/Fig6.png)

**Fig 6. An imposed slow-state extension generates protocol-dependent persistence and reversal.** (A) Restriction and recovery inputs in normalized model coordinates. (B) Latent slow state z and its imposed zero-input basin boundary. (C) Derived Δp relative to the fast-relay thresholds. (D) Per-cycle spans of ΔΨm, ΔpH, and Δp normalized to the pre-pulse baseline. Short and long recovery protocols end in different basins by construction; the panel is a prospective protocol map, not evidence for a biological slow state.

# Discussion

Here, mitochondrial energetic hysteresis denotes a prescribed two-threshold relay that modulates the regulated part of one normalized ETC proton-source contribution. The minimal plant resolves the electrical and pH-gradient contributions to protonmotive force, generates a recurrent response to a synthetic phase-conditioned input, increases relay engagement when modeled proton return increases moderately, and loses upper-threshold reachability after severe source reduction. Event-localized stability analysis, alternative forcing scenarios, and synthetic controller comparison define what follows from this construction while leaving its biological existence unresolved.

Previous experiments established complementary forms of cell-cycle–bioenergetic coupling. Schieke and colleagues associated G1 progression with increases in mitochondrial membrane potential, respiration, and oxidative capacity [9], whereas Kang and colleagues resolved mitotic ΔΨm dynamics at single-cell scale and used an electrical-circuit model to infer reduced mitochondrial ATP synthesis during early mitosis [10]. The present model neither reproduces nor generalizes those cell-specific measurements. Its distinct contribution is an explicit two-threshold feedback hypothesis acting on total Δp while resolving ΔΨm and ΔpH separately: within the hysteresis band, identical Δp values can retain different ETC-source commands according to their preceding state. This construction yields directed threshold-crossing and switching-order predictions for comparison with memoryless and finite-relaxation controllers. Those predictions remain computational and require calibrated, phase-resolved testing.

The central dynamical result is the feasibility of relay history dependence in a two-state electrochemical model. Unlike a periodically forced waveform without memory, the relay permits two values of the latent high-gain ETC-source command at the same Δp within pon<Δp<poff; prior command state resolves the ambiguity. Experimental validation must therefore reconstruct ascending and descending Δp trajectories and estimate separate activation and deactivation thresholds, rather than infer hysteresis from phase delay alone.

Separating ΔΨm from ΔpH remains essential because total Δp cannot identify how its electrical and chemical contributions are partitioned. The fractions u=ΔΨm/Δp and 1−u=ZTΔpH/Δp are dimensionless and sum to one [2]. The related ratio h=Δp/ΔΨm=1+ZTΔpH/ΔΨm is an inverse-composition index, not power, work, respiratory capacity, or proton-pumping flux. It becomes ill-conditioned as ΔΨm approaches zero and contains no independent information beyond ΔΨm and ΔpH.

The circuit analogy is limited. Charge separation across the inner membrane is capacitive, but τΨ and τH in this normalized model are coarse-grained phase-envelope response scales that also absorb unresolved buffering, counter-ion movement, transport, and reporter-averaging effects. They are not measurements of membrane capacitance or rapid physical relaxation. The weighted flux identity verifies bookkeeping, whereas fΨ and proportional return allocation are closure assumptions. The linear proton-leak term is also a local approximation because mitochondrial proton conductance can be non-ohmic [19]. These choices must not be interpreted as established mechanisms, and detailed oxidative-phosphorylation models remain necessary when mass, charge, substrate, redox, or thermodynamic constraints determine the question [15].

The matching fixed-phase return-map and saltation matrices provide consistent numerical evidence for local asymptotic stability of the nominal transverse two-event fixed point. The multipliers 0.562 and 0.850 are hybrid linearization results for the stated equations and numerical parameter values, not evidence of global stability. Because the cell-cycle coordinate is an imposed periodic input rather than an autonomous clock state, the map excludes an autonomous neutral time-shift direction. The 17-point threshold-width analysis is only an exploratory response scan: unresolved roots, direction dependence, and phase-zero relay-state dependence preclude claims about bifurcation type, uniqueness, branch topology, or basins [16].

The perturbation results distinguish modeled compensation from loss of reachability. Increased proton leak or ATP-linked proton return can leave mean Δp nearly unchanged because q=1 persists longer. A near-nominal mean Δp therefore does not imply unchanged source, ATP-synthase-associated, and leak contributions. Under severe source reduction, persistent q=1 and a negative upper-threshold margin indicate that the modeled source cannot restore Δp to the deactivation threshold. This is a model classification, not a diagnosis of mitochondrial failure.

Conditional coefficient identifiability has a precise boundary. Given the q(t) itinerary, phase-conditioned inputs, protocol source scale, b0, fΨ, V0, and Δprev, full-rank electrical and chemical regressions can recover the kinetic coefficients, and directed crossings identify the thresholds. Without those conditions, the seven parameters are not proven structurally identifiable from ΔΨm and ΔpH alone. The multiscale sensitivity calculation was markedly ill-conditioned, and noisy recovery was appreciably weaker for gL and kc than for the thresholds. These synthetic results show that the proposed protocols contain information, but not that all parameters will be estimated precisely in the presence of reporter calibration errors, biological heterogeneity, uncertain inputs, or structural mismatch [17,18]. The effects of electrical allocation, reversal PMF, and basal-source assumptions further argue for nested model comparison rather than treating fixed conventions as known biology.

The controller-family comparison addresses a narrower question. Refitting the five plant nuisance parameters in every family avoids granting non-relay candidates the generating plant values, and Gaussian held-out likelihood ties ranking to the stated observation noise rather than to an arbitrary event penalty. Nevertheless, the result remains conditional on relay-generated data, two observed-initial-state calibration transients, fixed b0=0.05 and other structural constants, bounded local multistart optimization, and independent Gaussian errors. Five starts and wider phenomenological bounds preserved the ranking, but the best finite-relaxation fit approached a no-load, no-phase-gain boundary and the sigmoid selected a steep boundary-adjacent slope. The calculation therefore demonstrates recoverability of the generating family within this synthetic design, not relay specificity under biological heterogeneity or model misspecification. Because q is latent, an experimental analysis would also need to estimate or marginalize the initial controller state rather than treat it as observed. Event discrepancies are useful mechanistic diagnostics but were deliberately excluded from the likelihood ranking.

The explicit observation contract is therefore essential. Quantitative ΔΨm inference requires a calibrated potentiometric-probe model that accounts for plasma-membrane potential, mitochondrial mass, probe redistribution, binding, background, and quenching [14,20]. ΔpH requires contemporaneously calibrated matrix and intermembrane-space reporters; cytosolic pH is not automatically an IMS substitute [21,22]. Corrected OCR informs the ETC-source flux only through an experiment-specific H+/O2 scale and cannot be equated with q or ATP synthesis [23–25]. Δp is derived from ΔΨm and ΔpH and is not an independent measurement channel.

The phase-conditioned source and load functions are inputs rather than discovered biology. Hyperfusion near G1/S, G2/M respiratory activation, early-mitotic hyperpolarization accompanied by reduced ATP synthesis, late-mitotic depolarization, and phase-independent ΔΨm heterogeneity have all been reported in distinct systems [4–10]. The scenario analysis accordingly showed that the nominal off–on sequence survived several amplitude and duration variants, while phase permutation reversed the within-cycle event order and constant forcing generated an autonomous period not locked to the cell-cycle coordinate. Threshold logic is part of the controller; entrainment, event phase, order, timing, duty, and waveform are input contingent. Experimental applications must estimate phase-aligned inputs independently and keep them fixed during controller comparison.

The one-coordinate slow construction in Fig 6 is deliberately prospective. Its bistability and inputs are imposed, it receives no energetic feedback from the fast plant, and it has no identified observation map. It therefore illustrates a testable model class and contributes no evidence to the fast-relay result.

Accordingly, the present contribution is a computational sufficiency and synthetic-comparison study. A direct experimental test would compare held-out likelihoods for calibrated ΔΨm and paired-compartment ΔpH after every candidate family refits shared plant parameters. Corrected OCR and directed switching patterns would provide independent mechanistic checks rather than ad hoc terms in the ranking score.

# Conclusion

Together, the simulations show that a minimal model retaining ΔΨm and ΔpH can generate mitochondrial energetic history dependence through one two-threshold feedback rule. Its central testable prediction is that, within the threshold interval, the same Δp can lead to different subsequent trajectories because the preceding source state is retained. Moderate proton return was compensated by longer source engagement, whereas severe source loss prevented recovery; switching phase and timing depended on the imposed cell-cycle schedule rather than following a universal program. Held-out synthetic trajectories distinguished the two-threshold mechanism from fitted controllers without the same memory structure. These results define a measurable computational hypothesis while keeping the observation channels, imposed inputs, and latent controller state distinct. The current evidence is computational. Formal hybrid stability and structural identifiability require further mathematical analysis and biological robustness.

# Materials and methods

## Scope and observation contract

The fast model is a deterministic hybrid system with two continuous states, the positive magnitude of the inner-membrane potential ΔΨm and the matrix-minus-intermembrane-space pH difference ΔpH, and one binary command q. Time is normalized to a prescribed cell-cycle scenario; the response constants therefore describe phase-envelope dynamics rather than physical membrane charging. The flux terms are normalized drive equivalents, not calibrated electrical or molar currents. Geometry, cristae structure, adenine nucleotides, oxygen, redox state, calcium, reactive oxygen species, growth, and differentiation are outside the state vector. No parameter was fitted to biological data.

**Table 1. Experimental status and operationalization of the principal model quantities.**

| Quantity | Status and nominal value | Operational meaning |
|---|---|---|
| ΔΨm, ΔpH | Model states; initialized at 135 mV and 0.6095 pH units | Calibrate a potentiometric probe and temporally aligned matrix and intermembrane-space pH reporters; control for probe redistribution, quenching, mitochondrial mass, and plasma-membrane potential |
| Δp, h | Derived; Δp=ΔΨm+ZTΔpH, h=Δp/ΔΨm | Compute from paired states; h is a descriptive PMF-to-voltage ratio, not power, flux, or respiratory capacity |
| q | Latent relay command, 0 or 1 | Infer from joint trajectories and threshold events; oxygen consumption can constrain the source term but does not directly measure q |
| sc, Dc | Prescribed dimensionless inputs | Phase-conditioned ETC-source gain and ATP-linked proton return; replace with independently measured covariates in experimental applications |
| τΨ, τH | Adjustable; 2.00 and 5.40 cycles | Coarse-grained electrical and chemical response scales |
| gL, gATP, kc | Adjustable; 0.22, 0.82, 0.50 | Leak return, ATP-linked return, and source-gain coefficients |
| pon, poff | Adjustable; 155 and 190 mV | Direction-specific activation and deactivation thresholds |
| b0, fΨ, Δprev, V0 | Fixed; 0.05, 0.78, 240 mV, 1 V | Residual source fraction, source allocation, back-pressure scale, and voltage normalization; structural conventions rather than fitted biological constants |

At T=310 K, the Nernst voltage per pH unit and the reported outputs were

$$
Z_T=\frac{2.303RT}{F}=0.0615\ {\rm V},\qquad
\Delta p=\Delta\Psi_m+Z_T\Delta pH,\qquad
h=\frac{\Delta p}{\Delta\Psi_m}.
$$

The states are not raw fluorescence signals. Quantitative use requires in situ probe calibration, explicit background and mass corrections, and paired compartment-specific pH measurements; cytosolic pH is an acceptable proxy for intermembrane-space pH only after protocol-specific validation. Δp is derived from the two calibrated channels and is not a third independent measurement.

## Fast electrochemical model and relay

The modeled ETC source was opposed by ATP-linked and leak returns:

$$
j_{\rm pump}=\left[b_0+(1-b_0)q(1+k_cs_c)\right]
\left[1-\frac{\Delta p}{\Delta p_{\rm rev}}\right]_+,\qquad
j_{\rm return}=(g_{ATP}D_c+g_L)\frac{\Delta p}{V_0}.
$$

Writing eΨ=ΔΨm/Δp, eH=ZTΔpH/Δp, and clipping both shares to [0,1], the balance equations were

$$
\tau_\Psi\dot{\Delta\Psi}_m
 =V_0\!\left(f_\Psi j_{\rm pump}-e_\Psi j_{\rm return}\right),\qquad
\tau_H Z_T\dot{\Delta pH}
 =V_0\!\left[(1-f_\Psi)j_{\rm pump}-e_Hj_{\rm return}\right].
$$

The relay supplied the only fast memory:

$$
q^+=
\begin{cases}
1,&q^-=0\ \text{and}\ \Delta p\le p_{on},\\
0,&q^-=1\ \text{and}\ \Delta p\ge p_{off},\\
q^-,&\text{otherwise}.
\end{cases}
$$

Thus, for pon<Δp<poff, the same continuous state admits either command according to the preceding trajectory. The nominal schedule divided a normalized cycle into G1, G1/S, S/G2, and M intervals [0,0.31), [0.31,0.46), [0.46,0.83), and [0.83,1]. Within each interval, sc and Dc were linearly interpolated between declared endpoints. These inputs are synthetic forcing scenarios, not universal measurements of cell-cycle phases.

Continuous segments were integrated with DOP853 (rtol=10⁻¹⁰, atol=10⁻¹²); forcing boundaries and relay crossings were located as separate events and output was sampled at 1,200 intervals per cycle. Simulations used 12 cycles unless stated otherwise, with convergence assessed over consecutive final cycles; perturbation summaries used cycle 16. Source-capacity loss, leak increase, and ATP-return changes were imposed independently; a boundedness screen sampled 128 parameter sets uniformly over prespecified ranges.

## Stability, inference, and controller comparison

Local recurrence was assessed on the fixed-phase Poincaré map. Event derivatives used the saltation matrix

$$
S=I+\frac{(f^+-f^-)n^\mathsf{T}}{n^\mathsf{T}f^-+\partial h_e/\partial t},
\qquad h_e(x,t)=\Delta p(x)-p_{\rm threshold}.
$$

The dominant return-map multiplier was calculated by centered finite differences and checked against the product of continuous variational flows and saltation matrices. Threshold-width continuation, one-parameter sweeps, Latin-hypercube screening, and local multiscale sensitivity evaluated recurrence, reachability, boundedness, and coefficient confounding. These calculations establish local nominal behavior and finite-horizon robustness, not global hybrid stability or structural identifiability.

Synthetic recovery used noisy ΔΨm and ΔpH observations generated by the nominal relay (standard deviations 2 mV and 0.02 pH units). Seven parameters were estimated by bounded least squares from four training protocols and evaluated without refitting on held-out source, leak, and demand protocols. Twenty-four multistart fits used fixed seeds. The relay was compared with a memoryless sigmoid and a single-threshold relaxing controller,

$$
q_{\rm sig}=\left[1+\exp\!\left(\frac{\Delta p-p_c}{s_p}\right)\right]^{-1},
\qquad
\tau_q\dot q=q_{\rm sig}-q,
$$

using identical plant equations, solver tolerances, training observations, and held-out scoring. Aggregate negative log likelihood and normalized root-mean-square error were reported. A matched-history experiment initialized identical continuous states inside the hysteresis band with q(0)=0 or q(0)=1; any pre-switch separation then arose solely from relay memory.

## Prospective slow-state extension

A one-state, one-way extension was used only to ask whether a slower imposed memory could generate post-perturbation persistence. A latent state z∈[0,1] attenuated source capacity and followed

$$
\tau_z\dot z=z(1-z)(z-\theta)+u(t),
$$

with the fast model unable to feed back onto z. Restriction amplitude and duration were scanned, followed by washout and short or long recovery. Because bistability, coupling direction, and the threshold are imposed assumptions, this extension provides a falsifiable protocol map rather than evidence for a biological slow state.

## Software and reproducibility

Python source, deterministic seeds, environment specifications, tests, machine-readable summaries, source-data CSV files, and figure generators are contained in S1 Code and Data. NumPy, SciPy, pandas, Matplotlib, Pillow, python-docx, and pytest were used. Artificial-intelligence tools assisted editing and code review; the authors verified all equations, analyses, citations, and final text.

# Data Availability

All relevant data and code are within the manuscript and its Supporting Information files. S1 Code and Data is the authoritative manuscript-aligned reproducibility archive. It contains the model code, parameters, tests, analysis scripts, machine-readable numerical artifacts, source-data tables, figure-generation sources, environment specifications, and manuscript source required to reproduce the reported computational results. No primary experimental dataset was generated or analyzed.

# Competing interests

The authors have declared that no competing interests exist.

# Author contributions

JdVM: Conceptualization, Methodology, Software, Formal analysis, Investigation, Visualization, Writing – original draft, Writing – review & editing. LS: Conceptualization, Writing – original draft, Writing – review & editing. MJ: Methodology, Software, Formal analysis, Validation, Writing – review & editing. JdVM designed the study, ran the simulations, and wrote the manuscript. LS reviewed the study and wrote parts of the manuscript. MJ reviewed the study and implemented the mathematical descriptions and control-theory aspects. All authors reviewed and approved the manuscript.

# Acknowledgments

The authors have no acknowledgments to report.

# References

1. Mitchell P. Coupling of phosphorylation to electron and hydrogen transfer by a chemi-osmotic type of mechanism. Nature. 1961;191:144–148. doi:10.1038/191144a0.
2. Dzbęk J, Korzeniewski B. Control over the contribution of the mitochondrial membrane potential and proton gradient to the protonmotive force: in silico studies. J Biol Chem. 2008;283(48):33232–33239. doi:10.1074/jbc.M802404200.
3. Padmaraj D, Pande R, Miller JH Jr, Wosik J, Zagozdzon-Wosik W. Mitochondrial membrane studies using impedance spectroscopy with parallel pH monitoring. PLoS One. 2014;9(7):e101793. doi:10.1371/journal.pone.0101793.
4. Mitra K, Wunder C, Roysam B, Lin G, Lippincott-Schwartz J. A hyperfused mitochondrial state achieved at G1–S regulates cyclin E buildup and entry into S phase. Proc Natl Acad Sci U S A. 2009;106(29):11960–11965. doi:10.1073/pnas.0904875106.
5. Wang Z, Fan M, Candas D, et al. Cyclin B1/Cdk1 coordinates mitochondrial respiration for cell-cycle G2/M progression. Dev Cell. 2014;29(2):217–232. doi:10.1016/j.devcel.2014.03.012.
6. Taguchi N, Ishihara N, Jofuku A, Oka T, Mihara K. Mitotic phosphorylation of dynamin-related GTPase Drp1 participates in mitochondrial fission. J Biol Chem. 2007;282(15):11521–11529. doi:10.1074/jbc.M607279200.
7. Hirusaki K, Yokoyama K, Cho K, Ohta Y. Temporal depolarization of mitochondria during M phase. Sci Rep. 2017;7:16044. doi:10.1038/s41598-017-15907-3.
8. Rovini A, Heslop K, Hunt EG, Morris ME, Fang D, Gooz M, et al. Quantitative analysis of mitochondrial membrane potential heterogeneity in unsynchronized and synchronized cancer cells. FASEB J. 2021;35(1):e21148. doi:10.1096/fj.202001693R.
9. Schieke SM, McCoy JP Jr, Finkel T. Coordination of mitochondrial bioenergetics with G1 phase cell cycle progression. Cell Cycle. 2008;7(12):1782–1787. doi:10.4161/cc.7.12.6067.
10. Kang JH, Katsikis G, Li Z, Sapp KM, Stockslager MA, Lim D, et al. Monitoring and modeling of lymphocytic leukemia cell bioenergetics reveals decreased ATP synthesis during cell division. Nat Commun. 2020;11:4983. doi:10.1038/s41467-020-18769-y.
11. Gorospe CM, Carvalho G, Herrera Curbelo A, Marchhart L, Mendes IC, Niedźwiecka K, et al. Mitochondrial membrane potential acts as a retrograde signal to regulate cell cycle progression. Life Sci Alliance. 2023;6(12):e202302091. doi:10.26508/lsa.202302091.
12. Wacquier B, Combettes L, Dupont G. Dual dynamics of mitochondrial permeability transition pore opening. Sci Rep. 2020;10:3924. doi:10.1038/s41598-020-60177-1.
13. Markevich NI, Galimova MH, Markevich LN. Hysteresis and bistability in the succinate-CoQ reductase activity and reactive oxygen species production in the mitochondrial respiratory complex II. Redox Biol. 2020;37:101630. doi:10.1016/j.redox.2020.101630.
14. Kowaltowski AJ, Abdulkader F. How and when to measure mitochondrial inner membrane potentials. Biophys J. 2024;123(24):4150–4157. doi:10.1016/j.bpj.2024.03.011.
15. Beard DA. A biophysical model of the mitochondrial respiratory system and oxidative phosphorylation. PLoS Comput Biol. 2005;1(4):e36. doi:10.1371/journal.pcbi.0010036.
16. Kong NJ, Payne JJ, Zhu J, Johnson AM. Saltation matrices: the essential tool for linearizing hybrid dynamical systems. Proc IEEE. 2024;112(6):585–608. doi:10.1109/JPROC.2024.3440211.
17. Raue A, Kreutz C, Maiwald T, et al. Structural and practical identifiability analysis of partially observed dynamical models by exploiting the profile likelihood. Bioinformatics. 2009;25(15):1923–1929. doi:10.1093/bioinformatics/btp358.
18. Villaverde AF, Barreiro A, Papachristodoulou A. Structural identifiability of dynamic systems biology models. PLoS Comput Biol. 2016;12(10):e1005153. doi:10.1371/journal.pcbi.1005153.
19. Krishnamoorthy G, Hinkle PC. Non-ohmic proton conductance of mitochondria and liposomes. Biochemistry. 1984;23(8):1640–1645. doi:10.1021/bi00303a009.
20. Gerencser AA, Chinopoulos C, Birket MJ, Jastroch M, Vitelli C, Nicholls DG, et al. Quantitative measurement of mitochondrial membrane potential in cultured cells: calcium-induced de- and hyperpolarization of neuronal mitochondria. J Physiol. 2012;590(12):2845–2871. doi:10.1113/jphysiol.2012.228387.
21. Abad MFC, Di Benedetto G, Magalhães PJ, Filippin L, Pozzan T. Mitochondrial pH monitored by a new engineered green fluorescent protein mutant. J Biol Chem. 2004;279(12):11521–11529. doi:10.1074/jbc.M306766200.
22. Porcelli AM, Ghelli A, Zanna C, Pinton P, Rizzuto R, Rugolo M. pH difference across the outer mitochondrial membrane measured with a green fluorescent protein mutant. Biochem Biophys Res Commun. 2005;326(4):799–804. doi:10.1016/j.bbrc.2004.11.105.
23. Gerencser AA, Neilson A, Choi SW, Edman U, Yadava N, Oh RJ, et al. Quantitative microplate-based respirometry with correction for oxygen diffusion. Anal Chem. 2009;81(16):6868–6878. doi:10.1021/ac900881z.
24. Mookerjee SA, Gerencser AA, Nicholls DG, Brand MD. Quantifying intracellular rates of glycolytic and oxidative ATP production and consumption using extracellular flux measurements. J Biol Chem. 2017;292(17):7189–7207. doi:10.1074/jbc.M116.774471.
25. Mookerjee SA, Gerencser AA, Nicholls DG, Brand MD. Correction: Quantifying intracellular rates of glycolytic and oxidative ATP production and consumption using extracellular flux measurements. J Biol Chem. 2018;293(32):12649–12652. doi:10.1074/jbc.AAC118.004855.
26. Grant GD, Kedziora KM, Limas JC, Cook JG, Purvis JE. Accurate delineation of cell cycle phase transitions in living cells with PIP-FUCCI. Cell Cycle. 2018;17(21–22):2496–2516. doi:10.1080/15384101.2018.1547001.

# Supporting information

S1 Code and Data. Authoritative reproducibility archive containing the seven-parameter fast electrochemical model, the one-parameter prospective slow-state extension, deterministic analysis and figure-generation scripts, active-model tests, machine-readable summaries, source-data CSV files, environment specifications, file-level SHA-256 hashes, and manuscript source.
