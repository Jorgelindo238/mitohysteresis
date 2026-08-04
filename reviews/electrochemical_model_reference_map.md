# Reference and claim map for the minimal electrochemical model

## Scope

The model asks a conditional question: can a capacitive mitochondrial
electrochemical plant, driven by a cell-cycle programme and controlled by two
distinct respiratory switching thresholds, reproduce bounded energetic
charge–discharge and memory?

It does **not** claim that physiological cell-cycle hysteresis has already been
demonstrated experimentally. The two-threshold controller is the hypothesis
under test. Differentiation is a future extension and is not simulated.

## State and sign conventions

The two observed states are

- `DeltaPsi_m = abs(psi_matrix - psi_IMS)`, the calibrated positive magnitude
  of the inner-membrane potential;
- `Delta pH = pH_matrix - pH_IMS`, the physical pH difference.

At temperature `T`,

`Z_T = 2.303 R T / F`

and the positive inward proton-motive-force magnitude is

`Delta p = DeltaPsi_m + Z_T Delta pH`.

This is a magnitude convention. It must not be mixed with the signed
electrochemical convention in which the matrix potential is negative.

## Minimal current balance

The normalised current scale is the fully engaged respiratory proton pump.

`j_pump = q [1 + k_c s_c(t)] [1 - Delta p / Delta p_rev]_+`

`j_ATP = g_ATP D_c(t) Delta p`

`j_leak = g_L Delta p`

The pump deposits a fixed fraction `f_Psi` into the electrical component over
the fitted operating window. ATP synthesis and leak draw from each component
in proportion to its instantaneous contribution to `Delta p`.

`tau_Psi dot(DeltaPsi_m) = f_Psi j_pump - (DeltaPsi_m/Delta p)(j_ATP+j_leak)`

`tau_H dot(Z_T Delta pH) = (1-f_Psi) j_pump - (Z_T Delta pH/Delta p)(j_ATP+j_leak)`

The fixed partition is a first-order approximation to compensating ion
currents. It is not a claim that the electrical/chemical split is universal.
If phase-resolved calibrated data reject this approximation, one additional
partition parameter or an explicit potassium-current state would be the next
model extension.

## Seven free parameters

| Parameter | Meaning | Operational estimate |
|---|---|---|
| `tau_Psi` | effective electrical storage/recovery time | calibrated `DeltaPsi_m` response after reversible depolarisation and washout |
| `tau_H` | effective chemical storage/recovery time | calibrated matrix/IMS pH sensor response |
| `g_L` | proton-leak conductance | non-phosphorylating leak curve or uncoupler titration |
| `g_ATP` | ATP-load conductance | ADP/oligomycin-sensitive flux over the operating PMF range |
| `k_c` | cell-cycle pump-gain modulation | phase-resolved respiration or calibrated `DeltaPsi_m` |
| `p_on` | lower PMF threshold for pump engagement | descending limb of a slow reversible perturbation |
| `p_off` | upper PMF threshold for pump disengagement | ascending recovery limb of the same perturbation |

`R`, `F`, `T`, the current scale, the fixed phase programme, the pump reversal
bound, and the first-order electrical partition are not fitted in the base
model. Sensitivity to these fixed choices must be reported separately.

## Evidence-to-claim map

| Model element | Evidence and permitted claim |
|---|---|
| Chemiosmotic PMF | Mitchell introduced chemiosmotic coupling; later mitochondrial models explicitly resolve `DeltaPsi` and `Delta pH`. This supports the state definition, not the hysteresis claim. |
| Capacitive electrical analogue | Mitochondrial impedance work uses inner-membrane capacitance in equivalent circuits. This supports a capacitive, not inductive, plant. |
| Respiratory source, ATP load and leak | Proton-circuit treatments represent respiratory complexes as the source and ATP synthase/leak as return paths. Linear loads here are local operating-range approximations. |
| G1/S programme | Mitra et al. observed an electrically continuous hyperfused network, increased potential and ATP production at G1/S in their cell systems. This supports a phase-associated input schedule, not a universal programme. |
| M-phase programme | Hirusaki et al. observed transient depolarisation around telophase/cytokinesis. This supports testing a late-M decrease and recovery. |
| Potential-to-cycle coupling | Gorospe et al. found that reduced `DeltaPsi_m` delays G1/S and that restoring potential rescues timing in their yeast system. This supports a testable energetic checkpoint link. |
| Hysteretic switch | Wacquier et al. experimentally and computationally supported hysteresis for mPTP opening; Markevich et al. modelled hysteresis in complex II activity/ROS. These show that mitochondrial subsystems can be bistable. They do not establish the proposed cell-cycle relay. |
| Differentiation | Mitochondrial dynamics and potential are linked to lineage-specific transitions in several systems, but the present model contains no differentiation state. Any differentiation statement remains prospective. |

## Primary references

1. Mitchell P. Coupling of phosphorylation to electron and hydrogen transfer
   by a chemi-osmotic type of mechanism. *Nature*. 1961;191:144–148.
   [doi:10.1038/191144a0](https://doi.org/10.1038/191144a0)
2. Selivanov VA et al. Control over the contribution of the mitochondrial
   membrane potential and proton gradient to the protonmotive force.
   *J Biol Chem*. 2008;283:33232–33239.
   [doi:10.1074/jbc.M802404200](https://doi.org/10.1074/jbc.M802404200)
3. Padmaraj D et al. Mitochondrial membrane studies using impedance
   spectroscopy with parallel pH monitoring. *PLOS ONE*. 2014;9:e101793.
   [doi:10.1371/journal.pone.0101793](https://doi.org/10.1371/journal.pone.0101793)
4. Mitra K et al. A hyperfused mitochondrial state achieved at G1–S
   regulates cyclin E buildup and entry into S phase. *PNAS*.
   2009;106:11960–11965.
   [doi:10.1073/pnas.0904875106](https://doi.org/10.1073/pnas.0904875106)
5. Hirusaki K et al. Temporal depolarization of mitochondria during M phase.
   *Sci Rep*. 2017;7:16044.
   [doi:10.1038/s41598-017-15907-3](https://doi.org/10.1038/s41598-017-15907-3)
6. Gorospe CM et al. Mitochondrial membrane potential acts as a retrograde
   signal to regulate cell cycle progression. *Life Sci Alliance*.
   2023;6:e202302091.
   [doi:10.26508/lsa.202302091](https://doi.org/10.26508/lsa.202302091)
7. Wacquier B, Combettes L, Dupont G. Dual dynamics of mitochondrial
   permeability transition pore opening. *Sci Rep*. 2020;10:3924.
   [doi:10.1038/s41598-020-60177-1](https://doi.org/10.1038/s41598-020-60177-1)
8. Markevich NI et al. Hysteresis and bistability in the succinate-CoQ
   reductase activity and reactive oxygen species production in mitochondrial
   respiratory complex II. *Redox Biol*. 2020;37:101630.
   [PubMed 32747163](https://pubmed.ncbi.nlm.nih.gov/32747163/)

## Measurement caution

Potential-sensitive dyes must be calibrated and interpreted with mitochondrial
mass, plasma-membrane potential, quenching and probe redistribution in mind.
The model therefore treats uncalibrated fluorescence as an observation proxy,
not as voltage. See Kowaltowski and Abdulkader, *Biophys J* 2024,
[doi:10.1016/j.bpj.2024.03.011](https://doi.org/10.1016/j.bpj.2024.03.011).

