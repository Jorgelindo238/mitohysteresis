"""Minimal electrochemical control model for mitochondrial hysteresis.

The model intentionally excludes inferred geometry and morphology maps.  It
retains only the electrical potential magnitude across the inner membrane,
the physical pH difference, their protonmotive-force combination, a
prescribed cell-cycle program, and a two-threshold relay acting on a modeled
electron-transport-chain (ETC) proton-pumping term.

Sign convention
---------------
``delta_psi`` is the positive experimental magnitude
``abs(psi_matrix - psi_IMS)``. ``delta_pH`` is
``pH_matrix - pH_IMS``. Therefore the inward protonmotive-force magnitude is

    delta_p = delta_psi + (2.303 R T / F) delta_pH.

All ``j`` terms are dimensionless flux equivalents scaled to a fixed reference
ETC proton-pumping drive; they are neither electrical currents in amperes nor
calibrated molar proton fluxes. A fixed reference voltage
``V0 = 1 V`` converts these dimensionless drive/return equivalents into the
voltage-state balances. Time is the cell-cycle coordinate.
The seven adjustable parameters are two effective relaxation times, two
normalized proton-return coefficients, one cell-cycle source-gain coefficient,
and two relay thresholds. They are coarse-grained model quantities rather than
direct electrophysiological measurements.

The ETC-source law also contains a fixed structural scenario constant
``b0 = 0.05``.  This residual-source term prevents the binary relay from being
misread as complete respiratory arrest: ``q = 0`` suppresses the regulated
component while retaining a small normalized source term.  Its nominal value
is a high-contrast convention, not an estimate that five percent of
physiological ETC activity remains.  ``b0`` is not included among the seven
adjustable quantities; values from zero to 0.50 are used only for structural
sensitivity analysis.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp


PHASE_NAMES = ("G1", "G1/S", "S/G2", "M")


@dataclass(frozen=True)
class CellCycleForcingProgram:
    """Piecewise-linear, prescribed forcing over one normalized cycle.

    These programs are synthetic input scenarios, not measurements or inferred
    biological states.  Extra internal breakpoints may share a phase label,
    which permits interventions such as a late-M load pulse without adding a
    fifth biological phase.
    """

    name: str
    boundaries: tuple[float, ...]
    phase_indices: tuple[int, ...]
    source_start: tuple[float, ...]
    source_end: tuple[float, ...]
    demand_start: tuple[float, ...]
    demand_end: tuple[float, ...]

    def validate(self) -> None:
        """Reject malformed prescribed-input schedules."""

        segment_count = len(self.boundaries) - 1
        if (
            len(self.boundaries) < 2
            or not np.isclose(self.boundaries[0], 0.0)
            or not np.isclose(self.boundaries[-1], 1.0)
            or any(
                right <= left
                for left, right in zip(self.boundaries[:-1], self.boundaries[1:])
            )
        ):
            raise ValueError(
                "Forcing boundaries must increase strictly from zero to one."
            )
        arrays = (
            self.phase_indices,
            self.source_start,
            self.source_end,
            self.demand_start,
            self.demand_end,
        )
        if any(len(values) != segment_count for values in arrays):
            raise ValueError("Each forcing array must have one value per segment.")
        if any(index not in range(len(PHASE_NAMES)) for index in self.phase_indices):
            raise ValueError("Forcing phase indices must identify G1, G1/S, S/G2, or M.")
        nonnegative = (
            *self.source_start,
            *self.source_end,
            *self.demand_start,
            *self.demand_end,
        )
        if any(not np.isfinite(value) or value < 0 for value in nonnegative):
            raise ValueError(
                "Synthetic source-gain and proton-return-load inputs must be finite "
                "and non-negative."
            )


NOMINAL_SYNTHETIC_FORCING = CellCycleForcingProgram(
    name="nominal_synthetic_reference",
    boundaries=(0.0, 0.25, 0.40, 0.80, 1.0),
    phase_indices=(0, 1, 2, 3),
    source_start=(0.72, 1.00, 0.72, 0.12),
    source_end=(0.72, 1.00, 0.32, 0.12),
    demand_start=(0.46, 0.72, 0.64, 0.82),
    demand_end=(0.46, 0.72, 0.74, 0.82),
)


@dataclass(frozen=True)
class ElectrochemicalParameters:
    """Seven-parameter description of the reduced electrochemical subsystem."""

    temperature_k: float = 310.0
    faraday_c_per_mol: float = 96485.33212
    gas_constant_j_per_mol_k: float = 8.314462618
    electrical_storage_time: float = 2.00
    chemical_storage_time: float = 5.40
    proton_leak_conductance: float = 0.22
    atp_load_conductance: float = 0.82
    cell_cycle_pump_gain: float = 0.50
    hysteresis_on_v: float = 0.155
    hysteresis_off_v: float = 0.190

    pump_reversal_v: float = 0.240
    electrical_partition: float = 0.78
    reference_voltage_v: float = 1.0
    # Fixed structural scenario constant, not a fitted model parameter.
    basal_pump_fraction: float = 0.05

    @property
    def z_t_v_per_ph(self) -> float:
        """Nernst conversion factor from pH units to volts."""

        return (
            2.303
            * self.gas_constant_j_per_mol_k
            * self.temperature_k
            / self.faraday_c_per_mol
        )

    @property
    def free_parameter_names(self) -> tuple[str, ...]:
        """Names of the seven adjustable parameters intended for calibration."""

        return (
            "electrical_storage_time",
            "chemical_storage_time",
            "proton_leak_conductance",
            "atp_load_conductance",
            "cell_cycle_pump_gain",
            "hysteresis_on_v",
            "hysteresis_off_v",
        )

    def validate(self) -> None:
        """Reject parameterizations that violate the model definition."""

        positive = (
            self.electrical_storage_time,
            self.chemical_storage_time,
            self.proton_leak_conductance,
            self.atp_load_conductance,
            self.pump_reversal_v,
            self.reference_voltage_v,
        )
        if any(value <= 0 for value in positive):
            raise ValueError(
                "Storage times, conductances, reversal PMF, and reference voltage "
                "must be positive."
            )
        if not 0 < self.electrical_partition < 1:
            raise ValueError("electrical_partition must lie strictly between zero and one.")
        if not 0 <= self.basal_pump_fraction < 1:
            raise ValueError("basal_pump_fraction must lie in [0, 1).")
        if not 0 < self.hysteresis_on_v <= self.hysteresis_off_v:
            raise ValueError("Require 0 < hysteresis_on_v <= hysteresis_off_v.")
        if self.hysteresis_off_v >= self.pump_reversal_v:
            raise ValueError("The upper relay threshold must remain below pump reversal.")


def _forcing_segment(
    phase_coordinate: float,
    forcing_program: CellCycleForcingProgram,
) -> tuple[int, float]:
    """Return the active segment and its within-segment coordinate."""

    s = phase_coordinate % 1.0
    # Snap repeated binary representations onto declared input discontinuities.
    for boundary in forcing_program.boundaries:
        if np.isclose(s, boundary, rtol=0.0, atol=2e-13):
            s = 0.0 if np.isclose(boundary, 1.0) else float(boundary)
            break
    segment_index = int(
        np.searchsorted(forcing_program.boundaries, s, side="right") - 1
    )
    segment_index = min(max(segment_index, 0), len(forcing_program.phase_indices) - 1)
    left = forcing_program.boundaries[segment_index]
    right = forcing_program.boundaries[segment_index + 1]
    progress = float(np.clip((s - left) / (right - left), 0.0, 1.0))
    return segment_index, progress


def cell_cycle_program(
    phase_coordinate: float,
    forcing_program: CellCycleForcingProgram | None = None,
) -> tuple[int, float, float]:
    """Return phase index, source-gain factor, and proton-return-load factor.

    The inputs are a prescribed synthetic scenario, not measured phase
    trajectories and not additional model states.
    """

    program = forcing_program or NOMINAL_SYNTHETIC_FORCING
    segment_index, progress = _forcing_segment(phase_coordinate, program)
    source_gain = (
        program.source_start[segment_index]
        + progress
        * (program.source_end[segment_index] - program.source_start[segment_index])
    )
    atp_return_load = (
        program.demand_start[segment_index]
        + progress
        * (program.demand_end[segment_index] - program.demand_start[segment_index])
    )
    return (
        int(program.phase_indices[segment_index]),
        float(source_gain),
        float(atp_return_load),
    )


def proton_motive_force(
    delta_psi: np.ndarray | float,
    delta_ph: np.ndarray | float,
    parameters: ElectrochemicalParameters,
) -> np.ndarray | float:
    """Return the positive inward protonmotive-force magnitude in volts."""

    return delta_psi + parameters.z_t_v_per_ph * delta_ph


def relay_update(
    relay: int,
    delta_p: float,
    parameters: ElectrochemicalParameters,
) -> int:
    """Update the two-threshold command for the modeled ETC proton-pumping term."""

    if relay == 0 and delta_p <= parameters.hysteresis_on_v:
        return 1
    if relay == 1 and delta_p >= parameters.hysteresis_off_v:
        return 0
    return relay


def flux_equivalents(
    delta_psi: float,
    delta_ph: float,
    relay: float,
    source_gain: float,
    atp_return_load: float,
    parameters: ElectrochemicalParameters,
    *,
    pump_scale: float = 1.0,
    leak_scale: float = 1.0,
    demand_scale: float = 1.0,
) -> tuple[float, float, float, float]:
    """Return normalized ETC-source, ATP-return, leak, and net flux equivalents."""

    delta_p = float(proton_motive_force(delta_psi, delta_ph, parameters))
    backpressure = np.clip(1.0 - delta_p / parameters.pump_reversal_v, 0.0, 1.0)
    regulated_source = relay * (
        1.0 + parameters.cell_cycle_pump_gain * source_gain
    )
    normalized_source = (
        parameters.basal_pump_fraction
        + (1.0 - parameters.basal_pump_fraction) * regulated_source
    )
    pump = pump_scale * normalized_source * backpressure
    atp = (
        parameters.atp_load_conductance
        * demand_scale
        * atp_return_load
        * max(delta_p, 0.0)
        / parameters.reference_voltage_v
    )
    leak = (
        parameters.proton_leak_conductance
        * leak_scale
        * max(delta_p, 0.0)
        / parameters.reference_voltage_v
    )
    return pump, atp, leak, pump - atp - leak


def derivatives(
    delta_psi: float,
    delta_ph: float,
    relay: float,
    source_gain: float,
    atp_return_load: float,
    parameters: ElectrochemicalParameters,
    *,
    pump_scale: float = 1.0,
    leak_scale: float = 1.0,
    demand_scale: float = 1.0,
) -> tuple[float, float, tuple[float, float, float, float]]:
    """Evaluate the reduced ΔΨm and ΔpH balance equations."""

    pump, atp, leak, net = flux_equivalents(
        delta_psi,
        delta_ph,
        relay,
        source_gain,
        atp_return_load,
        parameters,
        pump_scale=pump_scale,
        leak_scale=leak_scale,
        demand_scale=demand_scale,
    )
    delta_p = max(float(proton_motive_force(delta_psi, delta_ph, parameters)), 1e-12)
    chemical_voltage = parameters.z_t_v_per_ph * delta_ph
    electrical_share = np.clip(delta_psi / delta_p, 0.0, 1.0)
    chemical_share = np.clip(chemical_voltage / delta_p, 0.0, 1.0)
    proton_return = atp + leak
    electrical_balance = (
        parameters.electrical_partition * pump
        - electrical_share * proton_return
    )
    chemical_balance = (
        (1.0 - parameters.electrical_partition) * pump
        - chemical_share * proton_return
    )
    d_delta_psi = (
        parameters.reference_voltage_v
        * electrical_balance
        / parameters.electrical_storage_time
    )
    d_chemical_voltage = (
        parameters.reference_voltage_v
        * chemical_balance
        / parameters.chemical_storage_time
    )
    d_delta_ph = d_chemical_voltage / parameters.z_t_v_per_ph
    return d_delta_psi, d_delta_ph, (pump, atp, leak, net)


def cycle_slice(
    result: dict[str, np.ndarray],
    cycle: int = -1,
    *,
    include_endpoint: bool = True,
) -> slice:
    """Return a phase-aligned slice for one complete programmed cycle.

    ``simulate_cycle`` stores both endpoints, so a complete cycle contains
    ``steps_per_cycle + 1`` samples when ``include_endpoint`` is true.  This
    helper prevents the one-sample phase shift that results from pairing
    ``[-steps:]`` with ``[-2*steps-1:-steps-1]``.
    """

    time = np.asarray(result["time"], dtype=float)
    if time.ndim != 1 or len(time) < 2:
        raise ValueError("result['time'] must be a one-dimensional sampled trajectory.")
    total_cycles = int(round(float(time[-1] - time[0])))
    if total_cycles < 1 or not np.isclose(time[-1] - time[0], total_cycles):
        raise ValueError("The sampled trajectory must span an integer number of cycles.")
    intervals = len(time) - 1
    if intervals % total_cycles:
        raise ValueError("The sampled trajectory is not uniform by complete cycle.")
    steps_per_cycle = intervals // total_cycles
    resolved_cycle = cycle if cycle >= 0 else total_cycles + cycle
    if not 0 <= resolved_cycle < total_cycles:
        raise IndexError("cycle lies outside the simulated trajectory.")
    start = resolved_cycle * steps_per_cycle
    stop = (resolved_cycle + 1) * steps_per_cycle + int(include_endpoint)
    return slice(start, stop)


def _phase_end_time(
    time: float,
    forcing_program: CellCycleForcingProgram = NOMINAL_SYNTHETIC_FORCING,
) -> float:
    """Return the next prescribed-program boundary strictly after ``time``."""

    base = np.floor(time)
    tolerance = 32.0 * np.finfo(float).eps * max(1.0, abs(time))
    for boundary in forcing_program.boundaries[1:]:
        candidate = base + boundary
        if candidate > time + tolerance:
            return float(candidate)
    return float(base + 1.0)


def _program_in_phase(time: float, phase_index: int) -> tuple[float, float]:
    """Evaluate the nominal inputs while retaining the selected phase.

    The explicit phase index avoids evaluating the right-hand program at the
    left-hand endpoint of a programmed discontinuity during ODE integration.
    """

    if phase_index == 0:
        return 0.72, 0.46
    if phase_index == 1:
        return 1.00, 0.72
    if phase_index == 2:
        phase_coordinate = time - np.floor(time)
        if np.isclose(phase_coordinate, 0.40, rtol=0.0, atol=2e-13):
            phase_coordinate = 0.40
        elif phase_coordinate < 0.40:
            phase_coordinate += 1.0
        progress = np.clip((phase_coordinate - 0.40) / 0.40, 0.0, 1.0)
        return float(0.72 - 0.40 * progress), float(0.64 + 0.10 * progress)
    if phase_index == 3:
        return 0.12, 0.82
    raise ValueError("phase_index must be one of 0, 1, 2, or 3.")


def _program_in_segment(
    time: float,
    segment_index: int,
    forcing_program: CellCycleForcingProgram,
) -> tuple[float, float]:
    """Evaluate a selected forcing segment, including at its right endpoint."""

    base = np.floor(time)
    phase_coordinate = time - base
    left = forcing_program.boundaries[segment_index]
    right = forcing_program.boundaries[segment_index + 1]
    if phase_coordinate < left - 2e-13:
        phase_coordinate += 1.0
    progress = float(np.clip((phase_coordinate - left) / (right - left), 0.0, 1.0))
    source_gain = (
        forcing_program.source_start[segment_index]
        + progress
        * (
            forcing_program.source_end[segment_index]
            - forcing_program.source_start[segment_index]
        )
    )
    atp_return_load = (
        forcing_program.demand_start[segment_index]
        + progress
        * (
            forcing_program.demand_end[segment_index]
            - forcing_program.demand_start[segment_index]
        )
    )
    return float(source_gain), float(atp_return_load)


def _hybrid_segment(
    start_time: float,
    end_time: float,
    state: np.ndarray,
    relay: int,
    segment_index: int,
    forcing_program: CellCycleForcingProgram,
    parameters: ElectrochemicalParameters,
    *,
    pump_scale: float,
    leak_scale: float,
    demand_scale: float,
    maximum_step: float,
    relative_tolerance: float,
    absolute_tolerance: float,
):
    """Integrate one fixed-mode segment and stop at its active relay guard."""

    def right_hand_side(time: float, values: np.ndarray) -> np.ndarray:
        source_gain, atp_return_load = _program_in_segment(
            time, segment_index, forcing_program
        )
        dpsi, dph, _ = derivatives(
            float(values[0]),
            float(values[1]),
            relay,
            source_gain,
            atp_return_load,
            parameters,
            pump_scale=pump_scale,
            leak_scale=leak_scale,
            demand_scale=demand_scale,
        )
        return np.array((dpsi, dph), dtype=float)

    threshold = (
        parameters.hysteresis_off_v if relay == 1 else parameters.hysteresis_on_v
    )

    def active_guard(_time: float, values: np.ndarray) -> float:
        return float(proton_motive_force(values[0], values[1], parameters) - threshold)

    active_guard.terminal = True
    active_guard.direction = 1.0 if relay == 1 else -1.0
    return solve_ivp(
        right_hand_side,
        (start_time, end_time),
        state,
        method="DOP853",
        dense_output=True,
        events=active_guard,
        max_step=maximum_step,
        rtol=relative_tolerance,
        atol=absolute_tolerance,
    )


def simulate_cycle(
    parameters: ElectrochemicalParameters | None = None,
    *,
    forcing_program: CellCycleForcingProgram | None = None,
    cycles: int = 3,
    steps_per_cycle: int = 4000,
    initial_delta_psi: float = 0.115,
    initial_delta_ph: float = 0.55,
    initial_relay: int = 1,
    pump_scale: float = 1.0,
    leak_scale: float = 1.0,
    demand_scale: float = 1.0,
    max_internal_step: float = 1.0 / 64.0,
    relative_tolerance: float = 1e-10,
    absolute_tolerance: float = 1e-12,
) -> dict[str, np.ndarray]:
    """Simulate programmed cycles with event-localized hybrid integration.

    ``steps_per_cycle`` controls only the uniformly sampled output grid.  The
    continuous states are integrated adaptively with DOP853.  Each prescribed
    forcing boundary is handled as an exact segment boundary, while each relay
    switch is located by root finding on the active PMF guard before the mode
    is changed. ``max_internal_step`` and the two tolerances independently
    control numerical integration accuracy.
    """

    p = parameters or ElectrochemicalParameters()
    p.validate()
    program = forcing_program or NOMINAL_SYNTHETIC_FORCING
    program.validate()
    if min(pump_scale, leak_scale, demand_scale) < 0:
        raise ValueError("Protocol scales must be non-negative.")
    if cycles < 1 or steps_per_cycle < 1:
        raise ValueError("cycles and steps_per_cycle must be positive integers.")
    if max_internal_step <= 0:
        raise ValueError("max_internal_step must be positive.")
    if min(relative_tolerance, absolute_tolerance) <= 0:
        raise ValueError("Integration tolerances must be positive.")
    total_steps = cycles * steps_per_cycle
    time = np.linspace(0.0, float(cycles), total_steps + 1)

    state = np.array((initial_delta_psi, initial_delta_ph), dtype=float)
    if np.any(state < 0):
        raise ValueError("Initial electrochemical state components must be non-negative.")
    if initial_relay not in (0, 1):
        raise ValueError("initial_relay must be zero or one.")
    current_relay = int(initial_relay)
    initial_delta_p = float(proton_motive_force(state[0], state[1], p))
    projected_relay = relay_update(current_relay, initial_delta_p, p)

    segments: list[tuple[float, float, int, object]] = []
    event_records: list[dict[str, float | int | str]] = []
    if projected_relay != current_relay:
        event_records.append(
            {
                "time": 0.0,
                "from_relay": current_relay,
                "to_relay": projected_relay,
                "threshold_v": (
                    p.hysteresis_off_v
                    if current_relay == 1
                    else p.hysteresis_on_v
                ),
                "delta_p_v": initial_delta_p,
                "delta_psi_v": float(state[0]),
                "delta_pH": float(state[1]),
                "direction": "initial_projection",
                "phase": int(cell_cycle_program(0.0, program)[0]),
            }
        )
        current_relay = projected_relay

    current_time = 0.0
    final_time = float(cycles)
    time_tolerance = 64.0 * np.finfo(float).eps * max(1.0, final_time)
    while current_time < final_time - time_tolerance:
        segment_index, _ = _forcing_segment(current_time, program)
        phase_index = int(program.phase_indices[segment_index])
        phase_end = min(_phase_end_time(current_time, program), final_time)
        while current_time < phase_end - time_tolerance:
            relay_before = current_relay
            solution = _hybrid_segment(
                current_time,
                phase_end,
                state,
                relay_before,
                segment_index,
                program,
                p,
                pump_scale=pump_scale,
                leak_scale=leak_scale,
                demand_scale=demand_scale,
                maximum_step=max_internal_step,
                relative_tolerance=relative_tolerance,
                absolute_tolerance=absolute_tolerance,
            )
            if not solution.success or solution.sol is None:
                raise RuntimeError(f"Hybrid integration failed: {solution.message}")
            segment_end = float(solution.t[-1])
            segments.append((current_time, segment_end, relay_before, solution.sol))
            state = np.maximum(np.asarray(solution.y[:, -1], dtype=float), 0.0)
            event_found = bool(solution.t_events[0].size)
            current_time = segment_end
            if not event_found:
                break

            event_time = float(solution.t_events[0][0])
            event_state = np.asarray(solution.y_events[0][0], dtype=float)
            threshold = (
                p.hysteresis_off_v
                if relay_before == 1
                else p.hysteresis_on_v
            )
            current_relay = 1 - relay_before
            event_records.append(
                {
                    "time": event_time,
                    "from_relay": relay_before,
                    "to_relay": current_relay,
                    "threshold_v": threshold,
                    "delta_p_v": float(
                        proton_motive_force(event_state[0], event_state[1], p)
                    ),
                    "delta_psi_v": float(event_state[0]),
                    "delta_pH": float(event_state[1]),
                    "direction": "rising_off" if relay_before == 1 else "falling_on",
                    "phase": phase_index,
                }
            )
            state = np.maximum(event_state, 0.0)
            current_time = event_time

        current_time = phase_end

    if not segments:
        raise RuntimeError("Hybrid integration produced no continuous segment.")

    segment_starts = np.array([segment[0] for segment in segments], dtype=float)
    segment_index = np.searchsorted(segment_starts, time, side="right") - 1
    segment_index = np.clip(segment_index, 0, len(segments) - 1)
    sampled_state = np.empty((2, len(time)), dtype=float)
    relay = np.empty(len(time), dtype=int)
    for index in np.unique(segment_index):
        mask = segment_index == index
        _, _, segment_relay, dense_solution = segments[int(index)]
        sampled_state[:, mask] = dense_solution(time[mask])
        relay[mask] = segment_relay
    sampled_state = np.maximum(sampled_state, 0.0)
    delta_psi = sampled_state[0]
    delta_ph = sampled_state[1]

    phase = np.empty(total_steps + 1, dtype=int)
    source_gain = np.empty(total_steps + 1)
    atp_return_load = np.empty(total_steps + 1)
    for index, current_time in enumerate(time):
        phase[index], source_gain[index], atp_return_load[index] = cell_cycle_program(
            float(current_time), program
        )
    delta_p = np.asarray(proton_motive_force(delta_psi, delta_ph, p), dtype=float)
    backpressure = np.clip(1.0 - delta_p / p.pump_reversal_v, 0.0, 1.0)
    regulated_source = relay * (1.0 + p.cell_cycle_pump_gain * source_gain)
    normalized_source = (
        p.basal_pump_fraction
        + (1.0 - p.basal_pump_fraction) * regulated_source
    )
    pump = pump_scale * normalized_source * backpressure
    atp = (
        p.atp_load_conductance
        * demand_scale
        * atp_return_load
        * np.maximum(delta_p, 0.0)
        / p.reference_voltage_v
    )
    leak = (
        p.proton_leak_conductance
        * leak_scale
        * np.maximum(delta_p, 0.0)
        / p.reference_voltage_v
    )
    net = pump - atp - leak

    event_columns = {
        "event_time": np.array(
            [record["time"] for record in event_records], dtype=float
        ),
        "event_from_relay": np.array(
            [record["from_relay"] for record in event_records], dtype=int
        ),
        "event_to_relay": np.array(
            [record["to_relay"] for record in event_records], dtype=int
        ),
        "event_threshold_v": np.array(
            [record["threshold_v"] for record in event_records], dtype=float
        ),
        "event_delta_p_v": np.array(
            [record["delta_p_v"] for record in event_records], dtype=float
        ),
        "event_delta_psi_v": np.array(
            [record["delta_psi_v"] for record in event_records], dtype=float
        ),
        "event_delta_pH": np.array(
            [record["delta_pH"] for record in event_records], dtype=float
        ),
        "event_direction": np.array(
            [record["direction"] for record in event_records], dtype="U24"
        ),
        "event_phase": np.array(
            [record["phase"] for record in event_records], dtype=int
        ),
    }

    return {
        "time": time,
        "phase": phase,
        "etc_source_gain": source_gain,
        "atp_return_load": atp_return_load,
        "relay": relay,
        "delta_psi": delta_psi,
        "delta_pH": delta_ph,
        "delta_p": delta_p,
        "pump_flux_equivalent": pump,
        "atp_return_flux_equivalent": atp,
        "leak_flux_equivalent": leak,
        "net_flux_equivalent": net,
        **event_columns,
    }


def sweep_hysteresis(
    parameters: ElectrochemicalParameters | None = None,
    *,
    points_per_leg: int = 500,
) -> dict[str, np.ndarray]:
    """Quasistatically sweep imposed PMF to expose the relay loop."""

    p = parameters or ElectrochemicalParameters()
    up = np.linspace(0.125, 0.215, points_per_leg)
    down = np.linspace(0.215, 0.125, points_per_leg)
    imposed = np.concatenate((up, down))
    relay = np.empty_like(imposed, dtype=int)
    command = np.empty_like(imposed)
    state = 1
    for index, value in enumerate(imposed):
        state = relay_update(state, float(value), p)
        relay[index] = state
        command[index] = float(state)
    return {
        "delta_p": imposed,
        "relay": relay,
        "pump_command": command,
        "direction": np.concatenate(
            (np.ones(points_per_leg, dtype=int), -np.ones(points_per_leg, dtype=int))
        ),
    }
