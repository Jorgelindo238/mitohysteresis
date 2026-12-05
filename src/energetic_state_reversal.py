"""Slow mitochondrial energetic-state reversal around the minimal plant.

The module extends :mod:`src.electrochemical_hysteresis` without changing its
seven calibration parameters.  A single slow latent coordinate ``z`` records
whether the electrochemical subsystem is phase responsive (``z ~= 0``) or
phase restricted (``z ~= 1``). It is not a cell-identity score or a
direct biomarker.

Two normalized, abstract model inputs tilt the slow bistable landscape:

``u_res``
    A restriction-promoting preconditioning coordinate.
``u_rec``
    A recovery-promoting coordinate.

After both inputs return to zero, the slow state evolves in the corresponding
zero-input basin. A pulse must place ``z`` across the zero-input basin boundary
to cause persistent state reversal. The coupling attenuates cell-cycle
modulation and blends the binary ETC-source relay into the existing subsystem's
derived continuous relay-equivalent value. This creates a phase-restricted
operating limit without imposing DeltaPsi, Delta pH, or Delta p by hand.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Sequence

import numpy as np
from scipy.integrate import solve_ivp

from src.electrochemical_hysteresis import (
    ElectrochemicalParameters,
    NOMINAL_SYNTHETIC_FORCING,
    _forcing_segment,
    _phase_end_time,
    _program_in_segment,
    cell_cycle_program,
    derivatives,
    proton_motive_force,
    relay_update,
)


Stimulus = Callable[[float], float]

ETC_SOURCE_GAIN_MEAN = 0.562
ATP_RETURN_LOAD_MEAN = 0.663


@dataclass(frozen=True)
class EnergeticStateReversalParameters:
    """One-parameter slow extension of the seven-parameter fast plant."""

    electrochemical: ElectrochemicalParameters = field(
        default_factory=ElectrochemicalParameters
    )
    commitment_time: float = 2.5

    # Fixed modeling conventions, not additional adjustable parameters.
    separatrix: float = 0.5
    landscape_strength: float = 4.0

    def validate(self) -> None:
        self.electrochemical.validate()
        if self.commitment_time <= 0:
            raise ValueError("commitment_time must be positive.")
        if not 0 < self.separatrix < 1:
            raise ValueError("separatrix must lie strictly between zero and one.")
        if self.landscape_strength <= 0:
            raise ValueError("landscape_strength must be positive.")

    @property
    def free_parameter_names(self) -> tuple[str, ...]:
        """Eight free quantities: seven fast-plant terms and one slow time."""

        return self.electrochemical.free_parameter_names + ("commitment_time",)

    @property
    def pmf_setpoint_v(self) -> float:
        """No-new-parameter PMF anchor derived from the relay thresholds."""

        p = self.electrochemical
        return 0.5 * (p.hysteresis_on_v + p.hysteresis_off_v)

    @property
    def steady_engagement(self) -> float:
        """Continuous relay-equivalent value that balances mean proton return."""

        p = self.electrochemical
        setpoint = self.pmf_setpoint_v
        mean_proton_return = (
            (
                p.atp_load_conductance * ATP_RETURN_LOAD_MEAN
                + p.proton_leak_conductance
            )
            * setpoint
            / p.reference_voltage_v
        )
        backpressure = max(1.0 - setpoint / p.pump_reversal_v, 1e-12)
        regulated_gain = 1.0 + p.cell_cycle_pump_gain * ETC_SOURCE_GAIN_MEAN
        relay_equivalent = (
            mean_proton_return / backpressure - p.basal_pump_fraction
        ) / ((1.0 - p.basal_pump_fraction) * regulated_gain)
        return float(np.clip(relay_equivalent, 0.0, 1.0))


def zero_stimulus(_: float) -> float:
    return 0.0


zero_stimulus.breakpoints = ()  # type: ignore[attr-defined]
zero_stimulus._is_piecewise_constant = True  # type: ignore[attr-defined]


def rectangular_pulses(
    *windows: tuple[float, float, float],
) -> Stimulus:
    """Return a non-negative piecewise-constant stimulus protocol."""

    checked: list[tuple[float, float, float]] = []
    for start, end, amplitude in windows:
        if end <= start:
            raise ValueError("Each stimulus window must have end > start.")
        if amplitude < 0:
            raise ValueError("Stimulus amplitudes must be non-negative.")
        checked.append((float(start), float(end), float(amplitude)))

    breakpoints = tuple(
        sorted({point for start, end, _ in checked for point in (start, end)})
    )

    def stimulus(time: float) -> float:
        return float(
            sum(
                amplitude
                for start, end, amplitude in checked
                if start <= time < end
            )
        )

    stimulus.breakpoints = breakpoints  # type: ignore[attr-defined]
    stimulus._is_piecewise_constant = True  # type: ignore[attr-defined]
    stimulus._windows = tuple(checked)  # type: ignore[attr-defined]
    return stimulus


def slow_state_derivative(
    slow_state: float,
    restriction_input: float,
    recovery_input: float,
    parameters: EnergeticStateReversalParameters,
) -> float:
    """Evaluate the bistable slow-state balance."""

    if restriction_input < 0.0 or recovery_input < 0.0:
        raise ValueError(
            "Restriction- and recovery-promoting inputs must be non-negative."
        )
    z = 0.0 if slow_state < 0.0 else (1.0 if slow_state > 1.0 else float(slow_state))
    landscape = (
        parameters.landscape_strength
        * z
        * (1.0 - z)
        * (z - parameters.separatrix)
    )
    tilt = restriction_input * (1.0 - z) - recovery_input * z
    return (landscape + tilt) / parameters.commitment_time


def effective_program(
    slow_state: float,
    source_gain: float,
    atp_return_load: float,
) -> tuple[float, float, float]:
    """Attenuate phase modulation as the slow state becomes phase restricted."""

    raw_mod = 1.0 - float(slow_state)
    cycle_modulation = 0.0 if raw_mod < 0.0 else (1.0 if raw_mod > 1.0 else raw_mod)
    source_gain_effective = ETC_SOURCE_GAIN_MEAN + cycle_modulation * (
        source_gain - ETC_SOURCE_GAIN_MEAN
    )
    atp_return_load_effective = ATP_RETURN_LOAD_MEAN + cycle_modulation * (
        atp_return_load - ATP_RETURN_LOAD_MEAN
    )
    return (
        cycle_modulation,
        source_gain_effective,
        atp_return_load_effective,
    )


def _evaluate_nominal_forcing_array(
    time: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Vectorized evaluation of ``NOMINAL_SYNTHETIC_FORCING`` matching ``cell_cycle_program``."""

    program = NOMINAL_SYNTHETIC_FORCING
    boundaries = np.asarray(program.boundaries, dtype=float)
    s = np.mod(time, 1.0)
    for boundary in boundaries:
        mask = np.abs(s - boundary) <= 2e-13
        if np.any(mask):
            s = np.where(mask, 0.0 if boundary == 1.0 else boundary, s)
    segment = np.searchsorted(boundaries, s, side="right") - 1
    segment = np.clip(segment, 0, len(program.phase_indices) - 1)
    left = boundaries[segment]
    right = boundaries[segment + 1]
    progress = np.clip((s - left) / (right - left), 0.0, 1.0)
    source_start = np.asarray(program.source_start, dtype=float)[segment]
    source_end = np.asarray(program.source_end, dtype=float)[segment]
    demand_start = np.asarray(program.demand_start, dtype=float)[segment]
    demand_end = np.asarray(program.demand_end, dtype=float)[segment]
    source_gain = source_start + progress * (source_end - source_start)
    atp_return_load = demand_start + progress * (demand_end - demand_start)
    return source_gain, atp_return_load


def _evaluate_stimulus_array(stimulus: Stimulus, time: np.ndarray) -> np.ndarray:
    """Evaluate a stimulus callable across a sampled time array."""

    if stimulus is zero_stimulus:
        return np.zeros_like(time, dtype=float)
    windows = getattr(stimulus, "_windows", None)
    if windows is not None:
        values = np.zeros_like(time, dtype=float)
        for start, end, amplitude in windows:
            values += np.where((time >= start) & (time < end), amplitude, 0.0)
        return values
    return np.array(
        [max(float(stimulus(float(t))), 0.0) for t in time], dtype=float
    )


def _collect_stimulus_breakpoints(
    restriction_input: Stimulus,
    recovery_input: Stimulus,
    extra_breakpoints: Sequence[float] = (),
) -> tuple[float, ...]:
    """Return sorted finite discontinuity times for external stimulus inputs."""

    raw = (
        *getattr(restriction_input, "breakpoints", ()),
        *getattr(recovery_input, "breakpoints", ()),
        *extra_breakpoints,
    )
    return tuple(sorted({float(point) for point in raw if np.isfinite(point)}))


def _next_segment_end(
    current_time: float,
    final_time: float,
    stimulus_breakpoints: tuple[float, ...],
    time_tolerance: float,
) -> float:
    """Return the next cell-cycle boundary, pulse breakpoint, or final time."""

    candidate = min(
        _phase_end_time(current_time, NOMINAL_SYNTHETIC_FORCING),
        final_time,
    )
    for point in stimulus_breakpoints:
        if point > current_time + time_tolerance:
            candidate = min(candidate, point)
            break
    return float(candidate)


def _coupled_hybrid_segment(
    start_time: float,
    end_time: float,
    state: np.ndarray,
    relay: int,
    segment_index: int,
    parameters: EnergeticStateReversalParameters,
    restriction_input: Stimulus,
    recovery_input: Stimulus,
    *,
    maximum_step: float,
    relative_tolerance: float,
    absolute_tolerance: float,
):
    """Integrate one smooth coupled segment and stop at the active PMF guard."""

    fast = parameters.electrochemical
    steady_engagement = parameters.steady_engagement
    midpoint = 0.5 * (start_time + end_time)
    res_is_const = bool(getattr(restriction_input, "_is_piecewise_constant", False))
    rec_is_const = bool(getattr(recovery_input, "_is_piecewise_constant", False))
    u_res_const = (
        max(float(restriction_input(midpoint)), 0.0) if res_is_const else 0.0
    )
    u_rec_const = (
        max(float(recovery_input(midpoint)), 0.0) if rec_is_const else 0.0
    )

    def right_hand_side(time: float, values: np.ndarray) -> np.ndarray:
        delta_psi = float(values[0])
        delta_ph = float(values[1])
        raw_z = float(values[2])
        slow_state = 0.0 if raw_z < 0.0 else (1.0 if raw_z > 1.0 else raw_z)
        source_gain_raw, atp_return_load_raw = _program_in_segment(
            time, segment_index, NOMINAL_SYNTHETIC_FORCING
        )
        cycle_mod, source_gain_eff, atp_return_load_eff = effective_program(
            slow_state,
            source_gain_raw,
            atp_return_load_raw,
        )
        engagement = cycle_mod * relay + slow_state * steady_engagement
        dpsi, dph, _ = derivatives(
            delta_psi,
            delta_ph,
            engagement,
            source_gain_eff,
            atp_return_load_eff,
            fast,
        )
        u_res = (
            u_res_const
            if res_is_const
            else max(float(restriction_input(time)), 0.0)
        )
        u_rec = (
            u_rec_const
            if rec_is_const
            else max(float(recovery_input(time)), 0.0)
        )
        dz = slow_state_derivative(slow_state, u_res, u_rec, parameters)
        return np.array((dpsi, dph, dz), dtype=float)

    threshold = (
        fast.hysteresis_off_v if relay == 1 else fast.hysteresis_on_v
    )

    def active_guard(_time: float, values: np.ndarray) -> float:
        return float(proton_motive_force(values[0], values[1], fast) - threshold)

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


def simulate_state_reversal(
    parameters: EnergeticStateReversalParameters | None = None,
    *,
    cycles: float = 24.0,
    steps_per_cycle: int = 1600,
    initial_delta_psi: float = 0.135,
    initial_delta_ph: float = 0.61,
    initial_relay: int = 1,
    initial_slow_state: float = 0.02,
    restriction_input: Stimulus = zero_stimulus,
    recovery_input: Stimulus = zero_stimulus,
    stimulus_breakpoints: Sequence[float] = (),
    max_internal_step: float = 1.0 / 64.0,
    relative_tolerance: float = 1e-10,
    absolute_tolerance: float = 1e-12,
) -> dict[str, np.ndarray]:
    """Simulate the coupled fast electrochemical and slow-state dynamics.

    ``steps_per_cycle`` controls only the uniformly sampled output grid. The
    coupled ``(delta_psi, delta_pH, z)`` ODE is integrated adaptively with
    ``DOP853``, splitting segments at every cell-cycle boundary and external
    stimulus breakpoint and localizing fast-relay switches with directed
    terminal guard events.
    """

    p = parameters or EnergeticStateReversalParameters()
    p.validate()
    if cycles <= 0 or steps_per_cycle < 1:
        raise ValueError("Require cycles > 0 and steps_per_cycle >= 1.")
    if initial_delta_psi < 0 or initial_delta_ph < 0:
        raise ValueError("Initial electrochemical states must be non-negative.")
    if initial_relay not in (0, 1):
        raise ValueError("initial_relay must be zero or one.")
    if max_internal_step <= 0:
        raise ValueError("max_internal_step must be positive.")
    if min(relative_tolerance, absolute_tolerance) <= 0:
        raise ValueError("Integration tolerances must be positive.")

    total_steps = int(round(cycles * steps_per_cycle))
    time = np.linspace(0.0, float(cycles), total_steps + 1)

    fast = p.electrochemical
    state = np.array(
        (
            float(initial_delta_psi),
            float(initial_delta_ph),
            float(np.clip(initial_slow_state, 0.0, 1.0)),
        ),
        dtype=float,
    )
    current_relay = int(initial_relay)
    initial_delta_p = float(proton_motive_force(state[0], state[1], fast))
    projected_relay = relay_update(current_relay, initial_delta_p, fast)

    segments: list[tuple[float, float, int, object]] = []
    event_records: list[dict[str, float | int | str]] = []
    if projected_relay != current_relay:
        threshold = (
            fast.hysteresis_off_v
            if current_relay == 1
            else fast.hysteresis_on_v
        )
        event_records.append(
            {
                "time": 0.0,
                "from_relay": current_relay,
                "to_relay": projected_relay,
                "threshold_v": threshold,
                "delta_p_v": initial_delta_p,
                "delta_psi_v": float(state[0]),
                "delta_pH": float(state[1]),
                "slow_state": float(state[2]),
                "direction": "initial_projection",
                "phase": int(cell_cycle_program(0.0)[0]),
                "guard_residual_v": 0.0,
            }
        )
        current_relay = projected_relay

    breakpoints = _collect_stimulus_breakpoints(
        restriction_input, recovery_input, stimulus_breakpoints
    )
    current_time = 0.0
    final_time = float(cycles)
    time_tolerance = 64.0 * np.finfo(float).eps * max(1.0, final_time)

    while current_time < final_time - time_tolerance:
        segment_index, _ = _forcing_segment(
            current_time, NOMINAL_SYNTHETIC_FORCING
        )
        phase_index = int(NOMINAL_SYNTHETIC_FORCING.phase_indices[segment_index])
        sub_end = _next_segment_end(
            current_time, final_time, breakpoints, time_tolerance
        )
        while current_time < sub_end - time_tolerance:
            relay_before = current_relay
            solution = _coupled_hybrid_segment(
                current_time,
                sub_end,
                state,
                relay_before,
                segment_index,
                p,
                restriction_input,
                recovery_input,
                maximum_step=max_internal_step,
                relative_tolerance=relative_tolerance,
                absolute_tolerance=absolute_tolerance,
            )
            if not solution.success or solution.sol is None:
                raise RuntimeError(
                    f"Coupled hybrid integration failed: {solution.message}"
                )
            segment_end = float(solution.t[-1])
            segments.append((current_time, segment_end, relay_before, solution.sol))
            end_state = np.asarray(solution.y[:, -1], dtype=float)
            state = np.array(
                (
                    max(end_state[0], 0.0),
                    max(end_state[1], 0.0),
                    float(np.clip(end_state[2], 0.0, 1.0)),
                ),
                dtype=float,
            )
            event_found = bool(solution.t_events[0].size)
            current_time = segment_end
            if not event_found:
                break

            event_time = float(solution.t_events[0][0])
            event_state = np.asarray(solution.y_events[0][0], dtype=float)
            threshold = (
                fast.hysteresis_off_v
                if relay_before == 1
                else fast.hysteresis_on_v
            )
            event_delta_p = float(
                proton_motive_force(event_state[0], event_state[1], fast)
            )
            current_relay = 1 - relay_before
            event_records.append(
                {
                    "time": event_time,
                    "from_relay": relay_before,
                    "to_relay": current_relay,
                    "threshold_v": threshold,
                    "delta_p_v": event_delta_p,
                    "delta_psi_v": float(event_state[0]),
                    "delta_pH": float(event_state[1]),
                    "slow_state": float(np.clip(event_state[2], 0.0, 1.0)),
                    "direction": "rising_off" if relay_before == 1 else "falling_on",
                    "phase": phase_index,
                    "guard_residual_v": abs(event_delta_p - threshold),
                }
            )
            state = np.array(
                (
                    max(event_state[0], 0.0),
                    max(event_state[1], 0.0),
                    float(np.clip(event_state[2], 0.0, 1.0)),
                ),
                dtype=float,
            )
            current_time = event_time

        current_time = sub_end

    if not segments:
        raise RuntimeError("Coupled hybrid integration produced no segment.")

    segment_starts = np.array([segment[0] for segment in segments], dtype=float)
    sample_segment = np.searchsorted(segment_starts, time, side="right") - 1
    sample_segment = np.clip(sample_segment, 0, len(segments) - 1)
    sampled_state = np.empty((3, len(time)), dtype=float)
    relay = np.empty(len(time), dtype=int)
    for index in np.unique(sample_segment):
        mask = sample_segment == index
        _, _, segment_relay, dense_solution = segments[int(index)]
        sampled_state[:, mask] = dense_solution(time[mask])
        relay[mask] = segment_relay

    delta_psi = np.maximum(sampled_state[0], 0.0)
    delta_ph = np.maximum(sampled_state[1], 0.0)
    slow_state = np.clip(sampled_state[2], 0.0, 1.0)
    chemical_voltage = fast.z_t_v_per_ph * delta_ph
    delta_p = np.asarray(proton_motive_force(delta_psi, delta_ph, fast), dtype=float)
    cycle_modulation = np.clip(1.0 - slow_state, 0.0, 1.0)
    engagement = cycle_modulation * relay + slow_state * p.steady_engagement

    source_gain_program, atp_return_load_program = (
        _evaluate_nominal_forcing_array(time)
    )
    restriction = _evaluate_stimulus_array(restriction_input, time)
    recovery = _evaluate_stimulus_array(recovery_input, time)

    source_gain_effective = ETC_SOURCE_GAIN_MEAN + cycle_modulation * (
        source_gain_program - ETC_SOURCE_GAIN_MEAN
    )
    atp_return_load_effective = ATP_RETURN_LOAD_MEAN + cycle_modulation * (
        atp_return_load_program - ATP_RETURN_LOAD_MEAN
    )
    backpressure = np.clip(1.0 - delta_p / fast.pump_reversal_v, 0.0, 1.0)
    regulated_source = engagement * (
        1.0 + fast.cell_cycle_pump_gain * source_gain_effective
    )
    normalized_source = (
        fast.basal_pump_fraction
        + (1.0 - fast.basal_pump_fraction) * regulated_source
    )
    pump = normalized_source * backpressure
    atp = (
        fast.atp_load_conductance
        * atp_return_load_effective
        * np.maximum(delta_p, 0.0)
        / fast.reference_voltage_v
    )
    leak = (
        fast.proton_leak_conductance
        * np.maximum(delta_p, 0.0)
        / fast.reference_voltage_v
    )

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
        "event_slow_state": np.array(
            [record["slow_state"] for record in event_records], dtype=float
        ),
        "event_direction": np.array(
            [record["direction"] for record in event_records], dtype="U24"
        ),
        "event_phase": np.array(
            [record["phase"] for record in event_records], dtype=int
        ),
        "event_guard_residual_v": np.array(
            [record["guard_residual_v"] for record in event_records], dtype=float
        ),
    }

    return {
        "time": time,
        "delta_psi": delta_psi,
        "delta_pH": delta_ph,
        "chemical_voltage": chemical_voltage,
        "delta_p": delta_p,
        "slow_state": slow_state,
        "cycle_modulation": cycle_modulation,
        "relay": relay,
        "engagement": engagement,
        "etc_source_gain_program": source_gain_program,
        "atp_return_load_program": atp_return_load_program,
        "restriction_input": restriction,
        "recovery_input": recovery,
        "pump_flux_equivalent": pump,
        "atp_return_flux_equivalent": atp,
        "leak_flux_equivalent": leak,
        **event_columns,
    }


def window_metrics(
    result: dict[str, np.ndarray],
    start: float,
    end: float,
) -> dict[str, float]:
    """Quantify electrochemical trajectory variation in a time window."""

    if end <= start:
        raise ValueError("Metric window must have end > start.")
    time = result["time"]
    mask = (time >= start) & (time <= end)
    if np.count_nonzero(mask) < 3:
        raise ValueError("Metric window contains fewer than three samples.")
    delta_psi = result["delta_psi"][mask]
    chemical = result["chemical_voltage"][mask]
    delta_p = result["delta_p"][mask]
    relay = result["relay"][mask]
    scale_psi = 0.035
    scale_h = 0.012
    path_length = np.sum(
        np.sqrt(
            (np.diff(delta_psi) / scale_psi) ** 2
            + (np.diff(chemical) / scale_h) ** 2
        )
    )
    duration = float(time[mask][-1] - time[mask][0])
    return {
        "mean_slow_state": float(np.mean(result["slow_state"][mask])),
        "mean_cycle_modulation": float(
            np.mean(result["cycle_modulation"][mask])
        ),
        "delta_psi_span_mV": float(1000 * np.ptp(delta_psi)),
        "delta_pH_span": float(np.ptp(result["delta_pH"][mask])),
        "delta_p_span_mV": float(1000 * np.ptp(delta_p)),
        "state_space_path_per_cycle": float(path_length / duration),
        "relay_switches_per_cycle": float(
            np.count_nonzero(np.diff(relay)) / duration
        ),
    }


def _integrate_slow_state_segment(
    initial_z: float,
    duration: float,
    restriction_input: float,
    recovery_input: float,
    parameters: EnergeticStateReversalParameters,
    *,
    relative_tolerance: float = 1e-10,
    absolute_tolerance: float = 1e-12,
) -> float:
    """Integrate the autonomous 1D slow-state ODE over a constant-input segment."""

    z0 = float(np.clip(initial_z, 0.0, 1.0))
    if duration <= 0.0:
        return z0

    def right_hand_side(_time: float, values: np.ndarray) -> np.ndarray:
        raw_z = float(values[0])
        z = 0.0 if raw_z < 0.0 else (1.0 if raw_z > 1.0 else raw_z)
        landscape = (
            parameters.landscape_strength
            * z
            * (1.0 - z)
            * (z - parameters.separatrix)
        )
        tilt = restriction_input * (1.0 - z) - recovery_input * z
        return np.array(((landscape + tilt) / parameters.commitment_time,), dtype=float)

    solution = solve_ivp(
        right_hand_side,
        (0.0, float(duration)),
        np.array((z0,), dtype=float),
        method="DOP853",
        rtol=relative_tolerance,
        atol=absolute_tolerance,
    )
    if not solution.success:
        raise RuntimeError(f"Slow-state integration failed: {solution.message}")
    return float(np.clip(solution.y[0, -1], 0.0, 1.0))


def simulate_slow_state_only(
    *,
    initial_slow_state: float,
    pulse_amplitude: float,
    pulse_duration: float,
    direction: str,
    washout_duration: float = 8.0,
    parameters: EnergeticStateReversalParameters | None = None,
    steps_per_cycle: int = 800,
    relative_tolerance: float = 1e-10,
    absolute_tolerance: float = 1e-12,
) -> float:
    """Adaptive DOP853 dose-duration classification with exact pulse splitting.

    ``steps_per_cycle`` is retained for API compatibility; integration uses
    adaptive ``DOP853`` split exactly at ``t = pulse_duration``.
    """

    p = parameters or EnergeticStateReversalParameters()
    p.validate()
    if direction not in {"restriction", "recovery"}:
        raise ValueError("direction must be 'restriction' or 'recovery'.")
    if min(pulse_amplitude, pulse_duration, washout_duration) < 0:
        raise ValueError(
            "Pulse and input-free recovery durations must be non-negative."
        )
    if steps_per_cycle < 1:
        raise ValueError("steps_per_cycle must be positive.")
    if min(relative_tolerance, absolute_tolerance) <= 0:
        raise ValueError("Integration tolerances must be positive.")

    u_restrict = float(pulse_amplitude) if direction == "restriction" else 0.0
    u_recover = float(pulse_amplitude) if direction == "recovery" else 0.0
    z_after_pulse = _integrate_slow_state_segment(
        initial_slow_state,
        pulse_duration,
        u_restrict,
        u_recover,
        p,
        relative_tolerance=relative_tolerance,
        absolute_tolerance=absolute_tolerance,
    )
    return _integrate_slow_state_segment(
        z_after_pulse,
        washout_duration,
        0.0,
        0.0,
        p,
        relative_tolerance=relative_tolerance,
        absolute_tolerance=absolute_tolerance,
    )


def simulate_slow_state_batch(
    *,
    initial_slow_state: float,
    pulse_amplitudes: Sequence[float] | np.ndarray,
    pulse_duration: float,
    direction: str,
    washout_duration: float = 8.0,
    parameters: EnergeticStateReversalParameters | None = None,
    relative_tolerance: float = 1e-10,
    absolute_tolerance: float = 1e-12,
) -> np.ndarray:
    """Vectorized adaptive DOP853 slow-state scan over pulse amplitudes."""

    p = parameters or EnergeticStateReversalParameters()
    p.validate()
    if direction not in {"restriction", "recovery"}:
        raise ValueError("direction must be 'restriction' or 'recovery'.")
    amplitudes = np.asarray(pulse_amplitudes, dtype=float)
    if amplitudes.ndim != 1 or amplitudes.size == 0:
        raise ValueError("pulse_amplitudes must be a non-empty 1D sequence.")
    if np.any(amplitudes < 0) or min(pulse_duration, washout_duration) < 0:
        raise ValueError(
            "Pulse amplitudes and durations must be non-negative."
        )
    if min(relative_tolerance, absolute_tolerance) <= 0:
        raise ValueError("Integration tolerances must be positive.")

    state = np.full(
        amplitudes.shape, float(np.clip(initial_slow_state, 0.0, 1.0)), dtype=float
    )
    lam = p.landscape_strength
    theta = p.separatrix
    inv_tau = 1.0 / p.commitment_time

    def integrate_segment(
        y0: np.ndarray,
        duration: float,
        u_res: np.ndarray | float,
        u_rec: np.ndarray | float,
    ) -> np.ndarray:
        if duration <= 0.0:
            return np.clip(y0, 0.0, 1.0)

        def rhs(_time: float, values: np.ndarray) -> np.ndarray:
            z = np.clip(values, 0.0, 1.0)
            landscape = lam * z * (1.0 - z) * (z - theta)
            tilt = u_res * (1.0 - z) - u_rec * z
            return (landscape + tilt) * inv_tau

        solution = solve_ivp(
            rhs,
            (0.0, float(duration)),
            np.clip(y0, 0.0, 1.0),
            method="DOP853",
            rtol=relative_tolerance,
            atol=absolute_tolerance,
        )
        if not solution.success:
            raise RuntimeError(f"Batch slow-state integration failed: {solution.message}")
        return np.clip(solution.y[:, -1], 0.0, 1.0)

    u_restrict = amplitudes if direction == "restriction" else 0.0
    u_recover = amplitudes if direction == "recovery" else 0.0
    z_after_pulse = integrate_segment(state, pulse_duration, u_restrict, u_recover)
    return integrate_segment(z_after_pulse, washout_duration, 0.0, 0.0)
