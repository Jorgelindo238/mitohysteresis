"""Synthetic discrimination and identifiability analyses for the fast model.

Three ranked controller families share the same reduced electrochemical plant:

* an event-localized two-threshold relay;
* memoryless sigmoidal feedback;
* a smooth single-threshold command with first-order controller relaxation.

Each ranked family is fitted jointly with the five adjustable plant nuisance
parameters.  All trajectories use segmented adaptive DOP853 integration on
matched output grids.  The ideal instantaneous single-threshold comparator is
retained only as a numerical diagnostic and is never included in the ranking.

The analyses are deliberately synthetic.  They test whether a protocol panel
can recover the generating family under a stated plant and Gaussian
observation model; they do not establish that mitochondria implement any
candidate controller.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, replace
from typing import Iterable

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

from src.electrochemical_hysteresis import ElectrochemicalParameters


RANKED_CONTROLLER_KINDS = (
    "two_threshold_relay",
    "memoryless_sigmoid",
    "single_threshold_relaxation",
)

DIAGNOSTIC_CONTROLLER_KINDS = ("single_threshold_ablation",)

CONTROLLER_KINDS = RANKED_CONTROLLER_KINDS + DIAGNOSTIC_CONTROLLER_KINDS

PLANT_FIT_PARAMETER_NAMES = (
    "electrical_storage_time",
    "chemical_storage_time",
    "proton_leak_conductance",
    "atp_load_conductance",
    "cell_cycle_pump_gain",
)

OBSERVATION_NOISE = {
    "delta_psi_sd_v": 0.0020,
    "delta_pH_sd": 0.020,
}

DEFAULT_MAX_INTERNAL_STEP = 1.0 / 64.0
DEFAULT_RELATIVE_TOLERANCE = 1e-9
DEFAULT_ABSOLUTE_TOLERANCE = 1e-11

CALIBRATION_PROTOCOLS = (
    "comparison_leak_pulse",
    "comparison_source_pulse",
)

CALIBRATION_INITIAL_STATES = {
    "comparison_leak_pulse": {
        "initial_delta_psi": 0.135,
        "initial_delta_ph": 0.610,
        "initial_command": 1.0,
    },
    "comparison_source_pulse": {
        "initial_delta_psi": 0.150,
        "initial_delta_ph": 0.640,
        "initial_command": 0.0,
    },
}

INFERENCE_PROTOCOLS = (
    "baseline",
    "calibration_leak_pulse",
    "calibration_source_pulse",
    "calibration_demand_pulse",
)

HELDOUT_PROTOCOLS = (
    "heldout_source_triangle",
    "heldout_mixed_sequence",
)

RECOVERY_PARAMETER_NAMES = (
    "electrical_storage_time",
    "chemical_storage_time",
    "proton_leak_conductance",
    "atp_load_conductance",
    "cell_cycle_pump_gain",
    "hysteresis_on_v",
    "hysteresis_off_v",
)


@dataclass(frozen=True)
class ControllerSettings:
    """Parameters used only by the alternative controller hypotheses."""

    center_v: float = 0.1725
    width_v: float = 0.035
    sigmoid_slope_v: float = 0.006
    relaxation_time_cycles: float = 0.080

    @classmethod
    def from_parameters(
        cls,
        parameters: ElectrochemicalParameters,
    ) -> "ControllerSettings":
        return cls(
            center_v=0.5
            * (parameters.hysteresis_on_v + parameters.hysteresis_off_v),
            width_v=parameters.hysteresis_off_v - parameters.hysteresis_on_v,
        )


def _cell_cycle_program(
    phase_coordinate: float,
    schedule_variant: str = "nominal",
) -> tuple[int, float, float]:
    """Return the prescribed phase program, including structural alternatives."""

    s = phase_coordinate % 1.0
    if schedule_variant == "phase_boundaries_early":
        b1, b2, b3 = 0.22, 0.36, 0.77
    elif schedule_variant == "phase_boundaries_late":
        b1, b2, b3 = 0.28, 0.44, 0.83
    else:
        b1, b2, b3 = 0.25, 0.40, 0.80

    if s < b1:
        phase, source, demand = 0, 0.72, 0.46
    elif s < b2:
        phase, source, demand = 1, 1.00, 0.72
    elif s < b3:
        progress = (s - b2) / (b3 - b2)
        phase, source, demand = 2, 0.72 - 0.40 * progress, 0.64 + 0.10 * progress
    else:
        phase, source, demand = 3, 0.12, 0.82

    if schedule_variant == "source_program_low":
        source *= 0.90
    elif schedule_variant == "source_program_high":
        source *= 1.10
    return phase, source, demand


def protocol_scales(protocol: str, time_cycles: float) -> tuple[float, float, float]:
    """Return time-dependent ETC-source, leak, and ATP-return scale factors."""

    pump_scale = 1.0
    leak_scale = 1.0
    demand_scale = 1.0

    if protocol == "baseline":
        pass
    elif protocol == "comparison_leak_pulse":
        if 0.20 <= time_cycles < 0.65:
            leak_scale = 1.55
    elif protocol == "comparison_source_pulse":
        if 0.25 <= time_cycles < 0.70:
            pump_scale = 0.62
    elif protocol == "calibration_leak_pulse":
        if 2.00 <= time_cycles < 3.35:
            leak_scale = 1.55
    elif protocol == "calibration_source_pulse":
        if 2.15 <= time_cycles < 3.30:
            pump_scale = 0.62
    elif protocol == "calibration_demand_pulse":
        if 2.10 <= time_cycles < 3.30:
            demand_scale = 1.35
    elif protocol == "heldout_source_triangle":
        if 2.0 <= time_cycles < 3.5:
            fraction = (time_cycles - 2.0) / 1.5
            pump_scale = 1.0 - 0.52 * fraction
        elif 3.5 <= time_cycles < 5.0:
            fraction = (time_cycles - 3.5) / 1.5
            pump_scale = 0.48 + 0.52 * fraction
    elif protocol == "heldout_mixed_sequence":
        if 2.25 <= time_cycles < 3.05:
            leak_scale = 1.70
        if 2.75 <= time_cycles < 3.80:
            pump_scale = 0.68
        if 3.45 <= time_cycles < 4.25:
            demand_scale = 1.38
    else:
        raise ValueError(f"Unknown protocol: {protocol}")
    return pump_scale, leak_scale, demand_scale


def _stable_sigmoid(value: float) -> float:
    if value >= 0:
        exponential = math.exp(-value)
        return 1.0 / (1.0 + exponential)
    exponential = math.exp(value)
    return exponential / (1.0 + exponential)


def _fluxes(
    delta_p: float,
    command: float,
    source_gain: float,
    atp_return_load: float,
    parameters: ElectrochemicalParameters,
    pump_scale: float,
    leak_scale: float,
    demand_scale: float,
    flux_law: str,
) -> tuple[float, float, float]:
    """Evaluate nominal or structurally perturbed return laws."""

    positive_pmf = max(delta_p, 0.0)
    backpressure = min(
        max(1.0 - positive_pmf / parameters.pump_reversal_v, 0.0),
        1.0,
    )
    basal_fraction = parameters.basal_pump_fraction
    if flux_law == "basal_source_zero":
        basal_fraction = 0.0
    elif flux_law == "basal_source_005":
        basal_fraction = 0.05
    elif flux_law == "basal_source_010":
        basal_fraction = 0.10
    elif flux_law == "basal_source_025":
        basal_fraction = 0.25
    elif flux_law == "basal_source_050":
        basal_fraction = 0.50
    regulated_source = command * (
        1.0 + parameters.cell_cycle_pump_gain * source_gain
    )
    normalized_source = (
        basal_fraction + (1.0 - basal_fraction) * regulated_source
    )
    pump = pump_scale * normalized_source * backpressure
    normalized = positive_pmf / parameters.reference_voltage_v
    atp = (
        parameters.atp_load_conductance
        * demand_scale
        * atp_return_load
        * normalized
    )
    leak = parameters.proton_leak_conductance * leak_scale * normalized

    reference_pmf = 0.175
    if flux_law in {"quadratic_leak", "combined_nonlinear"}:
        leak *= positive_pmf / reference_pmf
    if flux_law in {"saturating_return", "combined_nonlinear"}:
        half_saturation = 0.080
        atp *= (half_saturation + reference_pmf) / (
            half_saturation + positive_pmf
        )
    if flux_law not in {
        "linear",
        "quadratic_leak",
        "saturating_return",
        "combined_nonlinear",
        "basal_source_zero",
        "basal_source_005",
        "basal_source_010",
        "basal_source_025",
        "basal_source_050",
    }:
        raise ValueError(f"Unknown flux law: {flux_law}")
    return pump, atp, leak


def _schedule_boundaries(schedule_variant: str) -> tuple[float, float, float]:
    if schedule_variant == "phase_boundaries_early":
        return 0.22, 0.36, 0.77
    if schedule_variant == "phase_boundaries_late":
        return 0.28, 0.44, 0.83
    return 0.25, 0.40, 0.80


def _next_program_boundary(time_cycles: float, schedule_variant: str) -> float:
    """Return the next exact phase-program discontinuity."""

    base = math.floor(time_cycles)
    tolerance = 64.0 * np.finfo(float).eps * max(1.0, abs(time_cycles))
    for boundary in (*_schedule_boundaries(schedule_variant), 1.0):
        candidate = base + boundary
        if candidate > time_cycles + tolerance:
            return float(candidate)
    return float(base + 1.0)


def _protocol_knots(protocol: str) -> tuple[float, ...]:
    """Return all discontinuities or slope changes in one imposed protocol."""

    knots = {
        "baseline": (),
        "comparison_leak_pulse": (0.20, 0.65),
        "comparison_source_pulse": (0.25, 0.70),
        "calibration_leak_pulse": (2.00, 3.35),
        "calibration_source_pulse": (2.15, 3.30),
        "calibration_demand_pulse": (2.10, 3.30),
        "heldout_source_triangle": (2.00, 3.50, 5.00),
        "heldout_mixed_sequence": (2.25, 2.75, 3.05, 3.45, 3.80, 4.25),
    }
    if protocol not in knots:
        raise ValueError(f"Unknown protocol: {protocol}")
    return knots[protocol]


def _next_protocol_boundary(time_cycles: float, protocol: str) -> float:
    tolerance = 64.0 * np.finfo(float).eps * max(1.0, abs(time_cycles))
    for boundary in _protocol_knots(protocol):
        if boundary > time_cycles + tolerance:
            return float(boundary)
    return float("inf")


def _balance_derivatives(
    delta_psi: float,
    delta_ph: float,
    command: float,
    source_gain: float,
    atp_return_load: float,
    parameters: ElectrochemicalParameters,
    pump_scale: float,
    leak_scale: float,
    demand_scale: float,
    flux_law: str,
) -> tuple[float, float]:
    delta_p = delta_psi + parameters.z_t_v_per_ph * delta_ph
    pump, atp, leak = _fluxes(
        delta_p,
        command,
        source_gain,
        atp_return_load,
        parameters,
        pump_scale,
        leak_scale,
        demand_scale,
        flux_law,
    )
    proton_return = atp + leak
    positive_pmf = max(delta_p, 1e-12)
    electrical_share = float(np.clip(delta_psi / positive_pmf, 0.0, 1.0))
    chemical_voltage = parameters.z_t_v_per_ph * delta_ph
    chemical_share = float(
        np.clip(chemical_voltage / positive_pmf, 0.0, 1.0)
    )
    d_delta_psi = (
        parameters.reference_voltage_v
        * (
            parameters.electrical_partition * pump
            - electrical_share * proton_return
        )
        / parameters.electrical_storage_time
    )
    d_chemical_voltage = (
        parameters.reference_voltage_v
        * (
            (1.0 - parameters.electrical_partition) * pump
            - chemical_share * proton_return
        )
        / parameters.chemical_storage_time
    )
    return d_delta_psi, d_chemical_voltage / parameters.z_t_v_per_ph


def simulate_competitor(
    parameters: ElectrochemicalParameters | None = None,
    *,
    controller_kind: str = "two_threshold_relay",
    controller_settings: ControllerSettings | None = None,
    protocol: str = "baseline",
    cycles: int = 6,
    steps_per_cycle: int = 300,
    initial_delta_psi: float = 0.115,
    initial_delta_ph: float = 0.55,
    initial_command: float = 1.0,
    schedule_variant: str = "nominal",
    flux_law: str = "linear",
    max_internal_step: float = DEFAULT_MAX_INTERNAL_STEP,
    relative_tolerance: float = DEFAULT_RELATIVE_TOLERANCE,
    absolute_tolerance: float = DEFAULT_ABSOLUTE_TOLERANCE,
) -> dict[str, np.ndarray]:
    """Simulate one candidate with segmented adaptive DOP853 integration.

    ``steps_per_cycle`` controls only the common output grid.  Program and
    protocol boundaries are exact segment boundaries.  The two-threshold
    relay is integrated in fixed modes and each switch is localized by an
    active directed PMF event, matching the core hybrid semantics.  The
    sigmoid and relaxation candidates use the same solver, tolerances,
    internal-step cap, and output grid.
    """

    p = parameters or ElectrochemicalParameters()
    p.validate()
    if controller_kind not in CONTROLLER_KINDS:
        raise ValueError(f"Unknown controller kind: {controller_kind}")
    settings = controller_settings or ControllerSettings.from_parameters(p)
    if settings.width_v <= 0 or settings.sigmoid_slope_v <= 0:
        raise ValueError("Controller width and sigmoid slope must be positive.")
    if settings.relaxation_time_cycles <= 0:
        raise ValueError("Controller relaxation time must be positive.")
    if cycles < 1 or steps_per_cycle < 1:
        raise ValueError("cycles and steps_per_cycle must be positive.")
    if max_internal_step <= 0:
        raise ValueError("max_internal_step must be positive.")
    if min(relative_tolerance, absolute_tolerance) <= 0:
        raise ValueError("Integration tolerances must be positive.")
    _protocol_knots(protocol)

    final_time = float(cycles)
    time = np.linspace(0.0, final_time, cycles * steps_per_cycle + 1)
    relay_kind = controller_kind == "two_threshold_relay"
    relaxation_kind = controller_kind == "single_threshold_relaxation"
    state = np.array(
        (
            initial_delta_psi,
            initial_delta_ph,
            *(
                (float(np.clip(initial_command, 0.0, 1.0)),)
                if relaxation_kind
                else ()
            ),
        ),
        dtype=float,
    )
    if np.any(state[:2] < 0):
        raise ValueError("Initial electrochemical states must be non-negative.")

    on_threshold = settings.center_v - 0.5 * settings.width_v
    off_threshold = settings.center_v + 0.5 * settings.width_v
    if relay_kind:
        if not 0 < on_threshold < off_threshold < p.pump_reversal_v:
            raise ValueError("Relay thresholds must be ordered below pump reversal.")
    elif not 0 < settings.center_v < p.pump_reversal_v:
        raise ValueError("Smooth-controller center must lie below pump reversal.")
    current_relay = int(initial_command >= 0.5)
    initial_delta_p = float(state[0] + p.z_t_v_per_ph * state[1])
    event_records: list[dict[str, float | int | str]] = []
    if relay_kind:
        projected_relay = current_relay
        if current_relay == 0 and initial_delta_p <= on_threshold:
            projected_relay = 1
        elif current_relay == 1 and initial_delta_p >= off_threshold:
            projected_relay = 0
        if projected_relay != current_relay:
            event_records.append(
                {
                    "time": 0.0,
                    "from_relay": current_relay,
                    "to_relay": projected_relay,
                    "threshold_v": (
                        off_threshold if current_relay == 1 else on_threshold
                    ),
                    "delta_p_v": initial_delta_p,
                    "direction": "initial_projection",
                }
            )
            current_relay = projected_relay

    segments: list[tuple[float, float, int, object]] = []
    total_nfev = 0
    current_time = 0.0
    time_tolerance = 64.0 * np.finfo(float).eps * max(1.0, final_time)
    while current_time < final_time - time_tolerance:
        segment_end = min(
            _next_program_boundary(current_time, schedule_variant),
            _next_protocol_boundary(current_time, protocol),
            final_time,
        )
        mode_at_start = current_relay

        def right_hand_side(
            evaluation_time: float,
            values: np.ndarray,
        ) -> np.ndarray:
            # Retain left-limit inputs at the terminal point of a segment;
            # the next segment supplies the right-limit values.
            input_time = evaluation_time
            if evaluation_time >= segment_end:
                input_time = float(np.nextafter(segment_end, current_time))
            _, source_gain, demand = _cell_cycle_program(
                input_time,
                schedule_variant,
            )
            pump_scale, leak_scale, demand_scale = protocol_scales(
                protocol,
                input_time,
            )
            delta_p = float(values[0] + p.z_t_v_per_ph * values[1])
            if relay_kind:
                command_value = float(mode_at_start)
            elif controller_kind == "memoryless_sigmoid":
                command_value = _stable_sigmoid(
                    (settings.center_v - delta_p)
                    / settings.sigmoid_slope_v
                )
            elif controller_kind == "single_threshold_ablation":
                # The ideal discontinuous comparator has a sliding/chattering
                # singularity when coupled directly to this plant.  Retain it
                # only as an explicitly regularized diagnostic, never as a
                # ranked candidate.
                command_value = _stable_sigmoid(
                    (settings.center_v - delta_p)
                    / min(settings.sigmoid_slope_v, 0.001)
                )
            else:
                command_value = float(np.clip(values[2], 0.0, 1.0))
            dpsi, dph = _balance_derivatives(
                float(values[0]),
                float(values[1]),
                command_value,
                source_gain,
                demand,
                p,
                pump_scale,
                leak_scale,
                demand_scale,
                flux_law,
            )
            if not relaxation_kind:
                return np.array((dpsi, dph), dtype=float)
            target = _stable_sigmoid(
                (settings.center_v - delta_p)
                / settings.sigmoid_slope_v
            )
            dcommand = (
                target - float(values[2])
            ) / settings.relaxation_time_cycles
            return np.array((dpsi, dph, dcommand), dtype=float)

        events = None
        if relay_kind:
            threshold = off_threshold if mode_at_start == 1 else on_threshold

            def active_guard(
                _evaluation_time: float,
                values: np.ndarray,
            ) -> float:
                return float(
                    values[0] + p.z_t_v_per_ph * values[1] - threshold
                )

            active_guard.terminal = True
            active_guard.direction = 1.0 if mode_at_start == 1 else -1.0
            events = active_guard

        solution = solve_ivp(
            right_hand_side,
            (current_time, segment_end),
            state,
            method="DOP853",
            dense_output=True,
            events=events,
            max_step=max_internal_step,
            rtol=relative_tolerance,
            atol=absolute_tolerance,
        )
        if not solution.success or solution.sol is None:
            raise RuntimeError(
                f"Adaptive competitor integration failed: {solution.message}"
            )
        total_nfev += int(solution.nfev)
        solved_end = float(solution.t[-1])
        segments.append(
            (current_time, solved_end, mode_at_start, solution.sol)
        )
        state = np.asarray(solution.y[:, -1], dtype=float)
        state[:2] = np.maximum(state[:2], 0.0)
        if relaxation_kind:
            state[2] = float(np.clip(state[2], 0.0, 1.0))
        current_time = solved_end

        event_found = bool(
            relay_kind
            and solution.t_events is not None
            and solution.t_events[0].size
        )
        if event_found:
            event_time = float(solution.t_events[0][0])
            event_state = np.asarray(solution.y_events[0][0], dtype=float)
            current_relay = 1 - mode_at_start
            event_records.append(
                {
                    "time": event_time,
                    "from_relay": mode_at_start,
                    "to_relay": current_relay,
                    "threshold_v": (
                        off_threshold if mode_at_start == 1 else on_threshold
                    ),
                    "delta_p_v": float(
                        event_state[0] + p.z_t_v_per_ph * event_state[1]
                    ),
                    "direction": (
                        "rising_off" if mode_at_start == 1 else "falling_on"
                    ),
                }
            )
            state = event_state
            current_time = event_time

    if not segments:
        raise RuntimeError("Adaptive integration produced no segments.")

    segment_starts = np.asarray(
        [segment[0] for segment in segments],
        dtype=float,
    )
    segment_indices = np.searchsorted(
        segment_starts,
        time,
        side="right",
    ) - 1
    segment_indices = np.clip(segment_indices, 0, len(segments) - 1)
    sampled = np.empty((len(state), len(time)), dtype=float)
    sampled_relay = np.empty(len(time), dtype=int)
    for segment_index in np.unique(segment_indices):
        mask = segment_indices == segment_index
        _, _, segment_relay, dense_solution = segments[int(segment_index)]
        sampled[:, mask] = dense_solution(time[mask])
        sampled_relay[mask] = segment_relay
    sampled[:2] = np.maximum(sampled[:2], 0.0)
    delta_psi = sampled[0]
    delta_ph = sampled[1]
    delta_p = delta_psi + p.z_t_v_per_ph * delta_ph

    if relay_kind:
        command = sampled_relay.astype(float)
    elif controller_kind == "memoryless_sigmoid":
        command = np.asarray(
            [
                _stable_sigmoid(
                    (settings.center_v - value)
                    / settings.sigmoid_slope_v
                )
                for value in delta_p
            ],
            dtype=float,
        )
    elif controller_kind == "single_threshold_ablation":
        command = np.asarray(
            [
                _stable_sigmoid(
                    (settings.center_v - value)
                    / min(settings.sigmoid_slope_v, 0.001)
                )
                for value in delta_p
            ],
            dtype=float,
        )
    else:
        command = np.clip(sampled[2], 0.0, 1.0)

    phase = np.empty(len(time), dtype=int)
    source_gain = np.empty(len(time))
    demand = np.empty(len(time))
    pump_scale_trace = np.empty(len(time))
    leak_scale_trace = np.empty(len(time))
    demand_scale_trace = np.empty(len(time))
    pump = np.empty(len(time))
    atp = np.empty(len(time))
    leak = np.empty(len(time))
    for index, output_time in enumerate(time):
        phase[index], source_gain[index], demand[index] = _cell_cycle_program(
            float(output_time),
            schedule_variant,
        )
        (
            pump_scale_trace[index],
            leak_scale_trace[index],
            demand_scale_trace[index],
        ) = protocol_scales(protocol, float(output_time))
        pump[index], atp[index], leak[index] = _fluxes(
            float(delta_p[index]),
            float(command[index]),
            float(source_gain[index]),
            float(demand[index]),
            p,
            float(pump_scale_trace[index]),
            float(leak_scale_trace[index]),
            float(demand_scale_trace[index]),
            flux_law,
        )

    return {
        "time": time,
        "phase": phase,
        "delta_psi": delta_psi,
        "delta_pH": delta_ph,
        "delta_p": delta_p,
        "command": command,
        "etc_source_gain": source_gain,
        "atp_return_load": demand,
        "pump_scale": pump_scale_trace,
        "leak_scale": leak_scale_trace,
        "demand_scale": demand_scale_trace,
        "pump_flux_equivalent": pump,
        "atp_return_flux_equivalent": atp,
        "leak_flux_equivalent": leak,
        "event_time": np.asarray(
            [record["time"] for record in event_records],
            dtype=float,
        ),
        "event_direction": np.asarray(
            [record["direction"] for record in event_records],
            dtype="U24",
        ),
        "event_delta_p_v": np.asarray(
            [record["delta_p_v"] for record in event_records],
            dtype=float,
        ),
        "solver_method": np.asarray(["DOP853"]),
        "solver_relative_tolerance": np.asarray([relative_tolerance]),
        "solver_absolute_tolerance": np.asarray([absolute_tolerance]),
        "solver_max_internal_step": np.asarray([max_internal_step]),
        "solver_segment_count": np.asarray([len(segments)], dtype=int),
        "solver_nfev": np.asarray([total_nfev], dtype=int),
    }


def event_table(result: dict[str, np.ndarray]) -> list[dict[str, float | str]]:
    """Return exact relay events or interpolated continuous-command crossings."""

    exact_times = np.asarray(result.get("event_time", ()), dtype=float)
    exact_directions = np.asarray(result.get("event_direction", ()))
    if exact_times.size:
        events = []
        for time_cycles, direction in zip(exact_times, exact_directions):
            if str(direction) == "initial_projection":
                continue
            events.append(
                {
                    "time_cycles": float(time_cycles),
                    "direction": (
                        "engage"
                        if str(direction) == "falling_on"
                        else "disengage"
                    ),
                }
            )
        return events

    q = result["command"]
    time = result["time"]
    events: list[dict[str, float | str]] = []
    for index in np.flatnonzero((q[:-1] - 0.5) * (q[1:] - 0.5) <= 0):
        if q[index] == q[index + 1]:
            continue
        fraction = (0.5 - q[index]) / (q[index + 1] - q[index])
        crossing = time[index] + fraction * (time[index + 1] - time[index])
        events.append(
            {
                "time_cycles": float(crossing),
                "direction": "engage" if q[index + 1] > q[index] else "disengage",
            }
        )
    return events


def _event_metrics(
    truth: dict[str, np.ndarray],
    candidate: dict[str, np.ndarray],
    *,
    ignore_before: float = 1.0,
) -> dict[str, float | int]:
    true_events = [
        item for item in event_table(truth) if item["time_cycles"] >= ignore_before
    ]
    candidate_events = [
        item for item in event_table(candidate) if item["time_cycles"] >= ignore_before
    ]
    timing_errors: list[float] = []
    unmatched = 0
    for direction in ("engage", "disengage"):
        true_times = [
            float(item["time_cycles"])
            for item in true_events
            if item["direction"] == direction
        ]
        candidate_times = [
            float(item["time_cycles"])
            for item in candidate_events
            if item["direction"] == direction
        ]
        pair_count = min(len(true_times), len(candidate_times))
        timing_errors.extend(
            abs(true_times[index] - candidate_times[index])
            for index in range(pair_count)
        )
        unmatched += abs(len(true_times) - len(candidate_times))
    return {
        "true_event_count": len(true_events),
        "candidate_event_count": len(candidate_events),
        "unmatched_event_count": unmatched,
        "matched_event_time_mae_cycles": (
            float(np.mean(timing_errors)) if timing_errors else float("nan")
        ),
    }


def _observations(
    result: dict[str, np.ndarray],
    *,
    sample_count: int,
    ignore_before: float = 1.0,
) -> np.ndarray:
    targets = np.linspace(
        ignore_before,
        float(result["time"][-1]),
        sample_count,
    )
    return np.concatenate(
        (
            np.interp(targets, result["time"], result["delta_psi"]),
            np.interp(targets, result["time"], result["delta_pH"]),
        )
    )


def _trajectory_metrics(
    truth: dict[str, np.ndarray],
    candidate: dict[str, np.ndarray],
    *,
    ignore_before: float = 1.0,
) -> dict[str, float]:
    mask = truth["time"] >= ignore_before
    target_time = truth["time"][mask]
    candidate_psi = np.interp(
        target_time,
        candidate["time"],
        candidate["delta_psi"],
    )
    candidate_ph = np.interp(
        target_time,
        candidate["time"],
        candidate["delta_pH"],
    )
    psi_error = candidate_psi - truth["delta_psi"][mask]
    ph_error = candidate_ph - truth["delta_pH"][mask]
    psi_range = max(float(np.ptp(truth["delta_psi"][mask])), 0.010)
    ph_range = max(float(np.ptp(truth["delta_pH"][mask])), 0.10)
    psi_nrmse = float(np.sqrt(np.mean(psi_error**2)) / psi_range)
    ph_nrmse = float(np.sqrt(np.mean(ph_error**2)) / ph_range)
    return {
        "delta_psi_nrmse": psi_nrmse,
        "delta_pH_nrmse": ph_nrmse,
        "trajectory_nrmse": float(math.sqrt(0.5 * (psi_nrmse**2 + ph_nrmse**2))),
    }


def _candidate_specification(
    controller_kind: str,
    reference: ElectrochemicalParameters,
) -> dict[str, object]:
    """Return names, bounds, scaling, and deterministic nominal values."""

    if controller_kind not in RANKED_CONTROLLER_KINDS:
        raise ValueError(f"{controller_kind} is not a ranked controller family.")
    plant_values = np.asarray(
        [getattr(reference, name) for name in PLANT_FIT_PARAMETER_NAMES],
        dtype=float,
    )
    # Broad phenomenological bounds keep the non-relay comparators from being
    # artificially penalized by the narrower ranges used during development.
    plant_lower = np.asarray((0.2, 0.5, 0.001, 0.001, 0.0), dtype=float)
    plant_upper = np.asarray((10.0, 30.0, 2.00, 5.00, 3.00), dtype=float)
    plant_scale = np.asarray((2.0, 5.4, 0.22, 0.82, 0.50), dtype=float)
    if controller_kind == "two_threshold_relay":
        controller_names = ("controller_center_v", "controller_width_v")
        controller_values = np.asarray(
            (
                0.5
                * (reference.hysteresis_on_v + reference.hysteresis_off_v),
                reference.hysteresis_off_v - reference.hysteresis_on_v,
            ),
            dtype=float,
        )
        controller_lower = np.asarray((0.100, 0.001), dtype=float)
        controller_upper = np.asarray((0.230, 0.140), dtype=float)
        controller_scale = np.asarray((0.175, 0.035), dtype=float)
    elif controller_kind == "memoryless_sigmoid":
        controller_names = ("controller_center_v", "sigmoid_slope_v")
        controller_values = np.asarray((0.1725, 0.006), dtype=float)
        controller_lower = np.asarray((0.005, 0.0001), dtype=float)
        controller_upper = np.asarray((0.235, 0.200), dtype=float)
        controller_scale = np.asarray((0.175, 0.008), dtype=float)
    else:
        controller_names = (
            "controller_center_v",
            "sigmoid_slope_v",
            "relaxation_time_cycles",
        )
        controller_values = np.asarray((0.1725, 0.006, 0.080), dtype=float)
        controller_lower = np.asarray((0.005, 0.0001, 0.001), dtype=float)
        controller_upper = np.asarray((0.235, 0.200, 3.00), dtype=float)
        controller_scale = np.asarray((0.175, 0.008, 0.10), dtype=float)
    return {
        "parameter_names": (*PLANT_FIT_PARAMETER_NAMES, *controller_names),
        "nominal": np.concatenate((plant_values, controller_values)),
        "lower": np.concatenate((plant_lower, controller_lower)),
        "upper": np.concatenate((plant_upper, controller_upper)),
        "x_scale": np.concatenate((plant_scale, controller_scale)),
    }


def _decode_candidate(
    controller_kind: str,
    values: Iterable[float],
    reference: ElectrochemicalParameters,
) -> tuple[ElectrochemicalParameters, ControllerSettings]:
    values = tuple(float(value) for value in values)
    plant_count = len(PLANT_FIT_PARAMETER_NAMES)
    fitted_plant = replace(
        reference,
        **{
            name: values[index]
            for index, name in enumerate(PLANT_FIT_PARAMETER_NAMES)
        },
    )
    controller_values = values[plant_count:]
    if controller_kind == "two_threshold_relay":
        settings = ControllerSettings(
            center_v=controller_values[0],
            width_v=controller_values[1],
        )
    elif controller_kind == "memoryless_sigmoid":
        settings = ControllerSettings(
            center_v=controller_values[0],
            sigmoid_slope_v=controller_values[1],
        )
    elif controller_kind == "single_threshold_relaxation":
        settings = ControllerSettings(
            center_v=controller_values[0],
            sigmoid_slope_v=controller_values[1],
            relaxation_time_cycles=controller_values[2],
        )
    else:
        raise ValueError(controller_kind)
    fitted_plant.validate()
    return fitted_plant, settings


def _noise_scale(sample_count: int) -> np.ndarray:
    return np.concatenate(
        (
            np.full(sample_count, OBSERVATION_NOISE["delta_psi_sd_v"]),
            np.full(sample_count, OBSERVATION_NOISE["delta_pH_sd"]),
        )
    )


def _gaussian_observation_metrics(
    observed: np.ndarray,
    predicted: np.ndarray,
    sample_count: int,
) -> dict[str, float | int]:
    sigma = _noise_scale(sample_count)
    residual = predicted - observed
    terms = (
        0.5 * (residual / sigma) ** 2
        + np.log(sigma * math.sqrt(2.0 * math.pi))
    )
    psi_terms = terms[:sample_count]
    ph_terms = terms[sample_count:]
    return {
        "observation_count": int(terms.size),
        "gaussian_nll": float(np.sum(terms)),
        "mean_gaussian_nll": float(np.mean(terms)),
        "delta_psi_gaussian_nll": float(np.sum(psi_terms)),
        "delta_pH_gaussian_nll": float(np.sum(ph_terms)),
        "weighted_rss": float(np.sum((residual / sigma) ** 2)),
    }


def fit_controller_competitors(
    parameters: ElectrochemicalParameters | None = None,
    *,
    steps_per_cycle: int = 128,
    cycles: int = 1,
    sample_count: int = 32,
    seed: int = 20260730,
    deterministic_starts: int = 5,
    max_nfev: int = 120,
) -> tuple[dict[str, dict[str, object]], dict[str, np.ndarray]]:
    """Jointly fit each ranked controller and its five plant parameters."""

    p = parameters or ElectrochemicalParameters()
    if p.basal_pump_fraction != 0.05:
        raise ValueError(
            "Model comparison requires the fixed structural b0=0.05 scenario."
        )
    if deterministic_starts not in (2, 3, 4, 5):
        raise ValueError("Use between two and five deterministic multistarts.")
    rng = np.random.default_rng(seed)
    truth = {
        protocol: simulate_competitor(
            p,
            controller_kind="two_threshold_relay",
            protocol=protocol,
            cycles=cycles,
            steps_per_cycle=steps_per_cycle,
            **CALIBRATION_INITIAL_STATES[protocol],
            max_internal_step=1.0 / 128.0,
            relative_tolerance=1e-11,
            absolute_tolerance=1e-13,
        )
        for protocol in CALIBRATION_PROTOCOLS
    }
    noisy_observations: dict[str, np.ndarray] = {}
    for protocol, result in truth.items():
        observed = _observations(
            result,
            sample_count=sample_count,
            ignore_before=0.0,
        )
        noise = rng.normal(0.0, _noise_scale(sample_count))
        noisy_observations[protocol] = observed + noise

    fits: dict[str, dict[str, object]] = {}
    expected_residual_count = (
        len(CALIBRATION_PROTOCOLS) * sample_count * 2
    )
    start_patterns = (
        np.asarray((0.88, 1.10, 1.12, 0.90, 1.10, 0.96, 1.12, 0.90)),
        np.asarray((1.12, 0.90, 0.90, 1.10, 0.88, 1.04, 0.88, 1.10)),
    )
    broad_start_fractions = (
        np.asarray(
            (0.25, 0.75, 0.75, 0.25, 0.75, 0.50, 0.75, 0.25),
            dtype=float,
        ),
        np.asarray(
            (0.75, 0.25, 0.25, 0.75, 0.25, 0.75, 0.25, 0.75),
            dtype=float,
        ),
        np.full(8, 0.50, dtype=float),
    )
    for kind in RANKED_CONTROLLER_KINDS:
        specification = _candidate_specification(kind, p)
        names = tuple(specification["parameter_names"])
        nominal = np.asarray(specification["nominal"], dtype=float)
        lower = np.asarray(specification["lower"], dtype=float)
        upper = np.asarray(specification["upper"], dtype=float)
        x_scale = np.asarray(specification["x_scale"], dtype=float)

        def residual(values: np.ndarray) -> np.ndarray:
            try:
                fitted_plant, settings = _decode_candidate(kind, values, p)
                blocks = []
                for protocol in CALIBRATION_PROTOCOLS:
                    simulated = simulate_competitor(
                        fitted_plant,
                        controller_kind=kind,
                        controller_settings=settings,
                        protocol=protocol,
                        cycles=cycles,
                        steps_per_cycle=steps_per_cycle,
                        **CALIBRATION_INITIAL_STATES[protocol],
                        max_internal_step=1.0 / 32.0,
                        relative_tolerance=1e-8,
                        absolute_tolerance=1e-10,
                    )
                    prediction = _observations(
                        simulated,
                        sample_count=sample_count,
                        ignore_before=0.0,
                    )
                    blocks.append(
                        (
                            prediction - noisy_observations[protocol]
                        )
                        / _noise_scale(sample_count)
                    )
                return np.concatenate(blocks)
            except (RuntimeError, ValueError, FloatingPointError):
                return np.full(expected_residual_count, 1e6, dtype=float)

        diagnostics = []
        optimizations = []
        for start_index in range(deterministic_starts):
            if start_index < len(start_patterns):
                pattern = start_patterns[start_index][: nominal.size]
                initial = np.clip(
                    nominal * pattern,
                    lower + 1e-9,
                    upper - 1e-9,
                )
            else:
                fractions = broad_start_fractions[
                    start_index - len(start_patterns)
                ][: nominal.size]
                initial = lower + fractions * (upper - lower)
            optimization = least_squares(
                residual,
                x0=initial,
                bounds=(lower, upper),
                x_scale=x_scale,
                diff_step=0.01,
                max_nfev=max_nfev,
                method="trf",
                ftol=1e-5,
                xtol=1e-5,
                gtol=1e-5,
            )
            weighted_rss = float(np.dot(optimization.fun, optimization.fun))
            optimizations.append(optimization)
            diagnostics.append(
                {
                    "start_index": start_index,
                    "initial_values": {
                        name: float(value)
                        for name, value in zip(names, initial)
                    },
                    "final_values": {
                        name: float(value)
                        for name, value in zip(names, optimization.x)
                    },
                    "calibration_weighted_rss": weighted_rss,
                    "optimizer_success": bool(optimization.success),
                    "optimizer_status": int(optimization.status),
                    "function_evaluations": int(optimization.nfev),
                    "message": str(optimization.message),
                }
            )
        best = min(
            optimizations,
            key=lambda item: float(np.dot(item.fun, item.fun)),
        )
        best_values = np.asarray(best.x, dtype=float)
        best_score = float(np.dot(best.fun, best.fun))
        fitted_plant, settings = _decode_candidate(kind, best_values, p)
        calibration_nll = 0.0
        for protocol in CALIBRATION_PROTOCOLS:
            prediction = _observations(
                simulate_competitor(
                    fitted_plant,
                    controller_kind=kind,
                    controller_settings=settings,
                    protocol=protocol,
                    cycles=cycles,
                    steps_per_cycle=steps_per_cycle,
                    **CALIBRATION_INITIAL_STATES[protocol],
                    max_internal_step=1.0 / 32.0,
                    relative_tolerance=1e-8,
                    absolute_tolerance=1e-10,
                ),
                sample_count=sample_count,
                ignore_before=0.0,
            )
            calibration_nll += float(
                _gaussian_observation_metrics(
                    noisy_observations[protocol],
                    prediction,
                    sample_count,
                )["gaussian_nll"]
            )
        fits[kind] = {
            "controller_kind": kind,
            "ranked_candidate": True,
            "fitted_parameter_names": list(names),
            "fitted_plant_parameters": {
                name: float(getattr(fitted_plant, name))
                for name in PLANT_FIT_PARAMETER_NAMES
            },
            "settings": asdict(settings),
            "calibration_weighted_rss": best_score,
            "calibration_gaussian_nll": calibration_nll,
            "calibration_observation_count": (
                len(CALIBRATION_PROTOCOLS) * sample_count * 2
            ),
            "fitted_parameter_count": len(best_values),
            "fixed_structural_parameters": {
                "basal_pump_fraction": p.basal_pump_fraction,
                "pump_reversal_v": p.pump_reversal_v,
                "electrical_partition": p.electrical_partition,
                "reference_voltage_v": p.reference_voltage_v,
            },
            "fit_parameter_bounds": {
                name: {"lower": float(low), "upper": float(high)}
                for name, low, high in zip(names, lower, upper)
            },
            "selected_fit_fraction_to_nearest_bound": {
                name: float(
                    min(
                        (value - low) / (high - low),
                        (high - value) / (high - low),
                    )
                )
                for name, value, low, high in zip(
                    names, best_values, lower, upper
                )
            },
            "deterministic_multistart": diagnostics,
            "selected_start_index": int(
                np.argmin(
                    [
                        float(np.dot(item.fun, item.fun))
                        for item in optimizations
                    ]
                )
            ),
            "optimizer_success": bool(best.success),
            "fit_conditioning": (
                "conditional on the declared observed synthetic initial "
                "DeltaPsi_m, Delta pH, and controller state for each "
                f"one-cycle calibration transient; {deterministic_starts} "
                "bounded deterministic starts over broad phenomenological "
                "ranges reduce initialization and boundary bias but do not "
                "establish a global optimum"
            ),
        }
    return fits, noisy_observations


def _heldout_synthetic_dataset(
    parameters: ElectrochemicalParameters,
    *,
    cycles: int,
    steps_per_cycle: int,
    sample_count: int,
    seed: int,
    flux_law: str,
) -> tuple[dict[str, dict[str, np.ndarray]], dict[str, np.ndarray]]:
    rng = np.random.default_rng(seed)
    truth: dict[str, dict[str, np.ndarray]] = {}
    observations: dict[str, np.ndarray] = {}
    for protocol in HELDOUT_PROTOCOLS:
        result = simulate_competitor(
            parameters,
            controller_kind="two_threshold_relay",
            protocol=protocol,
            cycles=cycles,
            steps_per_cycle=steps_per_cycle,
            flux_law=flux_law,
            max_internal_step=1.0 / 128.0,
            relative_tolerance=1e-11,
            absolute_tolerance=1e-13,
        )
        truth[protocol] = result
        clean = _observations(result, sample_count=sample_count)
        observations[protocol] = clean + rng.normal(
            0.0,
            _noise_scale(sample_count),
        )
    return truth, observations


def evaluate_heldout_discrimination(
    fits: dict[str, dict[str, object]],
    parameters: ElectrochemicalParameters | None = None,
    *,
    steps_per_cycle: int = 192,
    cycles: int = 5,
    sample_count: int = 32,
    seed: int = 20260801,
    flux_law: str = "linear",
    max_internal_step: float = DEFAULT_MAX_INTERNAL_STEP,
    relative_tolerance: float = DEFAULT_RELATIVE_TOLERANCE,
    absolute_tolerance: float = DEFAULT_ABSOLUTE_TOLERANCE,
    synthetic_truth: dict[str, dict[str, np.ndarray]] | None = None,
    synthetic_observations: dict[str, np.ndarray] | None = None,
) -> tuple[list[dict[str, object]], dict[str, dict[str, np.ndarray]]]:
    """Score ranked families by held-out Gaussian NLL.

    Trajectory NRMSE is secondary.  Directed-event errors are diagnostics and
    do not enter the ranking.
    """

    p = parameters or ElectrochemicalParameters()
    if synthetic_truth is None or synthetic_observations is None:
        synthetic_truth, synthetic_observations = _heldout_synthetic_dataset(
            p,
            cycles=cycles,
            steps_per_cycle=max(steps_per_cycle, 384),
            sample_count=sample_count,
            seed=seed,
            flux_law=flux_law,
        )
    traces: dict[str, dict[str, np.ndarray]] = {}
    rows: list[dict[str, object]] = []
    for protocol in HELDOUT_PROTOCOLS:
        truth = synthetic_truth[protocol]
        traces[protocol] = {"truth": truth}
        for kind in RANKED_CONTROLLER_KINDS:
            fit = fits[kind]
            fitted_plant = replace(
                p,
                **{
                    name: float(fit["fitted_plant_parameters"][name])
                    for name in PLANT_FIT_PARAMETER_NAMES
                },
            )
            settings = ControllerSettings(**fit["settings"])
            candidate = simulate_competitor(
                fitted_plant,
                controller_kind=kind,
                controller_settings=settings,
                protocol=protocol,
                cycles=cycles,
                steps_per_cycle=steps_per_cycle,
                flux_law=flux_law,
                max_internal_step=max_internal_step,
                relative_tolerance=relative_tolerance,
                absolute_tolerance=absolute_tolerance,
            )
            traces[protocol][kind] = candidate
            trajectory = _trajectory_metrics(truth, candidate)
            events = _event_metrics(truth, candidate)
            prediction = _observations(
                candidate,
                sample_count=sample_count,
            )
            likelihood = _gaussian_observation_metrics(
                synthetic_observations[protocol],
                prediction,
                sample_count,
            )
            rows.append(
                {
                    "protocol": protocol,
                    "controller_kind": kind,
                    "ranked_by": "observation_level_gaussian_nll",
                    **likelihood,
                    **trajectory,
                    **events,
                    "solver_method": "DOP853",
                    "solver_relative_tolerance": relative_tolerance,
                    "solver_absolute_tolerance": absolute_tolerance,
                    "solver_max_internal_step": max_internal_step,
                    "output_steps_per_cycle": steps_per_cycle,
                }
            )
    return rows, traces


def comparison_metric_convergence(
    fits: dict[str, dict[str, object]],
    parameters: ElectrochemicalParameters | None = None,
    *,
    cycles: int = 5,
    sample_count: int = 32,
    seed: int = 20260801,
) -> tuple[dict[str, object], list[dict[str, object]]]:
    """Refine tolerances, internal steps, and output grids for held-out metrics."""

    p = parameters or ElectrochemicalParameters()
    truth, observations = _heldout_synthetic_dataset(
        p,
        cycles=cycles,
        steps_per_cycle=512,
        sample_count=sample_count,
        seed=seed,
        flux_law="linear",
    )
    configurations = (
        {
            "configuration": "coarse",
            "steps_per_cycle": 96,
            "max_internal_step": 1.0 / 32.0,
            "relative_tolerance": 1e-7,
            "absolute_tolerance": 1e-9,
        },
        {
            "configuration": "reference",
            "steps_per_cycle": 192,
            "max_internal_step": 1.0 / 64.0,
            "relative_tolerance": 1e-9,
            "absolute_tolerance": 1e-11,
        },
        {
            "configuration": "tight",
            "steps_per_cycle": 384,
            "max_internal_step": 1.0 / 128.0,
            "relative_tolerance": 1e-11,
            "absolute_tolerance": 1e-13,
        },
    )
    rows: list[dict[str, object]] = []
    rankings = []
    for configuration in configurations:
        scores, _ = evaluate_heldout_discrimination(
            fits,
            p,
            cycles=cycles,
            sample_count=sample_count,
            steps_per_cycle=int(configuration["steps_per_cycle"]),
            max_internal_step=float(configuration["max_internal_step"]),
            relative_tolerance=float(configuration["relative_tolerance"]),
            absolute_tolerance=float(configuration["absolute_tolerance"]),
            synthetic_truth=truth,
            synthetic_observations=observations,
        )
        aggregate = {}
        for kind in RANKED_CONTROLLER_KINDS:
            selected = [row for row in scores if row["controller_kind"] == kind]
            aggregate[kind] = {
                "total_gaussian_nll": float(
                    sum(float(row["gaussian_nll"]) for row in selected)
                ),
                "mean_trajectory_nrmse": float(
                    np.mean(
                        [float(row["trajectory_nrmse"]) for row in selected]
                    )
                ),
            }
            rows.append(
                {
                    **configuration,
                    "controller_kind": kind,
                    **aggregate[kind],
                }
            )
        rankings.append(
            [
                item[0]
                for item in sorted(
                    aggregate.items(),
                    key=lambda item: item[1]["total_gaussian_nll"],
                )
            ]
        )
    tight_rows = {
        str(row["controller_kind"]): row
        for row in rows
        if row["configuration"] == "tight"
    }
    reference_rows = {
        str(row["controller_kind"]): row
        for row in rows
        if row["configuration"] == "reference"
    }
    max_nll_change = max(
        abs(
            float(reference_rows[kind]["total_gaussian_nll"])
            - float(tight_rows[kind]["total_gaussian_nll"])
        )
        for kind in RANKED_CONTROLLER_KINDS
    )
    max_nrmse_change = max(
        abs(
            float(reference_rows[kind]["mean_trajectory_nrmse"])
            - float(tight_rows[kind]["mean_trajectory_nrmse"])
        )
        for kind in RANKED_CONTROLLER_KINDS
    )
    return (
        {
            "solver": "DOP853",
            "configurations": list(configurations),
            "ranking_stable_across_all_configurations": bool(
                all(ranking == rankings[0] for ranking in rankings[1:])
            ),
            "rankings": rankings,
            "maximum_reference_to_tight_total_nll_change": float(
                max_nll_change
            ),
            "maximum_reference_to_tight_mean_nrmse_change": float(
                max_nrmse_change
            ),
            "interpretation": (
                "The same fitted parameters and fixed noisy held-out "
                "observations were evaluated while refining DOP853 "
                "tolerances, maximum internal step, and output density."
            ),
        },
        rows,
    )


def multiscale_identifiability(
    parameters: ElectrochemicalParameters | None = None,
    *,
    fractions: tuple[float, ...] = (0.0025, 0.005, 0.010, 0.020),
    steps_per_cycle: int = 240,
    cycles: int = 5,
    sample_count: int = 28,
) -> dict[str, object]:
    """Evaluate local trajectory sensitivities across perturbation scales."""

    p = parameters or ElectrochemicalParameters()
    protocols = INFERENCE_PROTOCOLS

    def observable(candidate: ElectrochemicalParameters) -> np.ndarray:
        values = []
        for protocol in protocols:
            result = simulate_competitor(
                candidate,
                controller_kind="two_threshold_relay",
                protocol=protocol,
                cycles=cycles,
                steps_per_cycle=steps_per_cycle,
            )
            sample = _observations(result, sample_count=sample_count)
            values.append(sample[:sample_count] / 0.0020)
            values.append(sample[sample_count:] / 0.020)
        return np.concatenate(values)

    scale_reports: list[dict[str, object]] = []
    matrices: dict[float, np.ndarray] = {}
    for fraction in fractions:
        columns = []
        for name in RECOVERY_PARAMETER_NAMES:
            value = float(getattr(p, name))
            step = max(abs(value) * fraction, 1e-8)
            low = value - step
            high = value + step
            if name == "hysteresis_on_v":
                high = min(high, p.hysteresis_off_v - 2e-4)
            elif name == "hysteresis_off_v":
                low = max(low, p.hysteresis_on_v + 2e-4)
            low_parameters = replace(p, **{name: low})
            high_parameters = replace(p, **{name: high})
            derivative = (
                observable(high_parameters) - observable(low_parameters)
            ) / (2.0 * fraction)
            columns.append(derivative)
        sensitivity = np.column_stack(columns)
        matrices[fraction] = sensitivity
        singular_values = np.linalg.svd(sensitivity, compute_uv=False)
        tolerance = max(singular_values[0] * 1e-6, 1e-12)
        rank = int(np.sum(singular_values > tolerance))
        condition = float(
            singular_values[0]
            / max(singular_values[-1], np.finfo(float).eps)
        )
        scale_reports.append(
            {
                "fractional_step": fraction,
                "singular_values": singular_values.tolist(),
                "numerical_rank": rank,
                "condition_number": condition,
                "column_norms": {
                    name: float(np.linalg.norm(sensitivity[:, index]))
                    for index, name in enumerate(RECOVERY_PARAMETER_NAMES)
                },
            }
        )

    reference_fraction = 0.010 if 0.010 in matrices else fractions[-1]
    reference = matrices[reference_fraction]
    scale_consistency: list[dict[str, float | str]] = []
    for fraction, matrix in matrices.items():
        for index, name in enumerate(RECOVERY_PARAMETER_NAMES):
            a = reference[:, index]
            b = matrix[:, index]
            denominator = float(np.linalg.norm(a) * np.linalg.norm(b))
            cosine = float(np.dot(a, b) / denominator) if denominator else 0.0
            scale_consistency.append(
                {
                    "parameter": name,
                    "fractional_step": fraction,
                    "cosine_to_one_percent": cosine,
                }
            )

    fisher = reference.T @ reference
    covariance = np.linalg.pinv(fisher, rcond=1e-10)
    standard = np.sqrt(np.maximum(np.diag(covariance), 1e-30))
    correlation = covariance / np.outer(standard, standard)
    correlations = []
    for row in range(len(RECOVERY_PARAMETER_NAMES)):
        for column in range(row + 1, len(RECOVERY_PARAMETER_NAMES)):
            correlations.append(
                {
                    "parameter_a": RECOVERY_PARAMETER_NAMES[row],
                    "parameter_b": RECOVERY_PARAMETER_NAMES[column],
                    "local_fisher_correlation": float(
                        correlation[row, column]
                    ),
                }
            )
    correlations.sort(
        key=lambda item: abs(float(item["local_fisher_correlation"])),
        reverse=True,
    )
    return {
        "protocols": list(protocols),
        "observable": (
            "sampled DeltaPsi_m and Delta pH trajectories normalized by "
            "2 mV and 0.02-pH synthetic measurement scales"
        ),
        "parameter_names": list(RECOVERY_PARAMETER_NAMES),
        "scales": scale_reports,
        "scale_consistency": scale_consistency,
        "local_parameter_correlations": correlations,
        "interpretation": (
            "These are multi-scale local numerical sensitivities of a "
            "discretized hybrid model. Stable full rank can support local "
            "practical excitation under the specified protocols, but it is "
            "not a proof of structural identifiability."
        ),
    }


def conditional_coefficient_identifiability(
    parameters: ElectrochemicalParameters | None = None,
    *,
    steps_per_cycle: int = 300,
    cycles: int = 5,
) -> dict[str, object]:
    """Check the full-rank condition for a known relay itinerary.

    On intervals where the relay itinerary and the pump backpressure branch
    are known, both state balances are linear in four lumped coefficients.
    The check below is a numerical persistent-excitation check for those
    conditional regressions, not a global symbolic-identifiability proof.
    """

    p = parameters or ElectrochemicalParameters()
    protocols = INFERENCE_PROTOCOLS
    electrical_design = []
    chemical_design = []
    electrical_response = []
    chemical_response = []
    event_values: dict[str, list[float]] = {"engage": [], "disengage": []}
    for protocol in protocols:
        result = simulate_competitor(
            p,
            controller_kind="two_threshold_relay",
            protocol=protocol,
            cycles=cycles,
            steps_per_cycle=steps_per_cycle,
        )
        time = np.asarray(result["time"][:-1], dtype=float)
        voltage = np.asarray(result["delta_psi"][:-1], dtype=float)
        delta_ph = np.asarray(result["delta_pH"][:-1], dtype=float)
        chemical_voltage = p.z_t_v_per_ph * delta_ph
        pmf = np.asarray(result["delta_p"][:-1], dtype=float)
        command = np.asarray(result["command"][:-1], dtype=float)
        source = np.asarray(result["etc_source_gain"][:-1], dtype=float)
        demand = (
            np.asarray(result["atp_return_load"][:-1], dtype=float)
            * np.asarray(result["demand_scale"][:-1], dtype=float)
        )
        pump_scale = np.asarray(result["pump_scale"][:-1], dtype=float)
        leak_scale = np.asarray(result["leak_scale"][:-1], dtype=float)
        backpressure = np.clip(1.0 - pmf / p.pump_reversal_v, 0.0, 1.0)
        basal = p.basal_pump_fraction
        basal_and_command_drive = (
            pump_scale
            * (basal + (1.0 - basal) * command)
            * backpressure
        )
        regulated_source_drive = (
            pump_scale
            * (1.0 - basal)
            * command
            * source
            * backpressure
        )

        # Evaluate the implemented vector field itself. Finite differences of
        # sampled DOP853 output are not exact derivatives and mix the two
        # smooth vector fields around relay events and imposed discontinuities.
        electrical_rhs = np.empty(len(time), dtype=float)
        chemical_rhs = np.empty(len(time), dtype=float)
        for index, sample_time in enumerate(time):
            dpsi, dph = _balance_derivatives(
                float(voltage[index]),
                float(delta_ph[index]),
                float(command[index]),
                float(result["etc_source_gain"][index]),
                float(result["atp_return_load"][index]),
                p,
                float(result["pump_scale"][index]),
                float(result["leak_scale"][index]),
                float(result["demand_scale"][index]),
                "linear",
            )
            electrical_rhs[index] = dpsi
            chemical_rhs[index] = p.z_t_v_per_ph * dph

        # The leak-pulse protocol changes leak_scale and would add a fifth
        # regressor.  Restrict the four-coefficient demonstration to samples
        # with nominal leak scaling; the other protocols still provide
        # independent source and demand excitation.
        nominal_leak = np.isclose(leak_scale, 1.0)
        smooth_sample = np.ones(len(time), dtype=bool)
        discontinuities = []
        for cycle_index in range(cycles + 1):
            discontinuities.extend(
                cycle_index + boundary
                for boundary in (0.0, 0.25, 0.40, 0.80)
                if cycle_index + boundary < cycles
            )
        discontinuities.extend(_protocol_knots(protocol))
        discontinuities.extend(
            float(value)
            for value, direction in zip(
                result["event_time"],
                result["event_direction"],
                strict=True,
            )
            if direction != "initial_projection"
        )
        for boundary in discontinuities:
            smooth_sample &= ~np.isclose(
                time,
                boundary,
                rtol=0.0,
                atol=32.0 * np.finfo(float).eps * max(1.0, abs(boundary)),
            )
        valid = nominal_leak & smooth_sample
        common = np.column_stack(
            (
                basal_and_command_drive,
                regulated_source_drive,
            )
        )
        electrical = np.column_stack(
            (
                common,
                -voltage * demand,
                -voltage,
            )
        )
        chemical = np.column_stack(
            (
                common,
                -chemical_voltage * demand,
                -chemical_voltage,
            )
        )
        electrical_design.append(electrical[valid])
        chemical_design.append(chemical[valid])
        electrical_response.append(electrical_rhs[valid])
        chemical_response.append(chemical_rhs[valid])

        for direction, event_pmf in zip(
            result["event_direction"],
            result["event_delta_p_v"],
            strict=True,
        ):
            if direction == "initial_projection":
                continue
            key = "engage" if direction == "falling_on" else "disengage"
            event_values[key].append(float(event_pmf))

    x_electrical = np.vstack(electrical_design)
    x_chemical = np.vstack(chemical_design)
    y_electrical = np.concatenate(electrical_response)
    y_chemical = np.concatenate(chemical_response)
    coef_electrical, *_ = np.linalg.lstsq(
        x_electrical,
        y_electrical,
        rcond=None,
    )
    coef_chemical, *_ = np.linalg.lstsq(
        x_chemical,
        y_chemical,
        rcond=None,
    )

    def regression_summary(
        design: np.ndarray,
        response: np.ndarray,
        coefficients: np.ndarray,
        partition: float,
    ) -> dict[str, object]:
        singular = np.linalg.svd(design, compute_uv=False)
        residual = response - design @ coefficients
        tau = p.reference_voltage_v * partition / coefficients[0]
        inferred = {
            "storage_time": float(tau),
            "cell_cycle_pump_gain": float(
                coefficients[1] / coefficients[0]
            ),
            "atp_load_conductance": float(coefficients[2] * tau),
            "proton_leak_conductance": float(coefficients[3] * tau),
        }
        return {
            "design_columns": [
                "pump_scale * [b0 + (1-b0) q] * backpressure",
                "pump_scale * (1-b0) q * source_gain * backpressure",
                "-state_voltage * demand",
                "-state_voltage",
            ],
            "rank": int(np.linalg.matrix_rank(design)),
            "column_count": int(design.shape[1]),
            "condition_number": float(singular[0] / singular[-1]),
            "lumped_coefficients": coefficients.tolist(),
            "inferred_parameters": inferred,
            "root_mean_squared_residual": float(
                np.sqrt(np.mean(residual**2))
            ),
        }

    engagement_values = event_values["engage"]
    disengagement_values = event_values["disengage"]
    thresholds_observed = bool(engagement_values and disengagement_values)
    return {
        "scope": (
            "conditional on known q(t), known cell-cycle source/load programs, "
            "known electrical partition, reference voltage, and pump-reversal PMF"
            ", and known basal source fraction b0"
        ),
        "linearized_lumped_coefficients": {
            "electrical": [
                "V0*fPsi/tauPsi",
                "V0*fPsi*k/tauPsi",
                "gATP/tauPsi",
                "gL/tauPsi",
            ],
            "chemical": [
                "V0*(1-fPsi)/tauH",
                "V0*(1-fPsi)*k/tauH",
                "gATP/tauH",
                "gL/tauH",
            ],
        },
        "electrical_design": regression_summary(
            x_electrical,
            y_electrical,
            coef_electrical,
            p.electrical_partition,
        ),
        "chemical_design": regression_summary(
            x_chemical,
            y_chemical,
            coef_chemical,
            1.0 - p.electrical_partition,
        ),
        "threshold_event_values": {
            "engagement_count": len(engagement_values),
            "disengagement_count": len(disengagement_values),
            "mean_engagement_pmf_v": (
                float(np.mean(engagement_values))
                if engagement_values
                else None
            ),
            "mean_disengagement_pmf_v": (
                float(np.mean(disengagement_values))
                if disengagement_values
                else None
            ),
            "both_thresholds_observed": thresholds_observed,
        },
        "conditional_coefficient_argument": (
            "If each four-column design matrix has full rank, its lumped "
            "coefficients are unique. With known V0 and fPsi, the first "
            "coefficient gives the corresponding storage time; the ratio of "
            "the second to first gives the source gain because the known b0 "
            "factors are carried by the design columns; multiplying the last "
            "two by the storage time gives gATP and gL. When both directed "
            "relay crossings are observed, p_on and p_off are the PMF values "
            "at engagement and disengagement events."
        ),
        "failure_cases": [
            "q(t) is unobserved or its switching itinerary is ambiguous",
            "one or both directed threshold events are absent",
            "the source/load program lacks persistent excitation so a design matrix loses rank",
            "fPsi or V0 is unknown, leaving storage times confounded with partition coefficients",
            "pump-reversal PMF is unknown, confounding backpressure with source coefficients",
            "basal source fraction b0 is unknown, confounding basal and regulated source coefficients",
            "unmodeled nonlinear return laws invalidate the four-column regression",
        ],
        "interpretation": (
            "This establishes conditional uniqueness of the lumped regression "
            "coefficients and a conditional algebraic route to the seven model "
            "parameters for a known itinerary and known structural constants. "
            "It is not a structural-identifiability proof for the partially "
            "observed hybrid system with latent mode or uncertain constants."
        ),
    }


def _parameter_vector(parameters: ElectrochemicalParameters) -> np.ndarray:
    return np.array(
        [getattr(parameters, name) for name in RECOVERY_PARAMETER_NAMES],
        dtype=float,
    )


def _parameters_from_vector(
    reference: ElectrochemicalParameters,
    vector: np.ndarray,
) -> ElectrochemicalParameters:
    values = {
        name: float(vector[index])
        for index, name in enumerate(RECOVERY_PARAMETER_NAMES)
    }
    return replace(reference, **values)


def noisy_parameter_recovery(
    parameters: ElectrochemicalParameters | None = None,
    *,
    replicates: int = 10,
    seed: int = 20260731,
    steps_per_cycle: int = 180,
    cycles: int = 5,
    sample_count: int = 22,
    max_nfev: int = 70,
) -> tuple[dict[str, object], list[dict[str, object]], list[dict[str, object]]]:
    """Recover seven parameters from noisy multi-protocol synthetic data."""

    p = parameters or ElectrochemicalParameters()
    truth_vector = _parameter_vector(p)
    protocols = INFERENCE_PROTOCOLS

    def prediction(candidate: ElectrochemicalParameters) -> np.ndarray:
        values = []
        for protocol in protocols:
            result = simulate_competitor(
                candidate,
                controller_kind="two_threshold_relay",
                protocol=protocol,
                cycles=cycles,
                steps_per_cycle=steps_per_cycle,
            )
            sampled = _observations(result, sample_count=sample_count)
            values.append(sampled[:sample_count])
            values.append(sampled[sample_count:])
        return np.concatenate(values)

    clean = prediction(p)
    block_count = len(protocols)
    sigma = np.tile(
        np.concatenate(
            (
                np.full(sample_count, 0.0020),
                np.full(sample_count, 0.020),
            )
        ),
        block_count,
    )
    lower = np.array((0.8, 2.0, 0.08, 0.35, 0.15, 0.135, 0.175))
    upper = np.array((3.8, 9.0, 0.48, 1.40, 0.95, 0.170, 0.220))
    x_scale = np.array((2.0, 5.0, 0.20, 0.80, 0.50, 0.155, 0.190))
    rng = np.random.default_rng(seed)
    rows: list[dict[str, object]] = []
    estimates = []
    fit_costs = []
    successes = 0

    for replicate in range(replicates):
        observed = clean + rng.normal(0.0, sigma)
        initial = truth_vector * rng.uniform(0.88, 1.12, truth_vector.size)
        initial[-2:] = truth_vector[-2:] + rng.normal(0.0, 0.004, 2)
        initial = np.clip(initial, lower + 1e-8, upper - 1e-8)

        def residual(vector: np.ndarray) -> np.ndarray:
            if vector[-2] >= vector[-1]:
                return np.full_like(observed, 1e4)
            candidate = _parameters_from_vector(p, vector)
            return (prediction(candidate) - observed) / sigma

        fit = least_squares(
            residual,
            x0=initial,
            bounds=(lower, upper),
            x_scale=x_scale,
            diff_step=0.01,
            max_nfev=max_nfev,
            method="trf",
        )
        estimate = fit.x
        estimates.append(estimate)
        fit_costs.append(float(np.mean(fit.fun**2)))
        successes += int(fit.success)
        for index, name in enumerate(RECOVERY_PARAMETER_NAMES):
            rows.append(
                {
                    "replicate": replicate,
                    "parameter": name,
                    "truth": float(truth_vector[index]),
                    "estimate": float(estimate[index]),
                    "relative_error": float(
                        (estimate[index] - truth_vector[index])
                        / truth_vector[index]
                    ),
                    "optimizer_success": bool(fit.success),
                    "weighted_mean_squared_residual": float(
                        np.mean(fit.fun**2)
                    ),
                }
            )

    estimate_matrix = np.vstack(estimates)
    summaries = {}
    for index, name in enumerate(RECOVERY_PARAMETER_NAMES):
        relative_errors = (
            estimate_matrix[:, index] - truth_vector[index]
        ) / truth_vector[index]
        summaries[name] = {
            "truth": float(truth_vector[index]),
            "median_estimate": float(np.median(estimate_matrix[:, index])),
            "replicate_quantile_05": float(
                np.quantile(estimate_matrix[:, index], 0.05)
            ),
            "replicate_quantile_95": float(
                np.quantile(estimate_matrix[:, index], 0.95)
            ),
            "median_absolute_relative_error": float(
                np.median(np.abs(relative_errors))
            ),
        }

    replicate_correlation = np.corrcoef(estimate_matrix, rowvar=False)
    correlation_rows: list[dict[str, object]] = []
    for row in range(len(RECOVERY_PARAMETER_NAMES)):
        for column in range(row + 1, len(RECOVERY_PARAMETER_NAMES)):
            correlation_rows.append(
                {
                    "parameter_a": RECOVERY_PARAMETER_NAMES[row],
                    "parameter_b": RECOVERY_PARAMETER_NAMES[column],
                    "replicate_correlation": float(
                        replicate_correlation[row, column]
                    ),
                }
            )
    correlation_rows.sort(
        key=lambda item: abs(float(item["replicate_correlation"])),
        reverse=True,
    )
    report = {
        "seed": seed,
        "replicates": replicates,
        "optimizer_successes": successes,
        "protocols": list(protocols),
        "noise_model": {
            "delta_psi_sd_v": 0.0020,
            "delta_pH_sd": 0.020,
            "independent_gaussian": True,
        },
        "parameter_summary": summaries,
        "median_weighted_mean_squared_residual": float(np.median(fit_costs)),
        "interpretation": (
            "These ten Monte Carlo noise realizations provide a local, "
            "descriptive synthetic-recovery diagnostic under a correctly "
            "specified model and bounded initialization near the generating "
            "parameters. The 5th-95th percentile order statistics are not "
            "confidence intervals, do not establish structural identifiability, "
            "and do not represent biological population uncertainty."
        ),
    }
    return report, rows, correlation_rows


def structural_choice_sensitivity(
    parameters: ElectrochemicalParameters | None = None,
    *,
    steps_per_cycle: int = 300,
    cycles: int = 6,
) -> list[dict[str, object]]:
    """Quantify effects of previously fixed structural choices."""

    p = parameters or ElectrochemicalParameters()
    scenarios = {
        "electrical_partition_low": {
            "parameters": replace(p, electrical_partition=0.70),
        },
        "electrical_partition_high": {
            "parameters": replace(p, electrical_partition=0.86),
        },
        "pump_reversal_low": {
            "parameters": replace(p, pump_reversal_v=0.220),
        },
        "pump_reversal_high": {
            "parameters": replace(p, pump_reversal_v=0.260),
        },
        "phase_boundaries_early": {
            "parameters": p,
            "schedule_variant": "phase_boundaries_early",
        },
        "phase_boundaries_late": {
            "parameters": p,
            "schedule_variant": "phase_boundaries_late",
        },
        "source_program_low": {
            "parameters": p,
            "schedule_variant": "source_program_low",
        },
        "source_program_high": {
            "parameters": p,
            "schedule_variant": "source_program_high",
        },
        "quadratic_leak": {
            "parameters": p,
            "flux_law": "quadratic_leak",
        },
        "saturating_atp_return": {
            "parameters": p,
            "flux_law": "saturating_return",
        },
        "combined_nonlinear_returns": {
            "parameters": p,
            "flux_law": "combined_nonlinear",
        },
        "basal_source_zero": {
            "parameters": p,
            "flux_law": "basal_source_zero",
        },
        "basal_source_010": {
            "parameters": p,
            "flux_law": "basal_source_010",
        },
        "basal_source_025": {
            "parameters": p,
            "flux_law": "basal_source_025",
        },
        "basal_source_050": {
            "parameters": p,
            "flux_law": "basal_source_050",
        },
    }
    rows: list[dict[str, object]] = []
    for protocol in ("baseline", "heldout_source_triangle"):
        nominal = simulate_competitor(
            p,
            controller_kind="two_threshold_relay",
            protocol=protocol,
            cycles=cycles,
            steps_per_cycle=steps_per_cycle,
        )
        for scenario, options in scenarios.items():
            candidate = simulate_competitor(
                options["parameters"],
                controller_kind="two_threshold_relay",
                protocol=protocol,
                cycles=cycles,
                steps_per_cycle=steps_per_cycle,
                schedule_variant=options.get("schedule_variant", "nominal"),
                flux_law=options.get("flux_law", "linear"),
            )
            trajectory = _trajectory_metrics(nominal, candidate)
            events = _event_metrics(nominal, candidate)
            mask = candidate["time"] >= 1.0
            rows.append(
                {
                    "protocol": protocol,
                    "structural_choice": scenario,
                    **trajectory,
                    **events,
                    "mean_delta_psi_mV": float(
                        1000.0 * np.mean(candidate["delta_psi"][mask])
                    ),
                    "mean_delta_pH": float(
                        np.mean(candidate["delta_pH"][mask])
                    ),
                    "mean_delta_p_mV": float(
                        1000.0 * np.mean(candidate["delta_p"][mask])
                    ),
                }
            )
    return rows
