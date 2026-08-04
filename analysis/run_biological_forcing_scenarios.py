"""Event-resolved sensitivity to prescribed cell-cycle forcing scenarios.

All schedules in this analysis are synthetic inputs.  They test which
behaviours follow from the hybrid electrochemical mechanism and which depend
on the chosen phase schedule; they do not calibrate or validate the schedules
against biological measurements.
"""

from __future__ import annotations

import csv
import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.optimize import root, root_scalar


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.electrochemical_hysteresis import (
    PHASE_NAMES,
    CellCycleForcingProgram,
    ElectrochemicalParameters,
    NOMINAL_SYNTHETIC_FORCING,
    cycle_slice,
    proton_motive_force,
    simulate_cycle,
)


ARTIFACTS = ROOT / "artifacts"
STATE_SCALE = np.array((0.035, 0.055), dtype=float)
RECURRENCE_TOLERANCE = 1e-8


def _four_phase_program(
    name: str,
    *,
    boundaries: tuple[float, float, float, float, float] = (
        0.0,
        0.25,
        0.40,
        0.80,
        1.0,
    ),
    source_start: tuple[float, float, float, float] = (0.72, 1.00, 0.72, 0.12),
    source_end: tuple[float, float, float, float] = (0.72, 1.00, 0.32, 0.12),
    demand_start: tuple[float, float, float, float] = (0.46, 0.72, 0.64, 0.82),
    demand_end: tuple[float, float, float, float] = (0.46, 0.72, 0.74, 0.82),
) -> CellCycleForcingProgram:
    """Construct a four-phase synthetic forcing schedule."""

    return CellCycleForcingProgram(
        name=name,
        boundaries=boundaries,
        phase_indices=(0, 1, 2, 3),
        source_start=source_start,
        source_end=source_end,
        demand_start=demand_start,
        demand_end=demand_end,
    )


def forcing_scenarios() -> tuple[CellCycleForcingProgram, ...]:
    """Return the preregisterable synthetic scenarios used in the audit."""

    constant = _four_phase_program(
        "constant_forcing",
        source_start=(0.562, 0.562, 0.562, 0.562),
        source_end=(0.562, 0.562, 0.562, 0.562),
        demand_start=(0.663, 0.663, 0.663, 0.663),
        demand_end=(0.663, 0.663, 0.663, 0.663),
    )
    phase_permuted = _four_phase_program(
        "phase_permuted_forcing",
        # The nominal S/G2, M, G1, and G1/S inputs are applied in that order
        # while the phase labels and durations are retained.
        source_start=(0.72, 0.12, 0.72, 1.00),
        source_end=(0.32, 0.12, 0.72, 1.00),
        demand_start=(0.64, 0.82, 0.46, 0.72),
        demand_end=(0.74, 0.82, 0.46, 0.72),
    )
    g2m_activation = _four_phase_program(
        "g2m_source_activation",
        source_start=(0.72, 1.00, 0.72, 0.86),
        source_end=(0.72, 1.00, 0.86, 0.86),
    )
    late_m_depolarizing = CellCycleForcingProgram(
        name="late_m_depolarizing_forcing",
        boundaries=(0.0, 0.25, 0.40, 0.80, 0.92, 1.0),
        phase_indices=(0, 1, 2, 3, 3),
        source_start=(0.72, 1.00, 0.72, 0.12, 0.02),
        source_end=(0.72, 1.00, 0.32, 0.12, 0.02),
        demand_start=(0.46, 0.72, 0.64, 0.82, 1.10),
        demand_end=(0.46, 0.72, 0.74, 0.82, 1.10),
    )
    short_g1_long_sg2 = _four_phase_program(
        "short_g1_long_sg2_duration",
        boundaries=(0.0, 0.18, 0.32, 0.82, 1.0),
    )
    long_g1_short_sg2 = _four_phase_program(
        "long_g1_short_sg2_duration",
        boundaries=(0.0, 0.32, 0.48, 0.78, 1.0),
    )
    return (
        constant,
        NOMINAL_SYNTHETIC_FORCING,
        phase_permuted,
        g2m_activation,
        late_m_depolarizing,
        short_g1_long_sg2,
        long_g1_short_sg2,
    )


def _event_itinerary(result: dict[str, np.ndarray]) -> tuple[str, ...]:
    """Return the non-projection relay itinerary of one simulated response."""

    return tuple(
        str(direction)
        for direction in np.asarray(result["event_direction"])
        if direction != "initial_projection"
    )


def _one_cycle_map(
    state: np.ndarray,
    relay: int,
    program: CellCycleForcingProgram,
    parameters: ElectrochemicalParameters,
    *,
    steps_per_cycle: int = 128,
) -> tuple[np.ndarray, int, dict[str, np.ndarray]]:
    """Evaluate the event-resolved phase-zero return map."""

    result = simulate_cycle(
        parameters,
        forcing_program=program,
        cycles=1,
        steps_per_cycle=steps_per_cycle,
        initial_delta_psi=float(state[0]),
        initial_delta_ph=float(state[1]),
        initial_relay=int(relay),
        max_internal_step=1.0 / 128.0,
        relative_tolerance=1e-11,
        absolute_tolerance=1e-13,
    )
    mapped = np.array(
        (result["delta_psi"][-1], result["delta_pH"][-1]), dtype=float
    )
    return mapped, int(result["relay"][-1]), result


def _phase_locked_response(
    program: CellCycleForcingProgram,
    parameters: ElectrochemicalParameters,
    *,
    settling_cycles: int,
    steps_per_cycle: int,
) -> tuple[dict[str, np.ndarray] | None, dict[str, object]]:
    """Refine a period-one response of the prescribed phase-zero map.

    A final cycle is not accepted merely because a finite transient was run.
    The returned response must close in both continuous state and relay mode
    while retaining a single event itinerary throughout the local root solve.
    """

    settled = simulate_cycle(
        parameters,
        forcing_program=program,
        cycles=max(int(settling_cycles), 8),
        steps_per_cycle=32,
        max_internal_step=1.0 / 48.0,
        relative_tolerance=1e-9,
        absolute_tolerance=1e-11,
    )
    latest = cycle_slice(settled, -1, include_endpoint=True)
    previous = cycle_slice(settled, -2, include_endpoint=True)
    pre_refinement_error = float(
        max(
            np.max(
                np.abs(
                    np.asarray(settled["delta_psi"])[latest]
                    - np.asarray(settled["delta_psi"])[previous]
                )
            ),
            np.max(
                np.abs(
                    np.asarray(settled["delta_pH"])[latest]
                    - np.asarray(settled["delta_pH"])[previous]
                )
            ),
        )
    )
    guess = np.array(
        (
            settled["delta_psi"][latest.start],
            settled["delta_pH"][latest.start],
        ),
        dtype=float,
    )
    relay = int(settled["relay"][latest.start])
    _, _, guess_result = _one_cycle_map(guess, relay, program, parameters)
    expected_itinerary = _event_itinerary(guess_result)

    def residual(state: np.ndarray) -> np.ndarray:
        if np.any(~np.isfinite(state)) or np.any(state < 0.0):
            return np.full(2, 1e2, dtype=float)
        mapped, mapped_relay, result = _one_cycle_map(
            state, relay, program, parameters
        )
        if (
            mapped_relay != relay
            or _event_itinerary(result) != expected_itinerary
        ):
            return np.full(2, 1e2, dtype=float)
        return mapped - state

    solution = root(residual, guess, method="hybr", options={"xtol": 1e-11})
    state = np.asarray(solution.x, dtype=float)
    mapped, mapped_relay, validation = _one_cycle_map(
        state,
        relay,
        program,
        parameters,
        steps_per_cycle=steps_per_cycle,
    )
    scaled_error = float(np.max(np.abs((mapped - state) / STATE_SCALE)))
    absolute_error = float(np.max(np.abs(mapped - state)))
    retained = _event_itinerary(validation) == expected_itinerary
    resolved = bool(
        np.all(state >= 0.0)
        and mapped_relay == relay
        and retained
        and scaled_error < RECURRENCE_TOLERANCE
    )
    metadata: dict[str, object] = {
        "response_type": "phase_locked_period_one",
        "phase_locked_to_cell_cycle": True,
        "recurrent_response_resolved": resolved,
        "refinement_method": (
            "event-resolved phase-zero fixed-point root with retained itinerary"
        ),
        "root_solver_success": bool(solution.success),
        "root_solver_message": str(solution.message),
        "pre_refinement_cycle_error": pre_refinement_error,
        "scaled_fixed_point_residual_max": scaled_error,
        "fixed_point_state_error": absolute_error,
        "relay_returns_to_initial": bool(mapped_relay == relay),
        "itinerary_retained": bool(retained),
        "response_period_cycles": 1.0,
    }
    if not resolved:
        metadata["unresolved_reason"] = (
            "No validated period-one root was obtained on the settled itinerary."
        )
        return None, metadata
    return validation, metadata


def _autonomous_guard_cycle(
    program: CellCycleForcingProgram,
    parameters: ElectrochemicalParameters,
    *,
    settling_cycles: int,
    steps_per_cycle: int,
) -> tuple[dict[str, np.ndarray] | None, dict[str, object]]:
    """Refine the natural guard-to-guard cycle under constant forcing.

    Constant forcing contains no cell-cycle clock with which an autonomous
    relay oscillation must synchronize.  Its recurrence is therefore tested
    on the falling-on Poincare section rather than on arbitrary unit windows.
    """

    settled = simulate_cycle(
        parameters,
        forcing_program=program,
        cycles=max(int(settling_cycles), 16),
        steps_per_cycle=32,
        max_internal_step=1.0 / 48.0,
        relative_tolerance=1e-9,
        absolute_tolerance=1e-11,
    )
    falling = np.flatnonzero(
        np.asarray(settled["event_direction"]) == "falling_on"
    )
    if len(falling) < 2:
        return None, {
            "response_type": "autonomous_guard_cycle",
            "phase_locked_to_cell_cycle": False,
            "recurrent_response_resolved": False,
            "refinement_method": "falling-on guard return map",
            "unresolved_reason": (
                "Fewer than two falling-on section crossings occurred during "
                "the settling simulation."
            ),
        }

    z_t = parameters.z_t_v_per_ph
    initial_guess = float(settled["event_delta_psi_v"][falling[-1]])

    def guard_return(
        delta_psi: float,
    ) -> tuple[float, dict[str, np.ndarray], int]:
        delta_ph = (parameters.hysteresis_on_v - delta_psi) / z_t
        if delta_psi <= 0.0 or delta_ph <= 0.0:
            raise ValueError("Guard-section state left the positive branch.")
        result = simulate_cycle(
            parameters,
            forcing_program=program,
            cycles=2,
            steps_per_cycle=max(32, steps_per_cycle),
            initial_delta_psi=float(delta_psi),
            initial_delta_ph=float(delta_ph),
            initial_relay=1,
            max_internal_step=1.0 / 128.0,
            relative_tolerance=1e-11,
            absolute_tolerance=1e-13,
        )
        candidates = np.flatnonzero(
            (np.asarray(result["event_direction"]) == "falling_on")
            & (np.asarray(result["event_time"]) > 1e-8)
        )
        if not len(candidates):
            raise RuntimeError("The falling-on guard did not return within two cycles.")
        index = int(candidates[0])
        mapped = float(result["event_delta_psi_v"][index])
        return mapped, result, index

    def scalar_residual(delta_psi: float) -> float:
        try:
            mapped, _, _ = guard_return(float(delta_psi))
        except (RuntimeError, ValueError):
            return 1e2
        return mapped - float(delta_psi)

    second_guess = initial_guess + max(1e-5, 1e-3 * initial_guess)
    solution = root_scalar(
        scalar_residual,
        x0=initial_guess,
        x1=second_guess,
        method="secant",
        xtol=1e-13,
        rtol=1e-13,
        maxiter=40,
    )
    refined = float(solution.root)
    mapped, validation, closing_index = guard_return(refined)
    recurrence = abs(mapped - refined)
    period = float(validation["event_time"][closing_index])
    directions = tuple(
        str(value)
        for value in validation["event_direction"][: closing_index + 1]
        if value != "initial_projection"
    )
    resolved = bool(
        solution.converged
        and recurrence < 1e-10
        and directions == ("rising_off", "falling_on")
        and period > 0.0
    )
    metadata = {
        "response_type": "autonomous_guard_cycle",
        "phase_locked_to_cell_cycle": False,
        "recurrent_response_resolved": resolved,
        "refinement_method": (
            "scalar secant root of the falling-on guard return map"
        ),
        "root_solver_success": bool(solution.converged),
        "root_solver_message": str(solution.flag),
        "guard_return_state_error": recurrence,
        "fixed_point_state_error": recurrence,
        "scaled_fixed_point_residual_max": float(
            recurrence / STATE_SCALE[0]
        ),
        "relay_returns_to_initial": True,
        "itinerary_retained": directions == ("rising_off", "falling_on"),
        "response_period_cycles": period,
        "section_definition": (
            "Delta p = p_on immediately after the falling-on transition, q=1"
        ),
        "phase_interpretation": (
            "Not applicable: the inputs are constant and the natural response "
            "is not locked to the arbitrary unit cell-cycle coordinate."
        ),
        "closing_event_index": closing_index,
    }
    if not resolved:
        metadata["unresolved_reason"] = (
            "The falling-on return map did not close to tolerance with the "
            "expected two-event itinerary."
        )
        return None, metadata
    return validation, metadata


def _event_localized_duty(
    result: dict[str, np.ndarray],
    event_mask: np.ndarray,
    *,
    response_end: float,
) -> float:
    """Integrate relay-on duration from exact events over a recurrent response."""

    relay = int(result["relay"][0])
    cursor = 0.0
    on_duration = 0.0
    for event_time, to_relay in zip(
        np.asarray(result["event_time"])[event_mask],
        np.asarray(result["event_to_relay"])[event_mask],
        strict=True,
    ):
        event_time = float(event_time)
        if relay == 1:
            on_duration += event_time - cursor
        cursor = event_time
        relay = int(to_relay)
    if relay == 1:
        on_duration += response_end - cursor
    return float(on_duration / response_end)


def _scenario_summary(
    program: CellCycleForcingProgram,
    parameters: ElectrochemicalParameters,
    *,
    cycles: int,
    steps_per_cycle: int,
) -> tuple[dict[str, object], list[dict[str, object]]]:
    """Resolve and summarize one genuinely recurrent hybrid response.

    Periodically forced schedules are root-refined on the phase-zero return
    map.  Constant forcing is assessed on a guard section because its natural
    relay cycle need not have period one.  If neither recurrence test closes,
    the scenario is explicitly marked unresolved and no final-transient event
    itinerary or state summary is promoted to a recurrent result.
    """

    is_constant = bool(
        np.ptp((*program.source_start, *program.source_end)) < 1e-14
        and np.ptp((*program.demand_start, *program.demand_end)) < 1e-14
    )
    if is_constant:
        result, recurrence = _autonomous_guard_cycle(
            program,
            parameters,
            settling_cycles=cycles,
            steps_per_cycle=steps_per_cycle,
        )
    else:
        result, recurrence = _phase_locked_response(
            program,
            parameters,
            settling_cycles=cycles,
            steps_per_cycle=steps_per_cycle,
        )

    base_summary: dict[str, object] = {
        "scenario": program.name,
        "synthetic_input": True,
        "boundaries": list(program.boundaries),
        "phase_indices": list(program.phase_indices),
        "source_range": [
            float(min((*program.source_start, *program.source_end))),
            float(max((*program.source_start, *program.source_end))),
        ],
        "demand_range": [
            float(min((*program.demand_start, *program.demand_end))),
            float(max((*program.demand_start, *program.demand_end))),
        ],
        **recurrence,
    }
    if result is None:
        return (
            {
                **base_summary,
                "event_count": None,
                "event_directions": [],
                "event_phases": [],
                "two_event_off_on_itinerary": False,
                "maximum_guard_residual_v": None,
                "event_localized_relay_duty": None,
                "cycle_recurrence_max_abs_state_error": None,
                "mean_delta_psi_mV": None,
                "range_delta_psi_mV": None,
                "mean_delta_pH": None,
                "range_delta_pH": None,
                "mean_delta_p_mV": None,
                "range_delta_p_mV": None,
            },
            [],
        )

    response_end = float(recurrence["response_period_cycles"])
    event_mask = (
        (np.asarray(result["event_time"]) > 1e-12)
        & (np.asarray(result["event_time"]) <= response_end + 2e-12)
        & (np.asarray(result["event_direction"]) != "initial_projection")
    )
    event_rows: list[dict[str, object]] = []
    for (
        time,
        source,
        target,
        threshold,
        delta_p,
        direction,
        phase,
    ) in zip(
        np.asarray(result["event_time"])[event_mask],
        np.asarray(result["event_from_relay"])[event_mask],
        np.asarray(result["event_to_relay"])[event_mask],
        np.asarray(result["event_threshold_v"])[event_mask],
        np.asarray(result["event_delta_p_v"])[event_mask],
        np.asarray(result["event_direction"])[event_mask],
        np.asarray(result["event_phase"])[event_mask],
        strict=True,
    ):
        event_rows.append(
            {
                "scenario": program.name,
                "synthetic_input": True,
                "phase_coordinate": (
                    float(time) if not is_constant else None
                ),
                "response_coordinate": float(time / response_end),
                "time_from_response_start_cycles": float(time),
                "coordinate_definition": (
                    "natural_guard_cycle_fraction"
                    if is_constant
                    else "cell_cycle_phase"
                ),
                "direction": str(direction),
                "from_relay": int(source),
                "to_relay": int(target),
                "phase": (
                    "not_applicable_constant_forcing"
                    if is_constant
                    else PHASE_NAMES[int(phase)]
                ),
                "threshold_v": float(threshold),
                "delta_p_at_event_v": float(delta_p),
                "guard_residual_v": float(delta_p - threshold),
            }
        )

    directions = [str(row["direction"]) for row in event_rows]
    phases = [str(row["phase"]) for row in event_rows]
    sample_time = np.asarray(result["time"], dtype=float)
    interior = sample_time < response_end - 2e-12
    metric_time = np.concatenate((sample_time[interior], [response_end]))
    latest_delta_psi = np.concatenate(
        (np.asarray(result["delta_psi"])[interior], [result["delta_psi"][0]])
    )
    latest_delta_ph = np.concatenate(
        (np.asarray(result["delta_pH"])[interior], [result["delta_pH"][0]])
    )
    latest_delta_p = np.asarray(
        proton_motive_force(latest_delta_psi, latest_delta_ph, parameters),
        dtype=float,
    )
    summary = {
        **base_summary,
        "event_count": len(event_rows),
        "event_directions": directions,
        "event_phases": phases,
        "two_event_off_on_itinerary": directions == ["rising_off", "falling_on"],
        "maximum_guard_residual_v": float(
            max((abs(float(row["guard_residual_v"])) for row in event_rows), default=0.0)
        ),
        "event_localized_relay_duty": _event_localized_duty(
            result, event_mask, response_end=response_end
        ),
        "cycle_recurrence_max_abs_state_error": float(
            recurrence["fixed_point_state_error"]
        ),
        "mean_delta_psi_mV": float(
            1000.0
            * np.trapezoid(latest_delta_psi, metric_time)
            / response_end
        ),
        "range_delta_psi_mV": float(
            1000.0 * (np.max(latest_delta_psi) - np.min(latest_delta_psi))
        ),
        "mean_delta_pH": float(
            np.trapezoid(latest_delta_ph, metric_time) / response_end
        ),
        "range_delta_pH": float(np.max(latest_delta_ph) - np.min(latest_delta_ph)),
        "mean_delta_p_mV": float(
            1000.0 * np.trapezoid(latest_delta_p, metric_time) / response_end
        ),
        "range_delta_p_mV": float(
            1000.0 * (np.max(latest_delta_p) - np.min(latest_delta_p))
        ),
    }
    return summary, event_rows


def _basal_fraction_scan(
    *,
    cycles: int = 24,
    steps_per_cycle: int = 180,
) -> list[dict[str, object]]:
    """Audit the fixed basal-source structural choice over zero to ten percent."""

    rows: list[dict[str, object]] = []
    for basal_fraction in (0.0, 0.025, 0.05, 0.075, 0.10):
        parameters = replace(
            ElectrochemicalParameters(), basal_pump_fraction=basal_fraction
        )
        summary, _ = _scenario_summary(
            NOMINAL_SYNTHETIC_FORCING,
            parameters,
            cycles=cycles,
            steps_per_cycle=steps_per_cycle,
        )
        rows.append(
            {
                "basal_pump_fraction": basal_fraction,
                "structural_scenario_not_fitted": True,
                "recurrent_response_resolved": summary[
                    "recurrent_response_resolved"
                ],
                "response_type": summary["response_type"],
                "response_period_cycles": summary.get(
                    "response_period_cycles"
                ),
                "unresolved_reason": summary.get("unresolved_reason"),
                "event_count": summary["event_count"],
                "event_directions": "|".join(summary["event_directions"]),
                "event_phases": "|".join(summary["event_phases"]),
                "event_localized_relay_duty": summary[
                    "event_localized_relay_duty"
                ],
                "mean_delta_psi_mV": summary["mean_delta_psi_mV"],
                "mean_delta_pH": summary["mean_delta_pH"],
                "mean_delta_p_mV": summary["mean_delta_p_mV"],
                "cycle_recurrence_max_abs_state_error": summary[
                    "cycle_recurrence_max_abs_state_error"
                ],
            }
        )
    return rows


def build_report(
    *,
    cycles: int = 32,
    steps_per_cycle: int = 240,
) -> tuple[
    dict[str, object],
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
]:
    """Build the forcing-scenario and basal-fraction sensitivity reports."""

    parameters = ElectrochemicalParameters()
    scenario_rows: list[dict[str, object]] = []
    event_rows: list[dict[str, object]] = []
    for program in forcing_scenarios():
        summary, events = _scenario_summary(
            program,
            parameters,
            cycles=cycles,
            steps_per_cycle=steps_per_cycle,
        )
        scenario_rows.append(summary)
        event_rows.extend(events)

    basal_rows = _basal_fraction_scan()
    nominal = next(
        row
        for row in scenario_rows
        if row["scenario"] == NOMINAL_SYNTHETIC_FORCING.name
    )
    two_event_scenarios = [
        row["scenario"]
        for row in scenario_rows
        if row["recurrent_response_resolved"]
        and row["two_event_off_on_itinerary"]
    ]
    changed_itinerary_scenarios = [
        row["scenario"]
        for row in scenario_rows
        if row["recurrent_response_resolved"]
        and not row["two_event_off_on_itinerary"]
    ]
    unresolved_scenarios = [
        row["scenario"]
        for row in scenario_rows
        if not row["recurrent_response_resolved"]
    ]
    event_counts = sorted(
        {
            int(row["event_count"])
            for row in scenario_rows
            if row["recurrent_response_resolved"]
        }
    )
    event_phase_patterns = sorted(
        {
            "|".join(row["event_phases"])
            for row in scenario_rows
            if row["recurrent_response_resolved"]
            and row["phase_locked_to_cell_cycle"]
        }
    )
    duties = [
        float(row["event_localized_relay_duty"])
        for row in scenario_rows
        if row["recurrent_response_resolved"]
        and row["event_localized_relay_duty"] is not None
    ]
    phase_locked_periods = [
        float(row["response_period_cycles"])
        for row in scenario_rows
        if row["recurrent_response_resolved"]
        and row["phase_locked_to_cell_cycle"]
    ]
    autonomous_periods = [
        float(row["response_period_cycles"])
        for row in scenario_rows
        if row["recurrent_response_resolved"]
        and not row["phase_locked_to_cell_cycle"]
    ]
    report = {
        "analysis": "recurrent-event-resolved-synthetic-forcing-scenarios-v2",
        "empirical_status": (
            "Computational structural-sensitivity analysis only. No schedule is "
            "calibrated to, fitted to, or validated against biological data."
        ),
        "time_coordinate": (
            "One unit is a normalized cell-cycle coordinate; storage times are "
            "coarse-grained phase-envelope response scales, not membrane RC times."
        ),
        "model_constants": {
            "basal_pump_fraction": parameters.basal_pump_fraction,
            "basal_fraction_status": (
                "fixed structural scenario constant; excluded from the seven "
                "adjustable parameters"
            ),
            "free_parameter_count": len(parameters.free_parameter_names),
        },
        "scenario_count": len(scenario_rows),
        "scenarios": scenario_rows,
        "basal_fraction_sensitivity": basal_rows,
        "basal_fraction_sensitivity_summary": {
            "resolved_fractions": [
                float(row["basal_pump_fraction"])
                for row in basal_rows
                if row["recurrent_response_resolved"]
            ],
            "unresolved_fractions": [
                float(row["basal_pump_fraction"])
                for row in basal_rows
                if not row["recurrent_response_resolved"]
            ],
            "interpretation": (
                "Only root-validated period-one responses receive event and "
                "state summaries. An unresolved fraction is retained as an "
                "unresolved response, not summarized from a final transient."
            ),
        },
        "invariant_findings": {
            "event_guards_satisfied_when_crossed": bool(
                all(
                    float(row["maximum_guard_residual_v"]) < 2e-10
                    for row in scenario_rows
                )
            ),
            "all_responses_reach_recurrent_cycle": bool(
                not unresolved_scenarios
                and all(
                    float(row["cycle_recurrence_max_abs_state_error"])
                    < RECURRENCE_TOLERANCE
                    for row in scenario_rows
                )
            ),
            "unresolved_scenarios": unresolved_scenarios,
            "phase_locked_periods_cycles": phase_locked_periods,
            "autonomous_periods_cycles": autonomous_periods,
            "nominal_two_event_itinerary": bool(
                nominal["two_event_off_on_itinerary"]
            ),
            "two_event_itinerary_scenarios": two_event_scenarios,
            "interpretation": (
                "Threshold crossing remains event-localized and the nominal "
                "synthetic schedule retains the off-then-on loop on a refined "
                "period-one response. Constant forcing is evaluated on its "
                "natural guard-to-guard cycle rather than on an arbitrary final "
                "unit window. These are computational properties, not empirical "
                "evidence of a cell-cycle program."
            ),
        },
        "schedule_contingent_findings": {
            "event_counts_observed": event_counts,
            "event_phase_patterns_observed": event_phase_patterns,
            "relay_duty_range": [min(duties), max(duties)],
            "changed_itinerary_scenarios": changed_itinerary_scenarios,
            "unresolved_scenarios_excluded_from_event_summaries": (
                unresolved_scenarios
            ),
            "event_count_varies": len(event_counts) > 1,
            "event_phase_varies": len(event_phase_patterns) > 1,
            "relay_duty_varies": max(duties) - min(duties) > 1e-3,
            "interpretation": (
                "Switch count, phase of switching, duty, and electrochemical "
                "amplitudes must be reported as schedule-contingent whenever they "
                "vary across these synthetic inputs."
            ),
        },
        "claim_boundary": (
            "The analysis tests sufficiency and robustness of the specified hybrid "
            "mechanism. It does not identify the biological phase schedule, prove "
            "that mitochondria implement the relay, or constitute empirical "
            "validation."
        ),
    }
    return report, scenario_rows, event_rows, basal_rows


def _write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    """Write rows, encoding list-valued cells compactly."""

    if not rows:
        return
    normalized = []
    for row in rows:
        normalized.append(
            {
                key: (
                    json.dumps(value, separators=(",", ":"))
                    if isinstance(value, (list, dict))
                    else value
                )
                for key, value in row.items()
            }
        )
    fieldnames = list(
        dict.fromkeys(key for row in normalized for key in row)
    )
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(normalized)


def main() -> None:
    """Run the analysis and write machine-readable artifacts."""

    ARTIFACTS.mkdir(parents=True, exist_ok=True)
    report, scenario_rows, event_rows, basal_rows = build_report()
    (ARTIFACTS / "electrochemical_forcing_scenarios.json").write_text(
        json.dumps(report, indent=2) + "\n",
        encoding="utf-8",
    )
    _write_csv(
        ARTIFACTS / "electrochemical_forcing_scenario_summary.csv",
        scenario_rows,
    )
    _write_csv(
        ARTIFACTS / "electrochemical_forcing_scenario_events.csv",
        event_rows,
    )
    _write_csv(
        ARTIFACTS / "electrochemical_basal_fraction_sensitivity.csv",
        basal_rows,
    )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
