"""Exploratory event-resolved response scan across relay width.

The scan parameter is the hysteresis width ``p_off - p_on`` at fixed threshold
centre. Responses are sampled outward from the nominal width in both
directions. At every width the code records the event itinerary, root status,
event transversality, phase-zero relay state, and dominant saltation multiplier.

Changes in event count are reported as itinerary-change candidate brackets.
Unresolved roots and phase-zero relay-state dependence are retained explicitly.
The calculation is not bifurcation or branch-continuation evidence.
"""

from __future__ import annotations

import csv
import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.optimize import root


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from analysis.run_hybrid_numerics_validation import (  # noqa: E402
    STATE_SCALE,
    _itinerary,
    _one_cycle_map,
    _periodic_point,
    _saltation_monodromy,
)
from src.electrochemical_hysteresis import (  # noqa: E402
    ElectrochemicalParameters,
    PHASE_NAMES,
    cycle_slice,
    simulate_cycle,
)


ARTIFACTS = ROOT / "artifacts"
NOMINAL_WIDTH_V = 0.035
MINIMUM_WIDTH_V = 0.005
MAXIMUM_WIDTH_V = 0.130
THRESHOLD_CENTRE_V = 0.1725
SETTLING_CYCLES = 16


def _parameters_at_width(
    base: ElectrochemicalParameters,
    width_v: float,
) -> ElectrochemicalParameters:
    parameters = replace(
        base,
        hysteresis_on_v=THRESHOLD_CENTRE_V - width_v / 2.0,
        hysteresis_off_v=THRESHOLD_CENTRE_V + width_v / 2.0,
    )
    parameters.validate()
    return parameters


def _refine_periodic_point(
    parameters: ElectrochemicalParameters,
    guess: np.ndarray,
    relay: int,
) -> tuple[np.ndarray, int, dict[str, np.ndarray], bool, float]:
    """Refine a fixed point while retaining its observed hybrid itinerary."""

    _, mapped_relay, initial_result = _one_cycle_map(
        guess, relay, parameters
    )
    expected_itinerary = _itinerary(initial_result)
    if mapped_relay != relay:
        return guess, relay, initial_result, False, float("nan")

    def residual(state: np.ndarray) -> np.ndarray:
        mapped, candidate_relay, result = _one_cycle_map(
            state, relay, parameters
        )
        if (
            candidate_relay != relay
            or _itinerary(result) != expected_itinerary
        ):
            return np.full(2, 1e3, dtype=float)
        return mapped - state

    solution = root(residual, guess, method="hybr", options={"xtol": 1e-10})
    state = np.asarray(solution.x, dtype=float)
    mapped, mapped_relay, result = _one_cycle_map(
        state, relay, parameters
    )
    scaled_residual = float(
        np.max(np.abs((mapped - state) / STATE_SCALE))
    )
    success = bool(
        solution.success
        and mapped_relay == relay
        and _itinerary(result) == expected_itinerary
        and scaled_residual < 1e-7
    )
    return state, relay, result, success, scaled_residual


def _classify(
    result: dict[str, np.ndarray],
    relay: int,
    *,
    period_one_root_success: bool,
) -> str:
    directions = [
        str(value)
        for value in result["event_direction"]
        if value != "initial_projection"
    ]
    if directions == ["rising_off", "falling_on"]:
        return "two_switch_periodic_orbit"
    if not directions and relay == 1 and int(result["relay"][-1]) == 1:
        return "continuously_engaged_periodic_orbit"
    if not directions and relay == 0 and int(result["relay"][-1]) == 0:
        return "continuously_disengaged_periodic_orbit"
    if (
        period_one_root_success
        and len(directions) > 2
        and len(directions) % 2 == 0
        and int(result["relay"][-1]) == relay
    ):
        return "multi_switch_periodic_orbit"
    return "nonstandard_or_nonperiod_one_itinerary"


def _continue_one_width(
    width_v: float,
    seed_state: np.ndarray,
    seed_relay: int,
    *,
    settling_cycles: int,
) -> tuple[dict[str, object], np.ndarray, int]:
    base = ElectrochemicalParameters()
    parameters = _parameters_at_width(base, width_v)
    settled = simulate_cycle(
        parameters,
        cycles=settling_cycles,
        steps_per_cycle=64,
        initial_delta_psi=float(seed_state[0]),
        initial_delta_ph=float(seed_state[1]),
        initial_relay=seed_relay,
        max_internal_step=1.0 / 32.0,
        relative_tolerance=1e-9,
        absolute_tolerance=1e-11,
    )
    tail = cycle_slice(settled, -1, include_endpoint=True)
    guess = np.array(
        (
            settled["delta_psi"][tail.start],
            settled["delta_pH"][tail.start],
        ),
        dtype=float,
    )
    relay = int(settled["relay"][tail.start])
    state, relay, result, root_success, residual = _refine_periodic_point(
        parameters, guess, relay
    )
    classification = _classify(
        result,
        relay,
        period_one_root_success=root_success,
    )
    saltation = _saltation_monodromy(relay, parameters, result)
    saltation_events = saltation["saltation_events"]
    normal_velocities = [
        abs(float(event["normal_velocity_before"]))
        for event in saltation_events
    ]
    event_times = [
        float(time)
        for time, direction in zip(
            result["event_time"],
            result["event_direction"],
            strict=True,
        )
        if direction != "initial_projection"
    ]
    event_directions = [
        str(direction)
        for direction in result["event_direction"]
        if direction != "initial_projection"
    ]
    event_phases = [
        PHASE_NAMES[int(phase)]
        for phase, direction in zip(
            result["event_phase"],
            result["event_direction"],
            strict=True,
        )
        if direction != "initial_projection"
    ]
    delta_p = np.asarray(result["delta_p"], dtype=float)
    relay_trace = np.asarray(result["relay"], dtype=int)
    q_on_values = delta_p[relay_trace == 1]
    q_off_values = delta_p[relay_trace == 0]
    off_guard_reach = (
        float(np.max(q_on_values) - parameters.hysteresis_off_v)
        if len(q_on_values)
        else float("nan")
    )
    on_guard_reach = (
        float(parameters.hysteresis_on_v - np.min(q_off_values))
        if len(q_off_values)
        else float("nan")
    )
    row: dict[str, object] = {
        "hysteresis_width_v": float(width_v),
        "hysteresis_on_v": parameters.hysteresis_on_v,
        "hysteresis_off_v": parameters.hysteresis_off_v,
        "classification": classification,
        "period_one_root_success": root_success,
        "scaled_fixed_point_residual_max": residual,
        "initial_relay": relay,
        "event_count": len(event_times),
        "event_directions": "|".join(event_directions),
        "event_phases": "|".join(event_phases),
        "event_times_cycles": "|".join(f"{time:.12g}" for time in event_times),
        "minimum_absolute_guard_velocity_v_per_cycle": (
            min(normal_velocities) if normal_velocities else None
        ),
        "dominant_saltation_multiplier_modulus": float(
            saltation["spectral_radius"]
        ),
        "multiplier_interpretation": (
            "fixed-phase return-map multiplier"
            if root_success
            else "diagnostic only; no refined period-one fixed point"
        ),
        "fixed_phase_return_map_locally_asymptotically_stable": bool(
            root_success and float(saltation["spectral_radius"]) < 1.0
        ),
        "off_guard_signed_reach_v": off_guard_reach,
        "on_guard_signed_reach_v": on_guard_reach,
        "delta_p_min_v": float(np.min(delta_p)),
        "delta_p_max_v": float(np.max(delta_p)),
        "delta_psi_phase_zero_v": float(state[0]),
        "delta_pH_phase_zero": float(state[1]),
    }
    return row, state, relay


def _width_schedule() -> tuple[np.ndarray, np.ndarray]:
    downward = np.array(
        (0.035, 0.030, 0.025, 0.020, 0.015, 0.010, 0.005),
        dtype=float,
    )
    upward = np.array(
        (0.035, 0.040, 0.045, 0.050, 0.055, 0.060, 0.070, 0.085, 0.105, 0.130),
        dtype=float,
    )
    return downward, upward


def run_threshold_width_scan(
    *,
    settling_cycles: int = SETTLING_CYCLES,
    downward_widths: np.ndarray | None = None,
    upward_widths: np.ndarray | None = None,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    """Sample responses outward from the nominal relay width."""

    if downward_widths is None or upward_widths is None:
        default_downward, default_upward = _width_schedule()
        downward_widths = (
            default_downward if downward_widths is None else downward_widths
        )
        upward_widths = default_upward if upward_widths is None else upward_widths

    initial_state, initial_relay, nominal_root = _periodic_point(
        ElectrochemicalParameters()
    )
    if not bool(nominal_root["root_success"]):
        raise RuntimeError("Nominal seed refinement failed before response scan.")
    directional_rows: list[dict[str, object]] = []
    state_cache: dict[tuple[str, float], tuple[np.ndarray, int]] = {}
    for direction, widths in (
        ("toward_narrower_gap", np.asarray(downward_widths, dtype=float)),
        ("toward_wider_gap", np.asarray(upward_widths, dtype=float)),
    ):
        state = initial_state.copy()
        relay = initial_relay
        for width in widths:
            row, state, relay = _continue_one_width(
                float(width),
                state,
                relay,
                settling_cycles=settling_cycles,
            )
            row["scan_direction"] = direction
            directional_rows.append(row)
            state_cache[(direction, float(width))] = (state.copy(), relay)

    # The nominal point appears in both directions. Preserve both directional
    # records, because agreement is a useful directional consistency check.
    boundary_rows: list[dict[str, object]] = []
    for direction in ("toward_narrower_gap", "toward_wider_gap"):
        rows = [
            row
            for row in directional_rows
            if row["scan_direction"] == direction
        ]
        for left, right in zip(rows[:-1], rows[1:], strict=True):
            if left["classification"] == right["classification"]:
                continue
            lower = min(
                float(left["hysteresis_width_v"]),
                float(right["hysteresis_width_v"]),
            )
            upper = max(
                float(left["hysteresis_width_v"]),
                float(right["hysteresis_width_v"]),
            )
            pair = {str(left["classification"]), str(right["classification"])}
            if "two_switch_periodic_orbit" in pair and (
                "continuously_engaged_periodic_orbit" in pair
            ):
                candidate = "off-switch loss; grazing-or-border candidate"
            elif "two_switch_periodic_orbit" in pair and (
                "continuously_disengaged_periodic_orbit" in pair
            ):
                candidate = "on-switch loss; grazing-or-border candidate"
            elif "two_switch_periodic_orbit" in pair and (
                "multi_switch_periodic_orbit" in pair
            ):
                candidate = (
                    "additional-switch onset; grazing-or-border candidate"
                )
            else:
                candidate = (
                    "event-itinerary change; grazing-or-border candidate"
                )
            boundary_rows.append(
                {
                    "scan_direction": direction,
                    "lower_width_v": lower,
                    "upper_width_v": upper,
                    "bracket_width_v": upper - lower,
                    "classification_at_first_sample": left["classification"],
                    "classification_at_second_sample": right["classification"],
                    "candidate_mechanism": candidate,
                    "status": (
                        "exploratory itinerary-change candidate bracket; "
                        "unresolved roots and phase-zero relay-state dependence "
                        "retained; not bifurcation evidence"
                    ),
                }
            )
    return directional_rows, boundary_rows


def build_report(
    *,
    settling_cycles: int = SETTLING_CYCLES,
    downward_widths: np.ndarray | None = None,
    upward_widths: np.ndarray | None = None,
) -> tuple[dict[str, object], list[dict[str, object]], list[dict[str, object]]]:
    rows, boundaries = run_threshold_width_scan(
        settling_cycles=settling_cycles,
        downward_widths=downward_widths,
        upward_widths=upward_widths,
    )
    classifications: dict[str, int] = {}
    for row in rows:
        key = str(row["classification"])
        classifications[key] = classifications.get(key, 0) + 1
    nominal_rows = [
        row
        for row in rows
        if np.isclose(
            float(row["hysteresis_width_v"]),
            NOMINAL_WIDTH_V,
            rtol=0.0,
            atol=1e-12,
        )
    ]
    report = {
        "analysis": "exploratory-event-resolved-threshold-width-response-scan-v2",
        "evidence_status": (
            "exploratory response scan; not a continuation or bifurcation proof"
        ),
        "scan_parameter": {
            "name": "hysteresis_width_v",
            "definition": "p_off - p_on at fixed threshold centre",
            "threshold_centre_v": THRESHOLD_CENTRE_V,
            "nominal_width_v": NOMINAL_WIDTH_V,
            "bounded_interval_v": [MINIMUM_WIDTH_V, MAXIMUM_WIDTH_V],
        },
        "method": {
            "reference_seed": "nominal stable two-event fixed-phase response",
            "directions": ["toward_narrower_gap", "toward_wider_gap"],
            "settling_cycles_per_point": settling_cycles,
            "periodic_point_refinement": (
                "phase-zero root solve constrained to the observed event itinerary"
            ),
            "local_stability": (
                "continuous variational flow plus identity-reset saltation matrices"
            ),
            "phase_zero_relay_state_rule": (
                "the relay state returned by the preceding sampled response seeds "
                "the next width; classifications can therefore depend on scan "
                "direction and phase-zero relay state"
            ),
        },
        "sample_count_including_duplicate_nominal": len(rows),
        "classification_counts": classifications,
        "nominal_directional_consistency": {
            "records": len(nominal_rows),
            "same_classification": len(
                {str(row["classification"]) for row in nominal_rows}
            ) == 1,
            "maximum_multiplier_spread": (
                max(
                    float(row["dominant_saltation_multiplier_modulus"])
                    for row in nominal_rows
                )
                - min(
                    float(row["dominant_saltation_multiplier_modulus"])
                    for row in nominal_rows
                )
                if nominal_rows
                else None
            ),
        },
        "itinerary_change_candidate_brackets": boundaries,
        "unresolved_root_count": sum(
            not bool(row["period_one_root_success"]) for row in rows
        ),
        "phase_zero_relay_states_observed": sorted(
            {int(row["initial_relay"]) for row in rows}
        ),
        "claim_boundary": (
            "This exploratory event-resolved threshold-width response scan samples "
            "a bounded interval and reports itinerary-change candidate brackets. "
            "Several roots remain unresolved, and results can depend on scan "
            "direction and the phase-zero relay state. The calculation is not "
            "bifurcation, branch-continuation, uniqueness, or global-structure "
            "evidence."
        ),
    }
    return report, rows, boundaries


def _write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    ARTIFACTS.mkdir(parents=True, exist_ok=True)
    report, rows, boundaries = build_report()
    (ARTIFACTS / "electrochemical_event_bifurcation.json").write_text(
        json.dumps(report, indent=2) + "\n",
        encoding="utf-8",
    )
    _write_csv(
        ARTIFACTS / "electrochemical_event_bifurcation_continuation.csv",
        rows,
    )
    _write_csv(
        ARTIFACTS / "electrochemical_event_bifurcation_boundaries.csv",
        boundaries,
    )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
