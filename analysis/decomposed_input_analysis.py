"""Phase-closed continuation along decomposed disturbance-input axes.

This analysis tests the five entries of :class:`src.model_circuit.DisturbanceInputs`
one at a time.  It is intentionally separate from continuation along the
legacy composite coordinate: all non-tested inputs are held at zero and the
model's ``sigma`` attribute is also zero.

For each axis, an ascending path starts from the low-W reference seed at zero,
whereas a descending path starts from the high-W seed at the maximum tested
axis value.  Every point is integrated to a recurring cell-cycle waveform.
Coarse transition brackets are refined by inserting points at a prespecified
spacing, after which both paths are recomputed on the common refined grid.

The output distinguishes numerical evidence from experimental interpretation.
``u_R``, ``u_L`` and ``u_D`` are intervention-facing model coordinates, not
calibrated doses.  ``u_S`` and ``u_K`` are controller-level coordinates.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from pathlib import Path
from typing import Iterable, Mapping, Sequence

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from analysis.formal_dynamics import floquet_analysis
from src.model_circuit import DisturbanceInputs, MitochondrialCircuitModel
from src.simulation_circuit import CircuitSimulationResult, simulate_to_periodic_cycle


ARTIFACT_DIR = REPO_ROOT / "artifacts"
AXIS_MIN = 0.0
AXIS_MAX = 2.0
COARSE_STEP = 0.1
REFINEMENT_STEP = 0.025
OPERATIONAL_W_GAP = 0.50
OPERATIONAL_P_GAP_MV = 20.0
BRANCH_CLASSIFICATION_W = 0.50
PHASE_T = np.linspace(0.0, 24.0, 49)

AXIS_SPECIFICATIONS: dict[str, dict[str, object]] = {
    "u_R": {
        "field": "respiratory_loss",
        "label": "respiratory-availability loss",
        "intervention_facing": True,
        "calibration_status": "uncalibrated_normalized_coordinate",
        "experimentally_operational": False,
        "model_pathway": "redox availability and proton-pump flux",
    },
    "u_L": {
        "field": "proton_leak",
        "label": "proton-leak drive",
        "intervention_facing": True,
        "calibration_status": "uncalibrated_normalized_coordinate",
        "experimentally_operational": False,
        "model_pathway": "proton-leak flux",
    },
    "u_D": {
        "field": "impairment",
        "label": "impairment or injury drive",
        "intervention_facing": True,
        "calibration_status": "uncalibrated_normalized_coordinate",
        "experimentally_operational": False,
        "model_pathway": "slow impairment-state target",
    },
    "u_S": {
        "field": "selector_bias",
        "label": "selector bias",
        "intervention_facing": False,
        "calibration_status": "internal_controller_coordinate",
        "experimentally_operational": False,
        "model_pathway": "latent selector-state target",
    },
    "u_K": {
        "field": "gain_schedule",
        "label": "controller gain schedule",
        "intervention_facing": False,
        "calibration_status": "internal_controller_coordinate",
        "experimentally_operational": False,
        "model_pathway": "proton-controller gain",
    },
}

PATH_COLUMNS = (
    "axis",
    "axis_label",
    "axis_field",
    "intervention_facing",
    "calibration_status",
    "experimentally_operational",
    "direction",
    "axis_value",
    "grid_resolution",
    "input_u_R",
    "input_u_L",
    "input_u_D",
    "input_u_S",
    "input_u_K",
    "periodic",
    "W_mean",
    "P_mean_mV",
    "G_mean",
    "rho_mean",
    "V_mean_mV",
    "delta_pH_mean",
    "pump_saturation_low_fraction",
    "pump_saturation_high_fraction",
    "pump_saturation_any_fraction",
    "cycles_to_close",
    "endpoint_closure_normalized_to_tolerance",
    "trajectory_closure_normalized_to_tolerance",
    "solver_nfev",
    "phase0_V_mV",
    "phase0_delta_pH",
    "phase0_G",
    "phase0_rho",
    "phase0_W",
)

MATCHED_COLUMNS = (
    "axis",
    "axis_label",
    "intervention_facing",
    "calibration_status",
    "experimentally_operational",
    "axis_value",
    "grid_resolution",
    "ascending_W_mean",
    "descending_W_mean",
    "W_gap",
    "ascending_P_mean_mV",
    "descending_P_mean_mV",
    "P_gap_mV",
    "ascending_G_mean",
    "descending_G_mean",
    "G_gap",
    "ascending_pump_saturation_any_fraction",
    "descending_pump_saturation_any_fraction",
    "ascending_cycles_to_close",
    "descending_cycles_to_close",
    "both_phase_closed",
    "operational_two_response_criterion_met",
)


def _rounded_grid(start: float, stop: float, step: float) -> list[float]:
    """Return an inclusive decimal grid without binary endpoint drift."""
    if step <= 0.0:
        raise ValueError("step must be positive")
    if stop < start:
        raise ValueError("stop must be greater than or equal to start")
    count = int(np.floor((stop - start) / step + 1e-9))
    values = [round(start + index * step, 10) for index in range(count + 1)]
    if not np.isclose(values[-1], stop):
        values.append(round(stop, 10))
    return values


def disturbance_for_axis(axis: str, value: float) -> DisturbanceInputs:
    """Return a disturbance vector with exactly one nonzero coordinate."""
    if axis not in AXIS_SPECIFICATIONS:
        choices = ", ".join(AXIS_SPECIFICATIONS)
        raise ValueError(f"Unknown axis {axis!r}; choose one of {choices}")
    if not AXIS_MIN <= float(value) <= AXIS_MAX:
        raise ValueError(f"axis value must lie in [{AXIS_MIN}, {AXIS_MAX}]")
    field = str(AXIS_SPECIFICATIONS[axis]["field"])
    return DisturbanceInputs(**{field: float(value)})


def model_for_axis(axis: str, value: float) -> MitochondrialCircuitModel:
    """Construct the single-axis model without activating composite sigma."""
    return MitochondrialCircuitModel(
        sigma=0.0,
        disturbance_inputs=disturbance_for_axis(axis, value),
    )


def phase_close(
    model: MitochondrialCircuitModel,
    *,
    y0: Sequence[float],
) -> CircuitSimulationResult:
    """Return a moderately sampled, tightly phase-closed recurring waveform."""
    return simulate_to_periodic_cycle(
        model,
        y0=np.asarray(y0, dtype=float),
        t_eval=PHASE_T,
        method="RK45",
        rtol=1e-6,
        atol=1e-8,
        max_step=0.5,
        max_cycles=160,
    )


def _grid_resolution(value: float, coarse_step: float) -> str:
    ratio = (float(value) - AXIS_MIN) / coarse_step
    return "coarse" if np.isclose(ratio, round(ratio), atol=1e-8) else "refined"


def summarize_point(
    *,
    axis: str,
    direction: str,
    value: float,
    result: CircuitSimulationResult,
    coarse_step: float,
) -> dict[str, object]:
    """Flatten one recurring response into the path-artifact schema."""
    specification = AXIS_SPECIFICATIONS[axis]
    periodicity = result.check_periodicity()
    summary = result.cycle_summary()
    inputs = result.model.disturbance_inputs
    phase_state = result.y[:, 0]
    return {
        "axis": axis,
        "axis_label": specification["label"],
        "axis_field": specification["field"],
        "intervention_facing": bool(specification["intervention_facing"]),
        "calibration_status": specification["calibration_status"],
        "experimentally_operational": bool(
            specification["experimentally_operational"]
        ),
        "direction": direction,
        "axis_value": float(value),
        "grid_resolution": _grid_resolution(value, coarse_step),
        "input_u_R": float(inputs.respiratory_loss),
        "input_u_L": float(inputs.proton_leak),
        "input_u_D": float(inputs.impairment),
        "input_u_S": float(inputs.selector_bias),
        "input_u_K": float(inputs.gain_schedule),
        "periodic": bool(periodicity["passed"]),
        "W_mean": float(summary["override_mean"]),
        "P_mean_mV": float(summary["delta_p_mean"]),
        "G_mean": float(summary["geometry_mean"]),
        "rho_mean": float(summary["rho_mean"]),
        "V_mean_mV": float(summary["V_mean"]),
        "delta_pH_mean": float(summary["delta_pH_mean"]),
        "pump_saturation_low_fraction": float(
            summary["pump_saturation_low_fraction"]
        ),
        "pump_saturation_high_fraction": float(
            summary["pump_saturation_high_fraction"]
        ),
        "pump_saturation_any_fraction": float(
            summary["pump_saturation_any_fraction"]
        ),
        "cycles_to_close": int(summary["cycles_to_close"]),
        "endpoint_closure_normalized_to_tolerance": float(
            periodicity["endpoint_closure_error"]
        ),
        "trajectory_closure_normalized_to_tolerance": float(
            periodicity["trajectory_closure_error"]
        ),
        "solver_nfev": int(summary["solver_nfev"]),
        "phase0_V_mV": float(phase_state[MitochondrialCircuitModel.IDX_PSI]),
        "phase0_delta_pH": float(phase_state[MitochondrialCircuitModel.IDX_DPH]),
        "phase0_G": float(phase_state[MitochondrialCircuitModel.IDX_G]),
        "phase0_rho": float(phase_state[MitochondrialCircuitModel.IDX_RHO]),
        "phase0_W": float(phase_state[MitochondrialCircuitModel.IDX_W]),
    }


def run_warm_started_path(
    axis: str,
    values: Iterable[float],
    *,
    direction: str,
    coarse_step: float = COARSE_STEP,
) -> tuple[list[dict[str, object]], dict[float, CircuitSimulationResult]]:
    """Phase-close one warm-started path in the supplied order."""
    ordered = [float(value) for value in values]
    if not ordered:
        raise ValueError("values must not be empty")
    if direction not in {"ascending", "descending"}:
        raise ValueError("direction must be 'ascending' or 'descending'")
    differences = np.diff(ordered)
    if direction == "ascending" and np.any(differences <= 0.0):
        raise ValueError("ascending values must be strictly increasing")
    if direction == "descending" and np.any(differences >= 0.0):
        raise ValueError("descending values must be strictly decreasing")

    first_model = model_for_axis(axis, ordered[0])
    regime = "low_override" if direction == "ascending" else "high_override"
    state = first_model.get_initial_conditions(regime)
    rows: list[dict[str, object]] = []
    results: dict[float, CircuitSimulationResult] = {}
    for value in ordered:
        model = model_for_axis(axis, value)
        result = phase_close(model, y0=state)
        row = summarize_point(
            axis=axis,
            direction=direction,
            value=value,
            result=result,
            coarse_step=coarse_step,
        )
        if not bool(row["periodic"]):
            raise RuntimeError(
                f"{axis} {direction} path failed periodicity at {value:.6g}"
            )
        rounded = round(value, 10)
        rows.append(row)
        results[rounded] = result
        state = result.final_state
    return rows, results


def match_paths(
    ascending_rows: Sequence[Mapping[str, object]],
    descending_rows: Sequence[Mapping[str, object]],
) -> list[dict[str, object]]:
    """Compare ascending and descending responses at identical axis values."""
    ascending = {round(float(row["axis_value"]), 10): row for row in ascending_rows}
    descending = {round(float(row["axis_value"]), 10): row for row in descending_rows}
    if ascending.keys() != descending.keys():
        raise ValueError("Ascending and descending grids do not match")
    matched: list[dict[str, object]] = []
    for value in sorted(ascending):
        low = ascending[value]
        high = descending[value]
        w_gap = abs(float(low["W_mean"]) - float(high["W_mean"]))
        p_gap = abs(float(low["P_mean_mV"]) - float(high["P_mean_mV"]))
        g_gap = abs(float(low["G_mean"]) - float(high["G_mean"]))
        both_closed = bool(low["periodic"]) and bool(high["periodic"])
        matched.append(
            {
                "axis": low["axis"],
                "axis_label": low["axis_label"],
                "intervention_facing": low["intervention_facing"],
                "calibration_status": low["calibration_status"],
                "experimentally_operational": low["experimentally_operational"],
                "axis_value": float(value),
                "grid_resolution": (
                    "refined"
                    if "refined"
                    in {str(low["grid_resolution"]), str(high["grid_resolution"])}
                    else "coarse"
                ),
                "ascending_W_mean": float(low["W_mean"]),
                "descending_W_mean": float(high["W_mean"]),
                "W_gap": float(w_gap),
                "ascending_P_mean_mV": float(low["P_mean_mV"]),
                "descending_P_mean_mV": float(high["P_mean_mV"]),
                "P_gap_mV": float(p_gap),
                "ascending_G_mean": float(low["G_mean"]),
                "descending_G_mean": float(high["G_mean"]),
                "G_gap": float(g_gap),
                "ascending_pump_saturation_any_fraction": float(
                    low["pump_saturation_any_fraction"]
                ),
                "descending_pump_saturation_any_fraction": float(
                    high["pump_saturation_any_fraction"]
                ),
                "ascending_cycles_to_close": int(low["cycles_to_close"]),
                "descending_cycles_to_close": int(high["cycles_to_close"]),
                "both_phase_closed": both_closed,
                "operational_two_response_criterion_met": bool(
                    both_closed
                    and w_gap > OPERATIONAL_W_GAP
                    and p_gap > OPERATIONAL_P_GAP_MV
                ),
            }
        )
    return matched


def detect_transition_brackets(
    ascending_rows: Sequence[Mapping[str, object]],
    descending_rows: Sequence[Mapping[str, object]],
    matched_rows: Sequence[Mapping[str, object]],
) -> list[dict[str, object]]:
    """Locate coarse brackets needing common-grid refinement.

    A bracket is refined when either continuation crosses the prespecified
    low/high branch classifier ``W=0.5`` or when the matched-path operational
    two-response indicator changes truth value.
    """
    reasons: dict[tuple[float, float], set[str]] = {}

    for direction, rows in (
        ("ascending", ascending_rows),
        ("descending", descending_rows),
    ):
        ordered = sorted(rows, key=lambda row: float(row["axis_value"]))
        for left, right in zip(ordered[:-1], ordered[1:]):
            left_value = float(left["W_mean"]) - BRANCH_CLASSIFICATION_W
            right_value = float(right["W_mean"]) - BRANCH_CLASSIFICATION_W
            if left_value == 0.0 or right_value == 0.0 or left_value * right_value < 0.0:
                bracket = (
                    round(float(left["axis_value"]), 10),
                    round(float(right["axis_value"]), 10),
                )
                reasons.setdefault(bracket, set()).add(f"{direction}_W_crossing")

    ordered_matched = sorted(
        matched_rows, key=lambda row: float(row["axis_value"])
    )
    for left, right in zip(ordered_matched[:-1], ordered_matched[1:]):
        if bool(left["operational_two_response_criterion_met"]) != bool(
            right["operational_two_response_criterion_met"]
        ):
            bracket = (
                round(float(left["axis_value"]), 10),
                round(float(right["axis_value"]), 10),
            )
            reasons.setdefault(bracket, set()).add(
                "operational_two_response_indicator_change"
            )

    return [
        {
            "lower": lower,
            "upper": upper,
            "reasons": sorted(bracket_reasons),
        }
        for (lower, upper), bracket_reasons in sorted(reasons.items())
    ]


def refined_grid(
    coarse_values: Sequence[float],
    brackets: Sequence[Mapping[str, object]],
    *,
    refinement_step: float = REFINEMENT_STEP,
) -> list[float]:
    """Insert a uniform refined subgrid inside every detected bracket."""
    values = {round(float(value), 10) for value in coarse_values}
    for bracket in brackets:
        lower = float(bracket["lower"])
        upper = float(bracket["upper"])
        values.update(_rounded_grid(lower, upper, refinement_step))
    return sorted(values)


def _contiguous_intervals(values: Sequence[float], grid: Sequence[float]) -> list[list[float]]:
    if not values:
        return []
    positions = {round(float(value), 10): index for index, value in enumerate(grid)}
    ordered = sorted(round(float(value), 10) for value in values)
    intervals: list[list[float]] = []
    start = previous = ordered[0]
    for value in ordered[1:]:
        if positions[value] != positions[previous] + 1:
            intervals.append([float(start), float(previous)])
            start = value
        previous = value
    intervals.append([float(start), float(previous)])
    return intervals


def _phase_state(result: CircuitSimulationResult) -> list[float]:
    return [float(value) for value in result.y[:, 0]]


def _floquet_payload(
    axis: str,
    value: float,
    result: CircuitSimulationResult,
) -> dict[str, object]:
    report = floquet_analysis(
        model_for_axis(axis, value),
        periodic_state=result.y[:, 0],
        refine=True,
        relative_step=2e-5,
        check_step_convergence=True,
    )
    return {
        "spectral_radius": float(report.spectral_radius),
        "stable": bool(report.stable),
        "scaled_map_residual_max": float(report.scaled_residual_max),
        "fd_relative_spectral_change": (
            None
            if report.fd_relative_spectral_change is None
            else float(report.fd_relative_spectral_change)
        ),
        "multipliers": report.multipliers,
        "refined": bool(report.refined),
        "refinement_success": report.refinement_success,
        "refinement_message": report.refinement_message,
    }


def same_input_seed_and_floquet_check(
    axis: str,
    value: float,
) -> dict[str, object]:
    """Verify two standard seeds and their local stability at one axis value."""
    model = model_for_axis(axis, value)
    low = phase_close(model, y0=model.get_initial_conditions("low_override"))
    high = phase_close(model, y0=model.get_initial_conditions("high_override"))
    low_summary = low.cycle_summary()
    high_summary = high.cycle_summary()
    w_gap = abs(float(low_summary["override_mean"]) - float(high_summary["override_mean"]))
    p_gap = abs(float(low_summary["delta_p_mean"]) - float(high_summary["delta_p_mean"]))
    criterion = bool(w_gap > OPERATIONAL_W_GAP and p_gap > OPERATIONAL_P_GAP_MV)
    payload: dict[str, object] = {
        "axis": axis,
        "axis_value": float(value),
        "seed_definition": {
            "low": "model low_override phase-zero seed",
            "high": "model high_override phase-zero seed",
        },
        "low_seed_response": {
            "W_mean": float(low_summary["override_mean"]),
            "P_mean_mV": float(low_summary["delta_p_mean"]),
            "G_mean": float(low_summary["geometry_mean"]),
            "pump_saturation_any_fraction": float(
                low_summary["pump_saturation_any_fraction"]
            ),
            "cycles_to_close": int(low_summary["cycles_to_close"]),
            "closure_error_normalized_to_tolerance": float(
                low_summary["closure_error"]
            ),
            "trajectory_closure_normalized_to_tolerance": float(
                low_summary["trajectory_closure_error"]
            ),
            "phase_state": _phase_state(low),
        },
        "high_seed_response": {
            "W_mean": float(high_summary["override_mean"]),
            "P_mean_mV": float(high_summary["delta_p_mean"]),
            "G_mean": float(high_summary["geometry_mean"]),
            "pump_saturation_any_fraction": float(
                high_summary["pump_saturation_any_fraction"]
            ),
            "cycles_to_close": int(high_summary["cycles_to_close"]),
            "closure_error_normalized_to_tolerance": float(
                high_summary["closure_error"]
            ),
            "trajectory_closure_normalized_to_tolerance": float(
                high_summary["trajectory_closure_error"]
            ),
            "phase_state": _phase_state(high),
        },
        "W_gap": float(w_gap),
        "P_gap_mV": float(p_gap),
        "operational_two_response_criterion_met": criterion,
        "floquet": None,
    }
    if criterion:
        try:
            payload["floquet"] = {
                "low_seed_response": _floquet_payload(axis, value, low),
                "high_seed_response": _floquet_payload(axis, value, high),
            }
        except (RuntimeError, ValueError, np.linalg.LinAlgError) as error:
            payload["floquet"] = {
                "status": "failed",
                "error_type": type(error).__name__,
                "message": str(error),
            }
    return payload


def analyze_axis(
    axis: str,
    *,
    axis_min: float = AXIS_MIN,
    axis_max: float = AXIS_MAX,
    coarse_step: float = COARSE_STEP,
    refinement_step: float = REFINEMENT_STEP,
    perform_floquet: bool = True,
) -> tuple[
    dict[str, object],
    list[dict[str, object]],
    list[dict[str, object]],
]:
    """Run coarse detection, refined continuation and conditional checks."""
    coarse_values = _rounded_grid(axis_min, axis_max, coarse_step)
    ascending_coarse, _ = run_warm_started_path(
        axis, coarse_values, direction="ascending", coarse_step=coarse_step
    )
    descending_coarse, _ = run_warm_started_path(
        axis,
        reversed(coarse_values),
        direction="descending",
        coarse_step=coarse_step,
    )
    matched_coarse = match_paths(ascending_coarse, descending_coarse)
    brackets = detect_transition_brackets(
        ascending_coarse, descending_coarse, matched_coarse
    )
    final_grid = refined_grid(
        coarse_values, brackets, refinement_step=refinement_step
    )

    if len(final_grid) > len(coarse_values):
        ascending_rows, ascending_results = run_warm_started_path(
            axis, final_grid, direction="ascending", coarse_step=coarse_step
        )
        descending_rows, descending_results = run_warm_started_path(
            axis,
            reversed(final_grid),
            direction="descending",
            coarse_step=coarse_step,
        )
    else:
        ascending_rows = ascending_coarse
        descending_rows = descending_coarse
        ascending_results = {}
        descending_results = {}

    matched_rows = match_paths(ascending_rows, descending_rows)
    qualified = [
        row
        for row in matched_rows
        if bool(row["operational_two_response_criterion_met"])
    ]
    maximum = max(
        matched_rows,
        key=lambda row: (
            min(
                float(row["W_gap"]) / OPERATIONAL_W_GAP,
                float(row["P_gap_mV"]) / OPERATIONAL_P_GAP_MV,
            ),
            float(row["W_gap"]),
        ),
    )
    qualified_values = [float(row["axis_value"]) for row in qualified]
    same_input_check: dict[str, object] | None = None
    specification = AXIS_SPECIFICATIONS[axis]
    if (
        perform_floquet
        and bool(specification["intervention_facing"])
        and qualified
    ):
        interior = [
            row
            for row in qualified
            if axis_min < float(row["axis_value"]) < axis_max
        ]
        if interior:
            candidate = max(
                interior,
                key=lambda row: min(
                    float(row["W_gap"]) / OPERATIONAL_W_GAP,
                    float(row["P_gap_mV"]) / OPERATIONAL_P_GAP_MV,
                ),
            )
            same_input_check = same_input_seed_and_floquet_check(
                axis, float(candidate["axis_value"])
            )

    all_rows = sorted(
        [*ascending_rows, *descending_rows],
        key=lambda row: (
            str(row["axis"]),
            str(row["direction"]),
            float(row["axis_value"]),
        ),
    )
    final_brackets = detect_transition_brackets(
        ascending_rows, descending_rows, matched_rows
    )
    ascending_switch_observed = any(
        "ascending_W_crossing" in bracket["reasons"]
        for bracket in final_brackets
    )
    descending_switch_observed = any(
        "descending_W_crossing" in bracket["reasons"]
        for bracket in final_brackets
    )
    matched_by_value = {
        round(float(row["axis_value"]), 10): row for row in matched_rows
    }
    transition_orbit_summaries = []
    for bracket in final_brackets:
        transition_orbit_summaries.append(
            {
                "lower_axis_value": float(bracket["lower"]),
                "upper_axis_value": float(bracket["upper"]),
                "reasons": list(bracket["reasons"]),
                "lower_orbit_comparison": matched_by_value[
                    round(float(bracket["lower"]), 10)
                ],
                "upper_orbit_comparison": matched_by_value[
                    round(float(bracket["upper"]), 10)
                ],
            }
        )
    endpoint_closures = [
        float(row["endpoint_closure_normalized_to_tolerance"])
        for row in all_rows
    ]
    trajectory_closures = [
        float(row["trajectory_closure_normalized_to_tolerance"])
        for row in all_rows
    ]
    cycles = [int(row["cycles_to_close"]) for row in all_rows]
    qualified_high_saturation = []
    for row in qualified:
        if float(row["ascending_W_mean"]) >= float(row["descending_W_mean"]):
            qualified_high_saturation.append(
                float(row["ascending_pump_saturation_any_fraction"])
            )
        else:
            qualified_high_saturation.append(
                float(row["descending_pump_saturation_any_fraction"])
            )
    summary: dict[str, object] = {
        "axis": axis,
        **specification,
        "axis_range": [float(axis_min), float(axis_max)],
        "coarse_step": float(coarse_step),
        "refinement_step": float(refinement_step),
        "coarse_transition_brackets": brackets,
        "final_transition_brackets": final_brackets,
        "transition_orbit_summaries": transition_orbit_summaries,
        "ascending_switch_observed": ascending_switch_observed,
        "descending_switch_observed": descending_switch_observed,
        "closed_loop_observed": bool(
            ascending_switch_observed and descending_switch_observed
        ),
        "upper_boundary_censored": bool(
            qualified_values
            and np.isclose(max(qualified_values), axis_max)
        ),
        "high_branch_initialization": (
            "The descending path was initialized at the maximum axis value "
            "from the model's high_override phase-zero seed. This seed was "
            "imposed and was not reached by the ascending single-axis path."
        ),
        "complete_input_vector": {
            "order": ["u_R", "u_L", "u_D", "u_S", "u_K"],
            "active_coordinate": axis,
            "active_range": [float(axis_min), float(axis_max)],
            "all_other_coordinates": 0.0,
            "composite_sigma": 0.0,
        },
        "final_grid": [float(value) for value in final_grid],
        "n_final_grid_values": len(final_grid),
        "n_phase_closed_path_points": len(all_rows),
        "all_path_points_phase_closed": all(bool(row["periodic"]) for row in all_rows),
        "closure_error_definition": (
            "Dimensionless error normalized to the declared solver closure "
            "tolerance; values below 1 pass."
        ),
        "maximum_endpoint_closure_normalized_to_tolerance": float(
            max(endpoint_closures)
        ),
        "maximum_trajectory_closure_normalized_to_tolerance": float(
            max(trajectory_closures)
        ),
        "maximum_cycles_to_close": int(max(cycles)),
        "operational_thresholds": {
            "strict_W_gap_greater_than": OPERATIONAL_W_GAP,
            "strict_P_gap_mV_greater_than": OPERATIONAL_P_GAP_MV,
        },
        "operational_two_response_criterion_met": bool(qualified),
        "qualified_axis_values": qualified_values,
        "qualified_intervals_on_final_grid": _contiguous_intervals(
            qualified_values, final_grid
        ),
        "qualified_high_branch_saturation": {
            "minimum_pump_saturation_any_fraction": (
                None
                if not qualified_high_saturation
                else float(min(qualified_high_saturation))
            ),
            "maximum_pump_saturation_any_fraction": (
                None
                if not qualified_high_saturation
                else float(max(qualified_high_saturation))
            ),
            "fully_saturated_at_every_qualified_value": bool(
                qualified_high_saturation
                and all(
                    np.isclose(value, 1.0)
                    for value in qualified_high_saturation
                )
            ),
        },
        "maximum_matched_path_gap": {
            "axis_value": float(maximum["axis_value"]),
            "W_gap": float(maximum["W_gap"]),
            "P_gap_mV": float(maximum["P_gap_mV"]),
            "G_gap": float(maximum["G_gap"]),
        },
        "same_input_seed_and_floquet_check": same_input_check,
        "interpretation": (
            "This single-axis continuation satisfies the prespecified numerical "
            "two-response criterion on at least one matched axis value."
            if qualified
            else "No matched axis value satisfied both prespecified numerical "
            "two-response gaps on the tested grid."
        ),
    }
    if not bool(specification["intervention_facing"]):
        summary["interpretation_guard"] = (
            "This is a controller-level coordinate, not a directly calibrated "
            "experimental perturbation."
        )
    else:
        summary["interpretation_guard"] = (
            "The normalized axis is intervention-facing but remains uncalibrated; "
            "the result does not define a biological dose or establish sufficiency "
            "outside this deterministic model."
        )
    return summary, all_rows, matched_rows


def _analyze_axis_job(
    arguments: tuple[str, float, float, float, float, bool],
) -> tuple[
    dict[str, object],
    list[dict[str, object]],
    list[dict[str, object]],
]:
    """Pickle-safe process-pool adapter for one complete axis analysis."""
    axis, axis_min, axis_max, coarse_step, refinement_step, perform_floquet = arguments
    return analyze_axis(
        axis,
        axis_min=axis_min,
        axis_max=axis_max,
        coarse_step=coarse_step,
        refinement_step=refinement_step,
        perform_floquet=perform_floquet,
    )


def _write_csv(path: Path, rows: Sequence[Mapping[str, object]], columns: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(columns))
        writer.writeheader()
        writer.writerows({column: row.get(column) for column in columns} for row in rows)


def _write_json(path: Path, payload: Mapping[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def run_analysis(
    *,
    axes: Sequence[str] = tuple(AXIS_SPECIFICATIONS),
    artifact_dir: Path = ARTIFACT_DIR,
    axis_min: float = AXIS_MIN,
    axis_max: float = AXIS_MAX,
    coarse_step: float = COARSE_STEP,
    refinement_step: float = REFINEMENT_STEP,
    perform_floquet: bool = True,
    workers: int = 1,
) -> dict[str, object]:
    """Run requested axes and persist row-level plus summary artifacts."""
    if workers < 1:
        raise ValueError("workers must be at least one")
    summaries: dict[str, dict[str, object]] = {}
    path_rows: list[dict[str, object]] = []
    matched_rows: list[dict[str, object]] = []
    jobs = [
        (
            axis,
            axis_min,
            axis_max,
            coarse_step,
            refinement_step,
            perform_floquet,
        )
        for axis in axes
    ]
    if workers == 1 or len(jobs) == 1:
        results = [_analyze_axis_job(job) for job in jobs]
    else:
        with ProcessPoolExecutor(max_workers=min(workers, len(jobs))) as executor:
            results = list(executor.map(_analyze_axis_job, jobs))
    for axis, (summary, axis_paths, axis_matched) in zip(axes, results):
        summaries[axis] = summary
        path_rows.extend(axis_paths)
        matched_rows.extend(axis_matched)

    payload: dict[str, object] = {
        "schema_version": "1.0",
        "analysis": "decomposed_disturbance_input_phase_closed_continuation",
        "model_version": "1.0.0",
        "input_definition": {
            axis: dict(specification)
            for axis, specification in AXIS_SPECIFICATIONS.items()
        },
        "diagonal_composite_definition": asdict(
            DisturbanceInputs.from_composite(1.0)
        ),
        "design": {
            "tested_axes": list(axes),
            "axis_range": [float(axis_min), float(axis_max)],
            "coarse_step": float(coarse_step),
            "refinement_step": float(refinement_step),
            "ascending_initialization": (
                "low_override phase-zero seed at the minimum axis value"
            ),
            "descending_initialization": (
                "high_override phase-zero seed at the maximum axis value"
            ),
            "warm_start": "final state of the preceding phase-closed point",
            "phase_grid_points": int(PHASE_T.size),
            "maximum_cycles": 160,
            "solver": "RK45",
            "solver_rtol": 1e-6,
            "solver_atol": 1e-8,
            "solver_max_step_h": 0.5,
            "closure_error_reporting": (
                "Endpoint and successive-waveform closure values are "
                "dimensionless errors normalized to the declared closure "
                "tolerances; values below 1 pass."
            ),
            "parallel_axis_workers": int(min(workers, len(jobs))),
            "operational_two_response_criterion": (
                f"strict W gap > {OPERATIONAL_W_GAP} and strict P gap > "
                f"{OPERATIONAL_P_GAP_MV} mV at the same axis value"
            ),
            "transition_bracket_definition": (
                "crossing of W=0.5 on either path or a change in the matched-path "
                "two-response indicator"
            ),
        },
        "axes": summaries,
        "artifact_files": {
            "path_rows": "decomposed_input_paths.csv",
            "matched_path_comparisons": "decomposed_input_matched_comparisons.csv",
            "summary": "decomposed_input_analysis.json",
        },
        "global_interpretation_guard": (
            "These deterministic normalized coordinates are not calibrated doses. "
            "Path separation is a model property under the declared seeds, bounds, "
            "solver and thresholds; it is not evidence that an intervention is "
            "biologically sufficient or that untested initial states share the "
            "same basin structure."
        ),
    }
    _write_csv(artifact_dir / "decomposed_input_paths.csv", path_rows, PATH_COLUMNS)
    _write_csv(
        artifact_dir / "decomposed_input_matched_comparisons.csv",
        matched_rows,
        MATCHED_COLUMNS,
    )
    _write_json(artifact_dir / "decomposed_input_analysis.json", payload)
    return payload


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--axes",
        nargs="+",
        choices=tuple(AXIS_SPECIFICATIONS),
        default=list(AXIS_SPECIFICATIONS),
    )
    parser.add_argument("--axis-min", type=float, default=AXIS_MIN)
    parser.add_argument("--axis-max", type=float, default=AXIS_MAX)
    parser.add_argument("--coarse-step", type=float, default=COARSE_STEP)
    parser.add_argument("--refinement-step", type=float, default=REFINEMENT_STEP)
    parser.add_argument(
        "--skip-floquet",
        action="store_true",
        help="Skip conditional same-input multistart and Floquet checks.",
    )
    parser.add_argument(
        "--artifact-dir",
        type=Path,
        default=ARTIFACT_DIR,
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=1,
        help="Independent axis processes; within-axis warm-start order remains serial.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = run_analysis(
        axes=args.axes,
        artifact_dir=args.artifact_dir,
        axis_min=args.axis_min,
        axis_max=args.axis_max,
        coarse_step=args.coarse_step,
        refinement_step=args.refinement_step,
        perform_floquet=not args.skip_floquet,
        workers=args.workers,
    )
    for axis in args.axes:
        summary = payload["axes"][axis]
        print(
            f"{axis}: criterion="
            f"{summary['operational_two_response_criterion_met']}, "
            f"max W gap={summary['maximum_matched_path_gap']['W_gap']:.6g}, "
            f"max P gap={summary['maximum_matched_path_gap']['P_gap_mV']:.6g} mV"
        )


if __name__ == "__main__":
    main()
