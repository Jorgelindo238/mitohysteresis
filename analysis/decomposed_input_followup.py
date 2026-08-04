"""Actuator sensitivity and accessibility tests for the u_D-only response pair.

The decomposed-input continuation identified two locally attracting recurring
responses at ``u_D=1.9`` under the nominal hard pump-command clip.  This script
asks two narrower questions:

1. Do the two standard-seed responses remain distinct when the actuator law or
   its upper bound is changed?
2. Can a declared library of bounded, phase-aligned ``u_D``-only histories
   starting from the default low-W reference induce the high-W response?

The accessibility library is a finite numerical challenge set, not a formal
reachability proof.  All final classifications are made after phase closure at
the same final input ``u_D=1.9``.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Mapping, Sequence

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from analysis.decomposed_input_analysis import (
    OPERATIONAL_P_GAP_MV,
    OPERATIONAL_W_GAP,
    PHASE_T,
    disturbance_for_axis,
    phase_close,
    run_warm_started_path,
)
from analysis.formal_dynamics import floquet_analysis
from analysis.remediation_analyses import (
    ActuatorSensitivityModel,
    actuator_sensitivity_specifications,
)
from src.model_circuit import MitochondrialCircuitModel
from src.simulation_circuit import (
    CircuitSimulationResult,
    simulate,
    simulate_to_periodic_cycle,
)


ARTIFACT_DIR = REPO_ROOT / "artifacts"
FINAL_UD = 1.9
ACCESSIBILITY_MAX_UD = 2.0
STATE_SCALES = np.array([180.0, 0.40, 1.0, 0.50, 1.0], dtype=float)
PULSE_AMPLITUDES = tuple(float(value) for value in np.arange(0.25, 2.01, 0.25))
PULSE_DURATIONS_CYCLES = (1, 2, 4, 8, 16)
RAMP_SPECIFICATIONS = (
    ("staircase_step_0p50_dwell_1_cycle", 0.50, 1),
    ("staircase_step_0p50_dwell_2_cycles", 0.50, 2),
    ("staircase_step_0p25_dwell_1_cycle", 0.25, 1),
    ("staircase_step_0p25_dwell_2_cycles", 0.25, 2),
    ("staircase_step_0p10_dwell_1_cycle", 0.10, 1),
    ("staircase_step_0p10_dwell_2_cycles", 0.10, 2),
)

ACTUATOR_COLUMNS = (
    "configuration",
    "actuator_kind",
    "actuator_upper_bound",
    "smooth_width",
    "preserve_maximum_pump_capacity",
    "branch_seed",
    "periodic",
    "W_mean",
    "P_mean_mV",
    "G_mean",
    "rho_mean",
    "V_mean_mV",
    "delta_pH_mean",
    "cycles_to_close",
    "endpoint_closure_normalized_to_tolerance",
    "trajectory_closure_normalized_to_tolerance",
    "pump_saturation_any_fraction",
    "nominal_raw_above_one_fraction",
    "actual_hard_upper_saturation_fraction",
    "smooth_upper_transition_layer_fraction",
    "raw_above_configured_upper_fraction",
    "effective_actuator_input_min",
    "effective_actuator_input_max",
    "pump_raw_unclipped_min",
    "pump_raw_unclipped_max",
    "configured_upper_margin_min",
    "configured_upper_exceedance_max",
    "effective_actuator_headroom_min",
    "normalized_maximum_pump_flux_authority",
    "state_bound_contact_any_fraction",
    "floquet_attempted",
    "floquet_stable",
    "floquet_spectral_radius",
    "floquet_scaled_map_residual_max",
    "floquet_fd_relative_spectral_change",
)

ACTUATOR_COMPARISON_COLUMNS = (
    "configuration",
    "actuator_kind",
    "actuator_upper_bound",
    "smooth_width",
    "preserve_maximum_pump_capacity",
    "both_phase_closed",
    "W_gap",
    "P_gap_mV",
    "G_gap",
    "operational_two_response_criterion_met",
    "low_actual_hard_upper_saturation_fraction",
    "high_actual_hard_upper_saturation_fraction",
    "low_smooth_upper_transition_layer_fraction",
    "high_smooth_upper_transition_layer_fraction",
    "low_configured_upper_margin_min",
    "high_configured_upper_margin_min",
    "both_floquet_stable",
)

ACCESSIBILITY_COLUMNS = (
    "protocol",
    "protocol_family",
    "maximum_u_D",
    "exposure_cycles",
    "pulse_amplitude",
    "pulse_duration_cycles",
    "ramp_step",
    "ramp_dwell_cycles",
    "transient_W_max",
    "transient_W_final",
    "transient_rho_max",
    "final_periodic",
    "final_W_mean",
    "final_P_mean_mV",
    "final_G_mean",
    "final_rho_mean",
    "final_cycles_to_close",
    "final_endpoint_closure_normalized_to_tolerance",
    "final_trajectory_closure_normalized_to_tolerance",
    "distance_to_low_reference",
    "distance_to_high_reference",
    "nearest_reference",
    "W_gap_from_low_reference",
    "P_gap_from_low_reference_mV",
    "high_response_reached",
)


def actuator_model(
    specification: Mapping[str, object],
    *,
    u_d: float = FINAL_UD,
) -> ActuatorSensitivityModel:
    """Construct one actuator variant with only the impairment input active."""
    return ActuatorSensitivityModel(
        sigma=0.0,
        disturbance_inputs=disturbance_for_axis("u_D", u_d),
        actuator_kind=str(specification["actuator_kind"]),
        actuator_upper_bound=float(specification["upper_bound"]),
        smooth_width=float(specification["smooth_width"]),
        preserve_maximum_pump_capacity=bool(specification["preserve_capacity"]),
    )


def _phase_close_actuator(
    model: ActuatorSensitivityModel,
    *,
    y0: Sequence[float],
) -> CircuitSimulationResult:
    return phase_close(model, y0=np.asarray(y0, dtype=float))


def _state_bound_contact_any_fraction(
    summary: Mapping[str, float],
) -> float:
    keys = (
        "delta_psi_lower_bound_fraction",
        "delta_psi_upper_bound_fraction",
        "delta_pH_lower_bound_fraction",
        "delta_pH_upper_bound_fraction",
        "geometry_lower_bound_fraction",
        "geometry_upper_bound_fraction",
        "rho_lower_bound_fraction",
        "rho_upper_bound_fraction",
        "override_lower_bound_fraction",
        "override_upper_bound_fraction",
    )
    return float(max(float(summary[key]) for key in keys))


def actuator_contact_diagnostics(
    result: CircuitSimulationResult,
    model: ActuatorSensitivityModel,
) -> dict[str, float]:
    """Return configuration-aware saturation and boundary-contact metrics."""
    raw = np.asarray(result.pump_raw_unclipped, dtype=float)
    effective = np.asarray(result.pump_raw, dtype=float)
    upper = model.actuator_upper_bound
    width = model.smooth_width
    summary = result.cycle_summary()
    return {
        "pump_saturation_any_fraction": float(
            summary["pump_saturation_any_fraction"]
        ),
        "nominal_raw_above_one_fraction": float(
            result.time_fraction(raw >= 1.0)
        ),
        "raw_above_configured_upper_fraction": float(
            result.time_fraction(raw >= upper)
        ),
        "actual_hard_upper_saturation_fraction": float(
            result.time_fraction(raw >= upper)
            if model.actuator_kind == "hard_clip"
            else 0.0
        ),
        "smooth_upper_transition_layer_fraction": float(
            result.time_fraction(raw >= upper - 3.0 * width)
            if model.actuator_kind == "smooth_clip"
            else 0.0
        ),
        "effective_actuator_input_min": float(np.min(effective)),
        "effective_actuator_input_max": float(np.max(effective)),
        "pump_raw_unclipped_min": float(np.min(raw)),
        "pump_raw_unclipped_max": float(np.max(raw)),
        "configured_upper_margin_min": float(upper - np.max(raw)),
        "configured_upper_exceedance_max": float(
            max(float(np.max(raw) - upper), 0.0)
        ),
        "effective_actuator_headroom_min": float(upper - np.max(effective)),
        "normalized_maximum_pump_flux_authority": float(
            upper * model.actuator_flux_scale
        ),
        "state_bound_contact_any_fraction": _state_bound_contact_any_fraction(
            summary
        ),
    }


def _floquet_result(
    model: ActuatorSensitivityModel,
    result: CircuitSimulationResult,
) -> dict[str, object]:
    report = floquet_analysis(
        model,
        periodic_state=result.y[:, 0],
        refine=True,
        relative_step=2e-5,
        check_step_convergence=True,
    )
    return {
        "stable": bool(report.stable),
        "spectral_radius": float(report.spectral_radius),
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


def _actuator_branch_row(
    configuration: str,
    specification: Mapping[str, object],
    branch_seed: str,
    result: CircuitSimulationResult,
    contacts: Mapping[str, float],
    floquet: Mapping[str, object] | None,
    floquet_attempted: bool,
) -> dict[str, object]:
    summary = result.cycle_summary()
    periodicity = result.check_periodicity()
    return {
        "configuration": configuration,
        "actuator_kind": specification["actuator_kind"],
        "actuator_upper_bound": float(specification["upper_bound"]),
        "smooth_width": float(specification["smooth_width"]),
        "preserve_maximum_pump_capacity": bool(
            specification["preserve_capacity"]
        ),
        "branch_seed": branch_seed,
        "periodic": bool(periodicity["passed"]),
        "W_mean": float(summary["override_mean"]),
        "P_mean_mV": float(summary["delta_p_mean"]),
        "G_mean": float(summary["geometry_mean"]),
        "rho_mean": float(summary["rho_mean"]),
        "V_mean_mV": float(summary["V_mean"]),
        "delta_pH_mean": float(summary["delta_pH_mean"]),
        "cycles_to_close": int(summary["cycles_to_close"]),
        "endpoint_closure_normalized_to_tolerance": float(
            periodicity["endpoint_closure_error"]
        ),
        "trajectory_closure_normalized_to_tolerance": float(
            periodicity["trajectory_closure_error"]
        ),
        **contacts,
        "floquet_attempted": floquet_attempted,
        "floquet_stable": None if floquet is None else bool(floquet["stable"]),
        "floquet_spectral_radius": (
            None if floquet is None else float(floquet["spectral_radius"])
        ),
        "floquet_scaled_map_residual_max": (
            None
            if floquet is None
            else float(floquet["scaled_map_residual_max"])
        ),
        "floquet_fd_relative_spectral_change": (
            None
            if floquet is None
            else floquet["fd_relative_spectral_change"]
        ),
    }


def analyze_actuator_configuration(
    job: tuple[str, dict[str, object]],
) -> tuple[dict[str, object], list[dict[str, object]]]:
    """Test one actuator specification with standard low/high seeds."""
    configuration, specification = job
    model = actuator_model(specification)
    low = _phase_close_actuator(
        model, y0=model.get_initial_conditions("low_override")
    )
    high_model = actuator_model(specification)
    high = _phase_close_actuator(
        high_model, y0=high_model.get_initial_conditions("high_override")
    )
    low_summary = low.cycle_summary()
    high_summary = high.cycle_summary()
    low_contacts = actuator_contact_diagnostics(low, model)
    high_contacts = actuator_contact_diagnostics(high, high_model)
    w_gap = abs(float(low_summary["override_mean"]) - float(high_summary["override_mean"]))
    p_gap = abs(float(low_summary["delta_p_mean"]) - float(high_summary["delta_p_mean"]))
    g_gap = abs(float(low_summary["geometry_mean"]) - float(high_summary["geometry_mean"]))
    criterion = bool(w_gap > OPERATIONAL_W_GAP and p_gap > OPERATIONAL_P_GAP_MV)

    low_floquet: dict[str, object] | None = None
    high_floquet: dict[str, object] | None = None
    floquet_error: dict[str, str] | None = None
    if criterion:
        try:
            low_floquet = _floquet_result(model, low)
            high_floquet = _floquet_result(high_model, high)
        except (RuntimeError, ValueError, np.linalg.LinAlgError) as error:
            floquet_error = {
                "error_type": type(error).__name__,
                "message": str(error),
            }

    rows = [
        _actuator_branch_row(
            configuration,
            specification,
            "low_override",
            low,
            low_contacts,
            low_floquet,
            criterion,
        ),
        _actuator_branch_row(
            configuration,
            specification,
            "high_override",
            high,
            high_contacts,
            high_floquet,
            criterion,
        ),
    ]
    comparison: dict[str, object] = {
        "configuration": configuration,
        "actuator_kind": specification["actuator_kind"],
        "actuator_upper_bound": float(specification["upper_bound"]),
        "smooth_width": float(specification["smooth_width"]),
        "preserve_maximum_pump_capacity": bool(
            specification["preserve_capacity"]
        ),
        "both_phase_closed": bool(
            low.check_periodicity()["passed"] and high.check_periodicity()["passed"]
        ),
        "W_gap": float(w_gap),
        "P_gap_mV": float(p_gap),
        "G_gap": float(g_gap),
        "operational_two_response_criterion_met": criterion,
        "low_actual_hard_upper_saturation_fraction": float(
            low_contacts["actual_hard_upper_saturation_fraction"]
        ),
        "high_actual_hard_upper_saturation_fraction": float(
            high_contacts["actual_hard_upper_saturation_fraction"]
        ),
        "low_smooth_upper_transition_layer_fraction": float(
            low_contacts["smooth_upper_transition_layer_fraction"]
        ),
        "high_smooth_upper_transition_layer_fraction": float(
            high_contacts["smooth_upper_transition_layer_fraction"]
        ),
        "low_configured_upper_margin_min": float(
            low_contacts["configured_upper_margin_min"]
        ),
        "high_configured_upper_margin_min": float(
            high_contacts["configured_upper_margin_min"]
        ),
        "both_floquet_stable": (
            None
            if low_floquet is None or high_floquet is None
            else bool(low_floquet["stable"] and high_floquet["stable"])
        ),
        "floquet": {
            "low_override": low_floquet,
            "high_override": high_floquet,
            "error": floquet_error,
        },
    }
    return comparison, rows


def run_actuator_sensitivity(
    *,
    workers: int = 1,
) -> tuple[dict[str, object], list[dict[str, object]], list[dict[str, object]]]:
    specifications = actuator_sensitivity_specifications()
    jobs = [(label, dict(specification)) for label, specification in specifications.items()]
    if workers > 1:
        with ProcessPoolExecutor(max_workers=min(workers, len(jobs))) as executor:
            outputs = list(executor.map(analyze_actuator_configuration, jobs))
    else:
        outputs = [analyze_actuator_configuration(job) for job in jobs]
    comparisons = [output[0] for output in outputs]
    branch_rows = [row for output in outputs for row in output[1]]
    retained = [
        row
        for row in comparisons
        if bool(row["operational_two_response_criterion_met"])
    ]
    payload: dict[str, object] = {
        "analysis": "u_D_1p9_actuator_representation_and_bound_sensitivity",
        "u_D": FINAL_UD,
        "all_other_disturbance_inputs": 0.0,
        "complete_input_vector": {
            "order": ["u_R", "u_L", "u_D", "u_S", "u_K"],
            "value": [0.0, 0.0, FINAL_UD, 0.0, 0.0],
            "composite_sigma": 0.0,
        },
        "input_status": {
            "intervention_facing": True,
            "calibration_status": "uncalibrated_normalized_coordinate",
            "experimentally_operational": False,
        },
        "standard_seeds": ["low_override", "high_override"],
        "high_branch_initialization": (
            "The high response is initialized from the imposed high_override "
            "phase-zero seed; this analysis tests retention, not induction."
        ),
        "closure_error_reporting": (
            "Closure values are dimensionless errors normalized to the declared "
            "closure tolerances; values below 1 pass."
        ),
        "operational_thresholds": {
            "strict_W_gap_greater_than": OPERATIONAL_W_GAP,
            "strict_P_gap_mV_greater_than": OPERATIONAL_P_GAP_MV,
        },
        "configurations": comparisons,
        "n_configurations": len(comparisons),
        "n_retaining_operational_pair": len(retained),
        "all_configurations_retained_operational_pair": len(retained)
        == len(comparisons),
        "configurations_not_retaining_pair": [
            row["configuration"]
            for row in comparisons
            if not bool(row["operational_two_response_criterion_met"])
        ],
        "all_retained_pairs_locally_stable": bool(
            retained
            and all(row["both_floquet_stable"] is True for row in retained)
        ),
        "interpretation_guard": (
            "These are two-seed, one-input local recurrence and Floquet tests. "
            "They do not prove global coexistence or accessibility, and the "
            "normalized u_D coordinate is not a calibrated exposure."
        ),
    }
    return payload, branch_rows, comparisons


def base_ud_model(value: float) -> MitochondrialCircuitModel:
    return MitochondrialCircuitModel(
        sigma=0.0,
        disturbance_inputs=disturbance_for_axis("u_D", value),
    )


def simulate_one_cycle(
    value: float,
    state: Sequence[float],
) -> CircuitSimulationResult:
    model = base_ud_model(value)
    return simulate(
        model,
        (0.0, model.params.cell_cycle_period),
        y0=np.asarray(state, dtype=float),
        t_eval=PHASE_T,
        method="RK45",
        rtol=1e-6,
        atol=1e-8,
        max_step=0.5,
    )


def _transient_exposure(
    schedule: Sequence[float],
    initial_state: Sequence[float],
) -> tuple[np.ndarray, float, float, float]:
    state = np.asarray(initial_state, dtype=float).copy()
    maximum_w = float(state[MitochondrialCircuitModel.IDX_W])
    maximum_rho = float(state[MitochondrialCircuitModel.IDX_RHO])
    for value in schedule:
        result = simulate_one_cycle(float(value), state)
        maximum_w = max(maximum_w, float(np.max(result.override)))
        maximum_rho = max(maximum_rho, float(np.max(result.rho)))
        state = result.final_state
    return (
        state,
        float(maximum_w),
        float(state[MitochondrialCircuitModel.IDX_W]),
        float(maximum_rho),
    )


def _reference_distance(
    state: Sequence[float],
    reference: CircuitSimulationResult,
) -> float:
    return float(
        np.linalg.norm(
            (np.asarray(state, dtype=float) - reference.y[:, 0]) / STATE_SCALES
        )
    )


def classify_accessibility_response(
    result: CircuitSimulationResult,
    *,
    low_reference: CircuitSimulationResult,
    high_reference: CircuitSimulationResult,
) -> dict[str, object]:
    """Classify a final recurring response relative to both u_D=1.9 cycles."""
    summary = result.cycle_summary()
    low_summary = low_reference.cycle_summary()
    phase_state = result.y[:, 0]
    distance_low = _reference_distance(phase_state, low_reference)
    distance_high = _reference_distance(phase_state, high_reference)
    w_gap = abs(float(summary["override_mean"]) - float(low_summary["override_mean"]))
    p_gap = abs(float(summary["delta_p_mean"]) - float(low_summary["delta_p_mean"]))
    nearest = "high_W" if distance_high < distance_low else "low_W"
    reached = bool(
        nearest == "high_W"
        and float(summary["override_mean"]) > 0.5
        and w_gap > OPERATIONAL_W_GAP
        and p_gap > OPERATIONAL_P_GAP_MV
    )
    periodicity = result.check_periodicity()
    return {
        "final_periodic": bool(periodicity["passed"]),
        "final_W_mean": float(summary["override_mean"]),
        "final_P_mean_mV": float(summary["delta_p_mean"]),
        "final_G_mean": float(summary["geometry_mean"]),
        "final_rho_mean": float(summary["rho_mean"]),
        "final_cycles_to_close": int(summary["cycles_to_close"]),
        "final_endpoint_closure_normalized_to_tolerance": float(
            periodicity["endpoint_closure_error"]
        ),
        "final_trajectory_closure_normalized_to_tolerance": float(
            periodicity["trajectory_closure_error"]
        ),
        "distance_to_low_reference": distance_low,
        "distance_to_high_reference": distance_high,
        "nearest_reference": nearest,
        "W_gap_from_low_reference": float(w_gap),
        "P_gap_from_low_reference_mV": float(p_gap),
        "high_response_reached": reached,
    }


def _finish_accessibility_protocol(
    *,
    protocol: str,
    protocol_family: str,
    schedule: Sequence[float],
    reference_state: Sequence[float],
    low_reference: CircuitSimulationResult,
    high_reference: CircuitSimulationResult,
    pulse_amplitude: float | None = None,
    pulse_duration_cycles: int | None = None,
    ramp_step: float | None = None,
    ramp_dwell_cycles: int | None = None,
) -> dict[str, object]:
    state, transient_w_max, transient_w_final, transient_rho_max = (
        _transient_exposure(schedule, reference_state)
        if schedule
        else (
            np.asarray(reference_state, dtype=float),
            float(reference_state[MitochondrialCircuitModel.IDX_W]),
            float(reference_state[MitochondrialCircuitModel.IDX_W]),
            float(reference_state[MitochondrialCircuitModel.IDX_RHO]),
        )
    )
    final = phase_close(base_ud_model(FINAL_UD), y0=state)
    return {
        "protocol": protocol,
        "protocol_family": protocol_family,
        "maximum_u_D": float(max(schedule)) if schedule else FINAL_UD,
        "exposure_cycles": len(schedule),
        "pulse_amplitude": pulse_amplitude,
        "pulse_duration_cycles": pulse_duration_cycles,
        "ramp_step": ramp_step,
        "ramp_dwell_cycles": ramp_dwell_cycles,
        "transient_W_max": transient_w_max,
        "transient_W_final": transient_w_final,
        "transient_rho_max": transient_rho_max,
        **classify_accessibility_response(
            final,
            low_reference=low_reference,
            high_reference=high_reference,
        ),
    }


def _pulse_job(
    job: tuple[
        float,
        int,
        list[float],
        CircuitSimulationResult,
        CircuitSimulationResult,
    ],
) -> dict[str, object]:
    amplitude, duration, reference_state, low_reference, high_reference = job
    return _finish_accessibility_protocol(
        protocol=f"pulse_uD_{amplitude:.2f}_{duration:02d}_cycles",
        protocol_family="phase_aligned_constant_pre_exposure",
        schedule=[amplitude] * duration,
        reference_state=reference_state,
        low_reference=low_reference,
        high_reference=high_reference,
        pulse_amplitude=amplitude,
        pulse_duration_cycles=duration,
    )


def _staircase_schedule(step: float, dwell_cycles: int) -> list[float]:
    values = np.arange(step, ACCESSIBILITY_MAX_UD + step / 2.0, step)
    return [
        float(round(value, 10))
        for value in values
        for _ in range(dwell_cycles)
    ]


def run_accessibility_analysis(
    *,
    workers: int = 1,
) -> tuple[dict[str, object], list[dict[str, object]]]:
    reference_model = base_ud_model(0.0)
    reference = phase_close(
        reference_model,
        y0=reference_model.get_initial_conditions("low_override"),
    )
    final_model = base_ud_model(FINAL_UD)
    low_reference = phase_close(
        final_model, y0=final_model.get_initial_conditions("low_override")
    )
    high_model = base_ud_model(FINAL_UD)
    high_reference = phase_close(
        high_model, y0=high_model.get_initial_conditions("high_override")
    )
    reference_state = [float(value) for value in reference.y[:, 0]]
    rows: list[dict[str, object]] = [
        _finish_accessibility_protocol(
            protocol="direct_step_0_to_1p9",
            protocol_family="direct_step",
            schedule=[FINAL_UD],
            reference_state=reference_state,
            low_reference=low_reference,
            high_reference=high_reference,
        )
    ]
    for label, step, dwell in RAMP_SPECIFICATIONS:
        rows.append(
            _finish_accessibility_protocol(
                protocol=label,
                protocol_family="finite_staircase_ramp_to_2_then_final_1p9",
                schedule=_staircase_schedule(step, dwell),
                reference_state=reference_state,
                low_reference=low_reference,
                high_reference=high_reference,
                ramp_step=step,
                ramp_dwell_cycles=dwell,
            )
        )

    quasi_rows, quasi_results = run_warm_started_path(
        "u_D",
        np.arange(0.0, ACCESSIBILITY_MAX_UD + 0.05, 0.1),
        direction="ascending",
        coarse_step=0.1,
    )
    quasi_state = quasi_results[round(ACCESSIBILITY_MAX_UD, 10)].final_state
    quasi_final = phase_close(base_ud_model(FINAL_UD), y0=quasi_state)
    quasi_max_w = max(
        float(np.max(result.override)) for result in quasi_results.values()
    )
    quasi_max_rho = max(
        float(np.max(result.rho)) for result in quasi_results.values()
    )
    rows.append(
        {
            "protocol": "quasistatic_phase_closed_ramp_step_0p10",
            "protocol_family": "quasistatic_phase_closed_ramp_to_2_then_final_1p9",
            "maximum_u_D": ACCESSIBILITY_MAX_UD,
            "exposure_cycles": sum(int(row["cycles_to_close"]) for row in quasi_rows),
            "pulse_amplitude": None,
            "pulse_duration_cycles": None,
            "ramp_step": 0.1,
            "ramp_dwell_cycles": None,
            "transient_W_max": quasi_max_w,
            "transient_W_final": float(
                quasi_state[MitochondrialCircuitModel.IDX_W]
            ),
            "transient_rho_max": quasi_max_rho,
            **classify_accessibility_response(
                quasi_final,
                low_reference=low_reference,
                high_reference=high_reference,
            ),
        }
    )

    pulse_jobs = [
        (amplitude, duration, reference_state, low_reference, high_reference)
        for amplitude in PULSE_AMPLITUDES
        for duration in PULSE_DURATIONS_CYCLES
    ]
    if workers > 1:
        with ProcessPoolExecutor(max_workers=min(workers, len(pulse_jobs))) as executor:
            pulse_rows = list(executor.map(_pulse_job, pulse_jobs))
    else:
        pulse_rows = [_pulse_job(job) for job in pulse_jobs]
    rows.extend(pulse_rows)
    rows.sort(key=lambda row: (str(row["protocol_family"]), str(row["protocol"])))

    reached = [row for row in rows if bool(row["high_response_reached"])]
    transient_crossings = [
        row for row in rows if float(row["transient_W_max"]) > 0.5
    ]
    payload: dict[str, object] = {
        "analysis": "u_D_only_high_response_accessibility_challenge",
        "starting_condition": (
            "phase-closed default low-W reference at u_D=0 with all other "
            "disturbance inputs zero"
        ),
        "final_input": {
            "u_D": FINAL_UD,
            "all_other_disturbance_inputs": 0.0,
            "complete_input_vector_order_uR_uL_uD_uS_uK": [
                0.0,
                0.0,
                FINAL_UD,
                0.0,
                0.0,
            ],
        },
        "input_status": {
            "intervention_facing": True,
            "calibration_status": "uncalibrated_normalized_coordinate",
            "experimentally_operational": False,
        },
        "input_bounds": [0.0, ACCESSIBILITY_MAX_UD],
        "protocol_library": {
            "direct_steps": 1,
            "finite_staircase_ramps": len(RAMP_SPECIFICATIONS),
            "quasistatic_phase_closed_ramps": 1,
            "phase_aligned_constant_pre_exposures": len(pulse_jobs),
            "pulse_amplitudes": list(PULSE_AMPLITUDES),
            "pulse_durations_cycles": list(PULSE_DURATIONS_CYCLES),
        },
        "classification": (
            "The final recurring response must be closer to the independently "
            "phase-closed high-W reference than the low-W reference, have W>0.5, "
            f"and differ from the low reference by W>{OPERATIONAL_W_GAP} and "
            f"P>{OPERATIONAL_P_GAP_MV} mV."
        ),
        "closure_error_reporting": (
            "Closure values are dimensionless errors normalized to the declared "
            "closure tolerances; values below 1 pass."
        ),
        "n_protocols": len(rows),
        "n_high_response_reached": len(reached),
        "n_transient_W_above_0p5": len(transient_crossings),
        "maximum_transient_W": float(
            max(float(row["transient_W_max"]) for row in rows)
        ),
        "maximum_final_W_mean": float(
            max(float(row["final_W_mean"]) for row in rows)
        ),
        "minimum_distance_to_high_reference": float(
            min(float(row["distance_to_high_reference"]) for row in rows)
        ),
        "high_response_reached_by_any_tested_protocol": bool(reached),
        "interpretation": (
            "The tested u_D-only histories induced the high-W response."
            if reached
            else "No tested u_D-only history induced the high-W response from "
            "the default low-W reference."
        ),
        "interpretation_guard": (
            "Failure in this finite phase-aligned library is evidence about the "
            "declared protocols, not a mathematical proof of global "
            "unreachability. It supports retention/local coexistence at u_D=1.9 "
            "but not u_D-only induction. Sub-cycle timing, combined inputs, "
            "noise, parameter variation and values above u_D=2 were not tested."
        ),
    }
    return payload, rows


def run_two_solver_crosscheck() -> dict[str, object]:
    """Compare nominal u_D=1.9 responses under RK45 and DOP853."""
    settings = {
        "RK45": {
            "method": "RK45",
            "rtol": 1e-6,
            "atol": 1e-8,
            "max_step": 0.5,
        },
        "DOP853": {
            "method": "DOP853",
            "rtol": 2e-8,
            "atol": 2e-10,
            "max_step": 0.25,
        },
    }
    results: dict[str, dict[str, CircuitSimulationResult]] = {}
    payload_solvers: dict[str, object] = {}
    for solver, setting in settings.items():
        results[solver] = {}
        solver_rows: dict[str, object] = {}
        for branch, regime in (
            ("low_override", "low_override"),
            ("high_override", "high_override"),
        ):
            model = base_ud_model(FINAL_UD)
            result = simulate_to_periodic_cycle(
                model,
                y0=model.get_initial_conditions(regime),
                t_eval=PHASE_T,
                min_cycles=4,
                max_cycles=160,
                method=str(setting["method"]),
                rtol=float(setting["rtol"]),
                atol=float(setting["atol"]),
                max_step=float(setting["max_step"]),
            )
            results[solver][branch] = result
            summary = result.cycle_summary()
            periodicity = result.check_periodicity()
            solver_rows[branch] = {
                "W_mean": float(summary["override_mean"]),
                "P_mean_mV": float(summary["delta_p_mean"]),
                "G_mean": float(summary["geometry_mean"]),
                "rho_mean": float(summary["rho_mean"]),
                "cycles_to_close": int(summary["cycles_to_close"]),
                "endpoint_closure_normalized_to_tolerance": float(
                    periodicity["endpoint_closure_error"]
                ),
                "trajectory_closure_normalized_to_tolerance": float(
                    periodicity["trajectory_closure_error"]
                ),
                "periodic": bool(periodicity["passed"]),
            }
        low = solver_rows["low_override"]
        high = solver_rows["high_override"]
        solver_rows["pair"] = {
            "W_gap": abs(float(low["W_mean"]) - float(high["W_mean"])),
            "P_gap_mV": abs(
                float(low["P_mean_mV"]) - float(high["P_mean_mV"])
            ),
            "operational_two_response_criterion_met": bool(
                abs(float(low["W_mean"]) - float(high["W_mean"]))
                > OPERATIONAL_W_GAP
                and abs(float(low["P_mean_mV"]) - float(high["P_mean_mV"]))
                > OPERATIONAL_P_GAP_MV
            ),
        }
        payload_solvers[solver] = {
            "settings": setting,
            "responses": solver_rows,
        }

    differences: dict[str, object] = {}
    for branch in ("low_override", "high_override"):
        rk = payload_solvers["RK45"]["responses"][branch]
        dop = payload_solvers["DOP853"]["responses"][branch]
        differences[branch] = {
            "absolute_W_mean_difference": abs(
                float(rk["W_mean"]) - float(dop["W_mean"])
            ),
            "absolute_P_mean_difference_mV": abs(
                float(rk["P_mean_mV"]) - float(dop["P_mean_mV"])
            ),
            "absolute_G_mean_difference": abs(
                float(rk["G_mean"]) - float(dop["G_mean"])
            ),
        }
    tolerances = {
        "W_mean": 5e-4,
        "P_mean_mV": 0.1,
        "G_mean": 1e-3,
    }
    agreement = all(
        float(differences[branch]["absolute_W_mean_difference"])
        < tolerances["W_mean"]
        and float(differences[branch]["absolute_P_mean_difference_mV"])
        < tolerances["P_mean_mV"]
        and float(differences[branch]["absolute_G_mean_difference"])
        < tolerances["G_mean"]
        for branch in differences
    )
    return {
        "analysis": "u_D_1p9_two_solver_crosscheck",
        "complete_input_vector_order_uR_uL_uD_uS_uK": [
            0.0,
            0.0,
            FINAL_UD,
            0.0,
            0.0,
        ],
        "solvers": payload_solvers,
        "absolute_differences": differences,
        "prespecified_agreement_tolerances": tolerances,
        "agreement_within_tolerances": bool(agreement),
        "both_solvers_retain_operational_pair": bool(
            all(
                payload_solvers[solver]["responses"]["pair"][
                    "operational_two_response_criterion_met"
                ]
                for solver in payload_solvers
            )
        ),
        "closure_error_reporting": (
            "Closure values are dimensionless errors normalized to tolerance; "
            "values below 1 pass."
        ),
    }


def _write_csv(
    path: Path,
    rows: Sequence[Mapping[str, object]],
    columns: Sequence[str],
) -> None:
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


def run_followup(
    *,
    artifact_dir: Path = ARTIFACT_DIR,
    workers: int = 1,
) -> dict[str, object]:
    actuator, actuator_rows, actuator_comparisons = run_actuator_sensitivity(
        workers=workers
    )
    accessibility, accessibility_rows = run_accessibility_analysis(workers=workers)
    solver_crosscheck = run_two_solver_crosscheck()
    payload: dict[str, object] = {
        "schema_version": "1.0",
        "actuator_sensitivity": actuator,
        "accessibility": accessibility,
        "solver_crosscheck": solver_crosscheck,
        "artifact_files": {
            "actuator_branch_rows": "decomposed_input_actuator_sensitivity.csv",
            "actuator_comparisons": (
                "decomposed_input_actuator_sensitivity_comparisons.csv"
            ),
            "actuator_json": "decomposed_input_actuator_sensitivity.json",
            "accessibility_rows": "decomposed_input_accessibility.csv",
            "accessibility_json": "decomposed_input_accessibility.json",
            "solver_crosscheck_json": "decomposed_input_solver_crosscheck.json",
            "bundle": "decomposed_input_followup.json",
        },
    }
    _write_csv(
        artifact_dir / "decomposed_input_actuator_sensitivity.csv",
        actuator_rows,
        ACTUATOR_COLUMNS,
    )
    _write_csv(
        artifact_dir / "decomposed_input_actuator_sensitivity_comparisons.csv",
        actuator_comparisons,
        ACTUATOR_COMPARISON_COLUMNS,
    )
    _write_json(
        artifact_dir / "decomposed_input_actuator_sensitivity.json", actuator
    )
    _write_csv(
        artifact_dir / "decomposed_input_accessibility.csv",
        accessibility_rows,
        ACCESSIBILITY_COLUMNS,
    )
    _write_json(
        artifact_dir / "decomposed_input_accessibility.json", accessibility
    )
    _write_json(
        artifact_dir / "decomposed_input_solver_crosscheck.json",
        solver_crosscheck,
    )
    _write_json(artifact_dir / "decomposed_input_followup.json", payload)
    return payload


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--artifact-dir", type=Path, default=ARTIFACT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.workers < 1:
        raise ValueError("--workers must be at least one")
    payload = run_followup(
        artifact_dir=args.artifact_dir,
        workers=args.workers,
    )
    actuator = payload["actuator_sensitivity"]
    accessibility = payload["accessibility"]
    print(
        "actuator configurations retaining pair: "
        f"{actuator['n_retaining_operational_pair']}/"
        f"{actuator['n_configurations']}"
    )
    print(
        "u_D-only accessibility: "
        f"{accessibility['n_high_response_reached']}/"
        f"{accessibility['n_protocols']} protocols reached high-W"
    )


if __name__ == "__main__":
    main()
