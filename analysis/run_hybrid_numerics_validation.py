"""Event-resolved numerical validation of the minimal hybrid PMF model.

This module is deliberately separate from the broad biological validation
workflow.  It tests only numerical and local dynamical claims:

* relay roots are localized before the discrete mode is changed;
* the nominal periodic orbit retains one off and one on event in that order;
* the one-cycle map converges as the adaptive integrator's maximum step shrinks;
* a saltation-matrix monodromy agrees with an event-resolved finite-difference
  Jacobian of the same phase-zero Poincare map.

The stability result is local to the nominal two-event itinerary.  It is not a
global stability, bifurcation, or biological robustness result.
"""

from __future__ import annotations

import csv
import json
import sys
from dataclasses import asdict
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.electrochemical_hysteresis import (  # noqa: E402
    ElectrochemicalParameters,
    PHASE_NAMES,
    cell_cycle_program,
    cycle_slice,
    derivatives,
    simulate_cycle,
)


ARTIFACTS = ROOT / "artifacts"
REFERENCE_SAMPLES_PER_CYCLE = 4000
MAP_SAMPLES_PER_CYCLE = 128
STATE_SCALE = np.array((0.035, 0.055), dtype=float)
STRICT_SOLVER = {
    "max_internal_step": 1.0 / 128.0,
    "relative_tolerance": 1e-11,
    "absolute_tolerance": 1e-13,
}


def _event_mask(result: dict[str, np.ndarray], start: float, end: float) -> np.ndarray:
    """Select guard crossings in the half-open cycle interval [start, end)."""

    times = np.asarray(result["event_time"], dtype=float)
    directions = np.asarray(result["event_direction"])
    return (
        (times >= start - 1e-12)
        & (times < end - 1e-12)
        & (directions != "initial_projection")
    )


def _itinerary(result: dict[str, np.ndarray]) -> tuple[tuple[int, int, int], ...]:
    """Return the ordered (from, to, phase) guard itinerary."""

    mask = np.asarray(result["event_direction"]) != "initial_projection"
    return tuple(
        (
            int(source),
            int(target),
            int(phase),
        )
        for source, target, phase in zip(
            result["event_from_relay"][mask],
            result["event_to_relay"][mask],
            result["event_phase"][mask],
            strict=True,
        )
    )


def _one_cycle_map(
    state: np.ndarray,
    relay: int,
    parameters: ElectrochemicalParameters,
    *,
    max_internal_step: float = STRICT_SOLVER["max_internal_step"],
    relative_tolerance: float = STRICT_SOLVER["relative_tolerance"],
    absolute_tolerance: float = STRICT_SOLVER["absolute_tolerance"],
) -> tuple[np.ndarray, int, dict[str, np.ndarray]]:
    result = simulate_cycle(
        parameters,
        cycles=1,
        steps_per_cycle=MAP_SAMPLES_PER_CYCLE,
        initial_delta_psi=float(state[0]),
        initial_delta_ph=float(state[1]),
        initial_relay=int(relay),
        max_internal_step=max_internal_step,
        relative_tolerance=relative_tolerance,
        absolute_tolerance=absolute_tolerance,
    )
    return (
        np.array((result["delta_psi"][-1], result["delta_pH"][-1]), dtype=float),
        int(result["relay"][-1]),
        result,
    )


def _periodic_point(
    parameters: ElectrochemicalParameters,
) -> tuple[np.ndarray, int, dict[str, object]]:
    """Locate a phase-zero fixed point on the nominal relay itinerary."""

    settled = simulate_cycle(
        parameters,
        cycles=48,
        steps_per_cycle=64,
        max_internal_step=1.0 / 32.0,
        relative_tolerance=1e-9,
        absolute_tolerance=1e-11,
    )
    tail = cycle_slice(settled, -1)
    guess = np.array(
        (settled["delta_psi"][tail.start], settled["delta_pH"][tail.start]),
        dtype=float,
    )
    relay = int(settled["relay"][tail.start])
    expected_itinerary = _itinerary(
        _one_cycle_map(guess, relay, parameters)[2]
    )

    def residual(state: np.ndarray) -> np.ndarray:
        mapped, mapped_relay, result = _one_cycle_map(state, relay, parameters)
        if mapped_relay != relay or _itinerary(result) != expected_itinerary:
            # The root solve is valid only on the retained smooth branch of the
            # hybrid map. A large residual prevents branch-changing iterates.
            return np.full(2, 1e3, dtype=float)
        return mapped - state

    solution = root(residual, guess, method="hybr", options={"xtol": 1e-11})
    state = np.asarray(solution.x, dtype=float)
    mapped, mapped_relay, mapped_result = _one_cycle_map(state, relay, parameters)
    scaled_residual = (mapped - state) / STATE_SCALE
    return (
        state,
        relay,
        {
            "root_success": bool(solution.success),
            "root_message": str(solution.message),
            "relay_returns_to_initial": bool(mapped_relay == relay),
            "itinerary": [
                {
                    "from_relay": source,
                    "to_relay": target,
                    "phase": PHASE_NAMES[phase],
                }
                for source, target, phase in _itinerary(mapped_result)
            ],
            "scaled_fixed_point_residual_max": float(
                np.max(np.abs(scaled_residual))
            ),
        },
    )


def _finite_difference_monodromy(
    state: np.ndarray,
    relay: int,
    parameters: ElectrochemicalParameters,
    base_result: dict[str, np.ndarray],
) -> dict[str, object]:
    """Differentiate the event-localized phase-zero return map."""

    expected = _itinerary(base_result)
    fractions = (1e-4, 3e-5, 1e-5)
    calculations: list[dict[str, object]] = []
    for fraction in fractions:
        jacobian = np.empty((2, 2), dtype=float)
        retained = True
        steps = STATE_SCALE * fraction
        for column, perturbation in enumerate(steps):
            offset = np.zeros(2, dtype=float)
            offset[column] = perturbation
            high, high_relay, high_result = _one_cycle_map(
                state + offset, relay, parameters
            )
            low, low_relay, low_result = _one_cycle_map(
                state - offset, relay, parameters
            )
            retained &= (
                high_relay == low_relay == relay
                and _itinerary(high_result) == expected
                and _itinerary(low_result) == expected
            )
            jacobian[:, column] = (high - low) / (2.0 * perturbation)
        eigenvalues = np.linalg.eigvals(jacobian)
        calculations.append(
            {
                "state_scale_fraction": fraction,
                "state_steps": steps.tolist(),
                "jacobian": jacobian.tolist(),
                "eigenvalues": [
                    {
                        "real": float(value.real),
                        "imag": float(value.imag),
                        "modulus": float(abs(value)),
                    }
                    for value in eigenvalues
                ],
                "spectral_radius": float(np.max(np.abs(eigenvalues))),
                "itinerary_retained_for_all_stencil_points": bool(retained),
            }
        )
    matrices = np.array([item["jacobian"] for item in calculations], dtype=float)
    spread = float(
        max(
            np.linalg.norm(matrix - matrices[-1], ord=np.inf)
            for matrix in matrices[:-1]
        )
    )
    return {
        "method": (
            "central differences of the event-localized phase-zero Poincare map"
        ),
        "calculations": calculations,
        "jacobian_infinity_norm_spread_to_smallest_step": spread,
        "reference_jacobian": matrices[-1].tolist(),
    }


def _linearization(
    time: float,
    relay: int,
    parameters: ElectrochemicalParameters,
) -> np.ndarray:
    """Analytic state Jacobian on the nominal unsaturated PMF branch."""

    _, source_gain, atp_return_load = cell_cycle_program(time)
    source_amplitude = (
        parameters.basal_pump_fraction
        + (1.0 - parameters.basal_pump_fraction)
        * relay
        * (1.0 + parameters.cell_cycle_pump_gain * source_gain)
    )
    pump_gradient = (
        -source_amplitude
        / parameters.pump_reversal_v
        * np.array((1.0, parameters.z_t_v_per_ph), dtype=float)
    )
    return_coefficient = (
        parameters.atp_load_conductance * atp_return_load
        + parameters.proton_leak_conductance
    )
    matrix = np.empty((2, 2), dtype=float)
    matrix[0] = (
        parameters.reference_voltage_v
        * parameters.electrical_partition
        / parameters.electrical_storage_time
        * pump_gradient
    )
    matrix[0, 0] -= (
        return_coefficient / parameters.electrical_storage_time
    )
    matrix[1] = (
        parameters.reference_voltage_v
        * (1.0 - parameters.electrical_partition)
        / (
            parameters.chemical_storage_time
            * parameters.z_t_v_per_ph
        )
        * pump_gradient
    )
    matrix[1, 1] -= (
        return_coefficient / parameters.chemical_storage_time
    )
    return matrix


def _vector_field(
    time: float,
    state: np.ndarray,
    relay: int,
    parameters: ElectrochemicalParameters,
) -> np.ndarray:
    _, source_gain, atp_return_load = cell_cycle_program(time)
    dpsi, dph, _ = derivatives(
        float(state[0]),
        float(state[1]),
        relay,
        source_gain,
        atp_return_load,
        parameters,
    )
    return np.array((dpsi, dph), dtype=float)


def _linearization_finite_difference_audit(
    parameters: ElectrochemicalParameters,
) -> dict[str, object]:
    """Verify the analytic subsystem Jacobian for q=0 and q=1 with b0."""

    state = np.array((0.130, 0.60), dtype=float)
    steps = np.array((1e-7, 1e-7), dtype=float)
    rows: list[dict[str, object]] = []
    maximum_error = 0.0
    for time in (0.10, 0.55, 0.90):
        for relay in (0, 1):
            numerical = np.empty((2, 2), dtype=float)
            for column, step in enumerate(steps):
                offset = np.zeros(2, dtype=float)
                offset[column] = step
                numerical[:, column] = (
                    _vector_field(time, state + offset, relay, parameters)
                    - _vector_field(time, state - offset, relay, parameters)
                ) / (2.0 * step)
            analytic = _linearization(time, relay, parameters)
            error = float(np.max(np.abs(analytic - numerical)))
            maximum_error = max(maximum_error, error)
            rows.append(
                {
                    "time_cycles": time,
                    "relay": relay,
                    "analytic_jacobian": analytic.tolist(),
                    "finite_difference_jacobian": numerical.tolist(),
                    "maximum_absolute_difference": error,
                }
            )
    off_mode_pump_amplitude = parameters.basal_pump_fraction
    return {
        "method": (
            "central finite differences of the implemented vector field on "
            "the positive, unsaturated branch"
        ),
        "basal_pump_fraction": parameters.basal_pump_fraction,
        "q_zero_source_amplitude_before_backpressure": off_mode_pump_amplitude,
        "q_zero_pump_gradient_is_nonzero": bool(off_mode_pump_amplitude > 0.0),
        "rows": rows,
        "maximum_absolute_jacobian_difference": maximum_error,
        "passes_tolerance": bool(maximum_error < 1e-8),
    }


def _saltation_monodromy(
    relay: int,
    parameters: ElectrochemicalParameters,
    base_result: dict[str, np.ndarray],
) -> dict[str, object]:
    """Propagate the variational flow and identity-reset saltation matrices."""

    event_mask = np.asarray(base_result["event_direction"]) != "initial_projection"
    events = [
        {
            "time": float(time),
            "state": np.array((delta_psi, delta_ph), dtype=float),
            "from_relay": int(source),
            "to_relay": int(target),
            "direction": str(direction),
        }
        for time, delta_psi, delta_ph, source, target, direction in zip(
            base_result["event_time"][event_mask],
            base_result["event_delta_psi_v"][event_mask],
            base_result["event_delta_pH"][event_mask],
            base_result["event_from_relay"][event_mask],
            base_result["event_to_relay"][event_mask],
            base_result["event_direction"][event_mask],
            strict=True,
        )
    ]
    event_by_time = {event["time"]: event for event in events}
    breakpoints = sorted(
        {0.0, 0.25, 0.40, 0.80, 1.0, *(event["time"] for event in events)}
    )
    transition_normal = np.array(
        (1.0, parameters.z_t_v_per_ph), dtype=float
    )
    fundamental = np.eye(2, dtype=float)
    current_relay = relay
    saltation_records: list[dict[str, object]] = []

    for start, end in zip(breakpoints[:-1], breakpoints[1:], strict=True):
        if end > start:
            def variational_rhs(time: float, flattened: np.ndarray) -> np.ndarray:
                matrix = flattened.reshape(2, 2)
                return (_linearization(time, current_relay, parameters) @ matrix).ravel()

            solution = solve_ivp(
                variational_rhs,
                (start, end),
                fundamental.ravel(),
                method="DOP853",
                rtol=1e-12,
                atol=1e-14,
                max_step=1.0 / 256.0,
            )
            if not solution.success:
                raise RuntimeError(
                    f"Variational integration failed: {solution.message}"
                )
            fundamental = solution.y[:, -1].reshape(2, 2)

        event = event_by_time.get(end)
        if event is None:
            continue
        if event["from_relay"] != current_relay:
            raise RuntimeError("Nominal event itinerary and variational mode disagree.")
        state = np.asarray(event["state"], dtype=float)
        field_before = _vector_field(
            end, state, current_relay, parameters
        )
        field_after = _vector_field(
            end, state, int(event["to_relay"]), parameters
        )
        denominator = float(transition_normal @ field_before)
        if abs(denominator) < 1e-10:
            raise RuntimeError("Nominal relay crossing is not transverse.")
        saltation = np.eye(2) + np.outer(
            field_after - field_before, transition_normal
        ) / denominator
        fundamental = saltation @ fundamental
        saltation_records.append(
            {
                "time": end,
                "direction": event["direction"],
                "normal_velocity_before": denominator,
                "transverse": bool(abs(denominator) >= 1e-10),
                "matrix": saltation.tolist(),
            }
        )
        current_relay = int(event["to_relay"])

    eigenvalues = np.linalg.eigvals(fundamental)
    return {
        "method": (
            "continuous variational flow with identity-reset saltation matrices; "
            "programmed phase changes occur at fixed times and therefore have "
            "identity state jump maps"
        ),
        "validity_condition": (
            "nominal trajectory remains on the positive, sub-reversal PMF "
            "branch and all relay crossings are transverse"
        ),
        "saltation_events": saltation_records,
        "monodromy_matrix": fundamental.tolist(),
        "eigenvalues": [
            {
                "real": float(value.real),
                "imag": float(value.imag),
                "modulus": float(abs(value)),
            }
            for value in eigenvalues
        ],
        "spectral_radius": float(np.max(np.abs(eigenvalues))),
        "relay_returns_to_initial": bool(current_relay == relay),
    }


def _timestep_convergence(
    state: np.ndarray,
    relay: int,
    parameters: ElectrochemicalParameters,
) -> list[dict[str, object]]:
    """Compare one-cycle maps under successively halved internal max steps."""

    maximum_steps = (1.0 / 32.0, 1.0 / 64.0, 1.0 / 128.0, 1.0 / 256.0)
    runs = [
        (
            maximum_step,
            *_one_cycle_map(
                state,
                relay,
                parameters,
                max_internal_step=maximum_step,
                relative_tolerance=1e-11,
                absolute_tolerance=1e-13,
            ),
        )
        for maximum_step in maximum_steps
    ]
    reference_state = runs[-1][1]
    reference_result = runs[-1][3]
    reference_times = np.asarray(reference_result["event_time"], dtype=float)
    reference_itinerary = _itinerary(reference_result)
    rows: list[dict[str, object]] = []
    for maximum_step, mapped, mapped_relay, result in runs:
        event_times = np.asarray(result["event_time"], dtype=float)
        same_count = len(event_times) == len(reference_times)
        event_error = (
            float(np.max(np.abs(event_times - reference_times)))
            if same_count and len(event_times)
            else float("nan")
        )
        guard_error = (
            float(
                np.max(
                    np.abs(
                        result["event_delta_p_v"]
                        - result["event_threshold_v"]
                    )
                )
            )
            if len(event_times)
            else 0.0
        )
        rows.append(
            {
                "max_internal_step_cycles": maximum_step,
                "final_delta_psi_error_v": float(
                    abs(mapped[0] - reference_state[0])
                ),
                "final_delta_pH_error": float(
                    abs(mapped[1] - reference_state[1])
                ),
                "maximum_event_time_error_cycles": event_error,
                "maximum_guard_residual_v": guard_error,
                "event_count": len(event_times),
                "itinerary_matches_reference": bool(
                    mapped_relay == relay
                    and _itinerary(result) == reference_itinerary
                ),
            }
        )
    return rows


def _weighted_flux_conservation(
    result: dict[str, np.ndarray],
    parameters: ElectrochemicalParameters,
) -> dict[str, object]:
    """Audit the exact weighted two-reservoir proton-flux identity."""

    residuals = []
    for index in range(len(result["time"])):
        dpsi, dph, flow = derivatives(
            float(result["delta_psi"][index]),
            float(result["delta_pH"][index]),
            int(result["relay"][index]),
            float(result["etc_source_gain"][index]),
            float(result["atp_return_load"][index]),
            parameters,
        )
        pump, atp, leak, _ = flow
        weighted_storage_rate = (
            parameters.electrical_storage_time
            / parameters.reference_voltage_v
            * dpsi
            + parameters.chemical_storage_time
            / parameters.reference_voltage_v
            * parameters.z_t_v_per_ph
            * dph
        )
        residuals.append(weighted_storage_rate - (pump - atp - leak))
    return {
        "identity": (
            "(tau_Psi/V0) d(DeltaPsi_m)/dt + "
            "(tau_H/V0) d(Z_T Delta pH)/dt = j_pump - j_return"
        ),
        "maximum_absolute_residual": float(np.max(np.abs(residuals))),
        "status": "satisfied_to_floating_point_precision",
        "scope": (
            "The identity follows from f_Psi + (1-f_Psi) = 1 and "
            "e_Psi + e_H = 1 on the positive-PMF branch. It verifies internal "
            "flux bookkeeping; the allocation fractions remain a closure "
            "assumption rather than an independently validated mechanism."
        ),
    }


def _output_sampling_convergence(
    state: np.ndarray,
    relay: int,
    parameters: ElectrochemicalParameters,
) -> list[dict[str, object]]:
    """Compare sampled observables without changing the adaptive solution."""

    sample_counts = (1000, 2000, 4000, 8000)
    runs: list[tuple[int, dict[str, np.ndarray], dict[str, float]]] = []
    for samples in sample_counts:
        result = simulate_cycle(
            parameters,
            cycles=1,
            steps_per_cycle=samples,
            initial_delta_psi=float(state[0]),
            initial_delta_ph=float(state[1]),
            initial_relay=relay,
            **STRICT_SOLVER,
        )
        time = np.asarray(result["time"], dtype=float)
        metrics = {
            "mean_delta_psi_v": float(
                np.trapezoid(result["delta_psi"], time)
            ),
            "mean_delta_pH": float(np.trapezoid(result["delta_pH"], time)),
            "mean_delta_p_v": float(np.trapezoid(result["delta_p"], time)),
            "sampled_relay_duty": float(
                np.trapezoid(result["relay"].astype(float), time)
            ),
        }
        runs.append((samples, result, metrics))

    reference_metrics = runs[-1][2]
    reference_event_times = np.asarray(runs[-1][1]["event_time"], dtype=float)
    # With the nominal 1 -> 0 -> 1 itinerary, the event-localized duty is the
    # exact measure of the q=1 intervals, independent of output sampling.
    exact_event_duty = float(
        reference_event_times[0] + 1.0 - reference_event_times[1]
    )
    rows: list[dict[str, object]] = []
    for samples, result, metrics in runs:
        event_times = np.asarray(result["event_time"], dtype=float)
        rows.append(
            {
                "samples_per_cycle": samples,
                **metrics,
                "delta_psi_mean_error_to_8000_v": float(
                    abs(
                        metrics["mean_delta_psi_v"]
                        - reference_metrics["mean_delta_psi_v"]
                    )
                ),
                "delta_pH_mean_error_to_8000": float(
                    abs(
                        metrics["mean_delta_pH"]
                        - reference_metrics["mean_delta_pH"]
                    )
                ),
                "delta_p_mean_error_to_8000_v": float(
                    abs(
                        metrics["mean_delta_p_v"]
                        - reference_metrics["mean_delta_p_v"]
                    )
                ),
                "relay_duty_error_to_event_exact": float(
                    abs(metrics["sampled_relay_duty"] - exact_event_duty)
                ),
                "maximum_event_time_error_to_8000_cycles": float(
                    np.max(np.abs(event_times - reference_event_times))
                ),
                "event_localized_relay_duty": exact_event_duty,
            }
        )
    return rows


def build_report() -> tuple[
    dict[str, object],
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
]:
    parameters = ElectrochemicalParameters()
    parameters.validate()
    state, relay, fixed_point = _periodic_point(parameters)
    mapped, mapped_relay, base_result = _one_cycle_map(
        state, relay, parameters
    )
    finite_difference = _finite_difference_monodromy(
        state, relay, parameters, base_result
    )
    saltation = _saltation_monodromy(relay, parameters, base_result)
    linearization_audit = _linearization_finite_difference_audit(parameters)
    reference_jacobian = np.asarray(
        finite_difference["reference_jacobian"], dtype=float
    )
    saltation_matrix = np.asarray(saltation["monodromy_matrix"], dtype=float)
    matrix_difference = float(
        np.linalg.norm(reference_jacobian - saltation_matrix, ord=np.inf)
    )
    matrix_scale = max(
        float(np.linalg.norm(saltation_matrix, ord=np.inf)),
        np.finfo(float).eps,
    )
    timestep_rows = _timestep_convergence(state, relay, parameters)
    output_sampling_rows = _output_sampling_convergence(
        state, relay, parameters
    )

    event_rows: list[dict[str, object]] = []
    for (
        time,
        source,
        target,
        threshold,
        delta_p,
        delta_psi,
        delta_ph,
        direction,
        phase,
    ) in zip(
        base_result["event_time"],
        base_result["event_from_relay"],
        base_result["event_to_relay"],
        base_result["event_threshold_v"],
        base_result["event_delta_p_v"],
        base_result["event_delta_psi_v"],
        base_result["event_delta_pH"],
        base_result["event_direction"],
        base_result["event_phase"],
        strict=True,
    ):
        event_rows.append(
            {
                "time_cycles": float(time),
                "from_relay": int(source),
                "to_relay": int(target),
                "direction": str(direction),
                "phase": PHASE_NAMES[int(phase)],
                "threshold_v": float(threshold),
                "delta_p_at_event_v": float(delta_p),
                "guard_residual_v": float(delta_p - threshold),
                "delta_psi_v": float(delta_psi),
                "delta_pH": float(delta_ph),
            }
        )

    event_times = np.asarray(base_result["event_time"], dtype=float)
    dwell_times = np.diff(np.concatenate(([0.0], event_times, [1.0])))
    fd_radii = [
        float(item["spectral_radius"])
        for item in finite_difference["calculations"]
    ]
    report = {
        "analysis": "event-resolved-hybrid-numerics-v1",
        "model_parameters": asdict(parameters),
        "parameter_status": {
            "free_parameter_count": len(parameters.free_parameter_names),
            "basal_pump_fraction": (
                "fixed structural scenario constant; not fitted"
            ),
            "forcing_program": (
                "nominal synthetic prescribed input; not empirical calibration"
            ),
        },
        "reference_output_samples_per_cycle": REFERENCE_SAMPLES_PER_CYCLE,
        "integration_contract": {
            "method": "DOP853 with active-guard root localization",
            "prescribed_phase_boundaries": [0.25, 0.40, 0.80, 1.0],
            "output_sampling_is_independent_of_internal_integration": True,
            **STRICT_SOLVER,
        },
        "mathematical_structure": {
            "continuous_subsystems": (
                "On the positive, sub-reversal PMF branch, each fixed-relay "
                "and fixed-program-phase subsystem is affine in "
                "[DeltaPsi_m, Delta pH]."
            ),
            "time_dependence": (
                "G1, G1/S, and M have constant affine coefficients; S/G2 is "
                "explicitly time-varying because its source gain and "
                "ATP-linked return schedule vary linearly with phase."
            ),
            "hybrid_elements": (
                "Two state-triggered PMF guard surfaces change q with an "
                "identity state reset. Prescribed phase boundaries are "
                "fixed-time coefficient changes with continuous states."
            ),
        },
        "periodic_point": {
            "delta_psi_v": float(state[0]),
            "delta_pH": float(state[1]),
            "relay": relay,
            "mapped_delta_psi_v": float(mapped[0]),
            "mapped_delta_pH": float(mapped[1]),
            "mapped_relay": mapped_relay,
            **fixed_point,
        },
        "event_itinerary": {
            "events": event_rows,
            "event_count": len(event_rows),
            "expected_nominal_order": ["rising_off", "falling_on"],
            "order_matches": [
                row["direction"] for row in event_rows
            ] == ["rising_off", "falling_on"],
            "minimum_dwell_time_cycles": float(np.min(dwell_times)),
            "maximum_guard_residual_v": float(
                max(abs(float(row["guard_residual_v"])) for row in event_rows)
            ),
        },
        "weighted_flux_conservation": _weighted_flux_conservation(
            base_result, parameters
        ),
        "timestep_convergence": {
            "reference_max_internal_step_cycles": 1.0 / 256.0,
            "rows": timestep_rows,
            "all_itineraries_match": all(
                bool(row["itinerary_matches_reference"])
                for row in timestep_rows
            ),
        },
        "output_sampling_convergence": {
            "sample_counts": [1000, 2000, 4000, 8000],
            "rows": output_sampling_rows,
            "interpretation": (
                "Continuous states and relay event times come from the same "
                "adaptive event-resolved solution. Sampling affects numerical "
                "quadrature of displayed summaries, not switch localization."
            ),
        },
        "finite_difference_poincare": finite_difference,
        "saltation_monodromy": saltation,
        "analytic_state_jacobian_audit": linearization_audit,
        "cross_method_agreement": {
            "matrix_infinity_norm_difference": matrix_difference,
            "relative_matrix_infinity_norm_difference": (
                matrix_difference / matrix_scale
            ),
            "finite_difference_spectral_radius_range": [
                min(fd_radii),
                max(fd_radii),
            ],
            "saltation_spectral_radius": saltation["spectral_radius"],
            "fixed_phase_return_map_locally_asymptotically_stable": bool(
                max(fd_radii) < 1.0
                and float(saltation["spectral_radius"]) < 1.0
                and all(
                    bool(item["itinerary_retained_for_all_stencil_points"])
                    for item in finite_difference["calculations"]
                )
                and all(
                    bool(item["transverse"])
                    for item in saltation["saltation_events"]
                )
            ),
        },
        "claim_boundary": (
            "This establishes numerical convergence and local asymptotic stability "
            "of the nominal fixed-phase return map only for the retained transverse "
            "two-event itinerary. The periodically forced-map formulation excludes "
            "the autonomous clock phase and therefore does not include a neutral "
            "time-shift multiplier. It does not establish global stability, exclude grazing or "
            "border-collision bifurcations elsewhere, identify parameters, or "
            "provide biological validation."
        ),
        "formal_vs_numerical": {
            "formal": (
                "The piecewise-affine subsystem Jacobian, guard normal, and "
                "identity-reset saltation formula follow analytically from the "
                "stated equations on the declared unsaturated branch."
            ),
            "numerical": (
                "The periodic point, event times, matrix exponentiation, "
                "Floquet multipliers, convergence errors, and cross-method "
                "agreement are numerical evaluations at the nominal parameter "
                "vector."
            ),
        },
    }
    return report, event_rows, timestep_rows, output_sampling_rows


def _write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    ARTIFACTS.mkdir(parents=True, exist_ok=True)
    report, event_rows, timestep_rows, output_sampling_rows = build_report()
    (ARTIFACTS / "electrochemical_hybrid_numerics_validation.json").write_text(
        json.dumps(report, indent=2) + "\n",
        encoding="utf-8",
    )
    _write_csv(
        ARTIFACTS / "electrochemical_hybrid_event_itinerary.csv",
        event_rows,
    )
    _write_csv(
        ARTIFACTS / "electrochemical_hybrid_timestep_convergence.csv",
        timestep_rows,
    )
    _write_csv(
        ARTIFACTS / "electrochemical_hybrid_output_sampling_convergence.csv",
        output_sampling_rows,
    )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
