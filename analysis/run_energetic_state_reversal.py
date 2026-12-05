"""Generate validation artifacts for mitochondrial energetic-state reversal."""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.energetic_state_reversal import (  # noqa: E402
    ATP_RETURN_LOAD_MEAN,
    ETC_SOURCE_GAIN_MEAN,
    EnergeticStateReversalParameters,
    rectangular_pulses,
    simulate_slow_state_batch,
    simulate_slow_state_only,
    simulate_state_reversal,
    window_metrics,
)


ARTIFACTS = ROOT / "artifacts"
ARTIFACTS.mkdir(exist_ok=True)


def _write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _protocol_artifacts(
    parameters: EnergeticStateReversalParameters,
) -> tuple[dict[str, object], dict[str, np.ndarray]]:
    restriction = rectangular_pulses((4.0, 7.0, 0.8))
    recovery = rectangular_pulses(
        (15.0, 15.6, 0.5),
        (20.0, 23.0, 1.0),
    )
    result = simulate_state_reversal(
        parameters,
        cycles=30.0,
        steps_per_cycle=1600,
        restriction_input=restriction,
        recovery_input=recovery,
    )
    windows = {
        "phase_responsive_baseline": (1.0, 3.0),
        "phase_restricted_post_input": (12.0, 14.0),
        "phase_restricted_after_short_recovery": (18.0, 20.0),
        "phase_responsive_after_long_recovery": (27.0, 29.0),
    }
    metrics = {
        name: window_metrics(result, start, end)
        for name, (start, end) in windows.items()
    }

    stride = 8
    rows: list[dict[str, object]] = []
    for index in range(0, len(result["time"]), stride):
        rows.append(
            {
                "time_cycles": float(result["time"][index]),
                "restriction_input": float(
                    result["restriction_input"][index]
                ),
                "recovery_input": float(result["recovery_input"][index]),
                "slow_state_z": float(result["slow_state"][index]),
                "cycle_modulation_mu": float(
                    result["cycle_modulation"][index]
                ),
                "delta_psi_mV": float(1000 * result["delta_psi"][index]),
                "delta_pH": float(result["delta_pH"][index]),
                "chemical_voltage_mV": float(
                    1000 * result["chemical_voltage"][index]
                ),
                "delta_p_mV": float(1000 * result["delta_p"][index]),
                "relay_q": int(result["relay"][index]),
                "effective_engagement": float(result["engagement"][index]),
            }
        )
    _write_csv(
        ARTIFACTS / "energetic_state_reversal_protocol.csv",
        list(rows[0]),
        rows,
    )

    loop_rows: list[dict[str, object]] = []
    loop_windows = {
        "plastic": (2.0, 3.0),
        "locked": (13.0, 14.0),
        "reversed": (28.0, 29.0),
    }
    for state, (start, end) in loop_windows.items():
        indices = np.flatnonzero(
            (result["time"] >= start) & (result["time"] <= end)
        )[::4]
        for index in indices:
            loop_rows.append(
                {
                    "state": state,
                    "phase_coordinate": float(result["time"][index] % 1.0),
                    "delta_psi_mV": float(1000 * result["delta_psi"][index]),
                    "chemical_voltage_mV": float(
                        1000 * result["chemical_voltage"][index]
                    ),
                    "delta_p_mV": float(1000 * result["delta_p"][index]),
                    "slow_state_z": float(result["slow_state"][index]),
                }
            )
    _write_csv(
        ARTIFACTS / "energetic_state_reversal_state_loops.csv",
        list(loop_rows[0]),
        loop_rows,
    )
    return {
        "protocol": {
            "restriction_pulse": {
                "start_cycle": 4.0,
                "end_cycle": 7.0,
                "amplitude": 0.8,
            },
            "short_recovery_pulse": {
                "start_cycle": 15.0,
                "end_cycle": 15.6,
                "amplitude": 0.5,
            },
            "long_recovery_pulse": {
                "start_cycle": 20.0,
                "end_cycle": 23.0,
                "amplitude": 1.0,
            },
        },
        "window_metrics": metrics,
        "final_slow_state": float(result["slow_state"][-1]),
    }, result


def _dose_duration_artifact(
    parameters: EnergeticStateReversalParameters,
) -> dict[str, object]:
    amplitudes = np.linspace(0.20, 1.20, 26)
    durations = np.linspace(0.25, 4.00, 31)
    rows: list[dict[str, object]] = []
    reversed_count = 0
    for duration in durations:
        final_states = simulate_slow_state_batch(
            initial_slow_state=1.0,
            pulse_amplitudes=amplitudes,
            pulse_duration=float(duration),
            direction="recovery",
            washout_duration=8.0,
            parameters=parameters,
        )
        for amplitude, final_slow_state in zip(amplitudes, final_states):
            reversed_state = bool(final_slow_state < parameters.separatrix)
            reversed_count += int(reversed_state)
            rows.append(
                {
                    "pulse_amplitude": float(amplitude),
                    "pulse_duration_cycles": float(duration),
                    "normalised_exposure": float(amplitude * duration),
                    "final_slow_state_after_input_free_recovery": float(
                        final_slow_state
                    ),
                    "persistent_reversal": reversed_state,
                }
            )
    _write_csv(
        ARTIFACTS / "energetic_state_reversal_dose_duration.csv",
        list(rows[0]),
        rows,
    )
    return {
        "amplitude_range": [float(amplitudes.min()), float(amplitudes.max())],
        "duration_range_cycles": [float(durations.min()), float(durations.max())],
        "grid_points": len(rows),
        "persistent_reversal_points": reversed_count,
        "classification": (
            "final z below the zero-input basin boundary after eight cycles "
            "with both inputs set to zero"
        ),
    }


def _relax_slow_state(
    initial: float,
    bias: float,
    parameters: EnergeticStateReversalParameters,
    *,
    duration: float = 8.0,
) -> float:
    return simulate_slow_state_only(
        initial_slow_state=float(initial),
        pulse_amplitude=abs(float(bias)),
        pulse_duration=float(duration),
        direction="restriction" if bias >= 0.0 else "recovery",
        washout_duration=0.0,
        parameters=parameters,
    )


def _hysteresis_artifact(
    parameters: EnergeticStateReversalParameters,
) -> dict[str, object]:
    biases = np.linspace(-0.80, 0.80, 81)
    rows: list[dict[str, object]] = []
    slow_state = 0.0
    for bias in biases:
        slow_state = _relax_slow_state(slow_state, float(bias), parameters)
        rows.append(
            {
                "sweep": "toward_restriction",
                "net_state_bias": float(bias),
                "slow_state_z": slow_state,
            }
        )
    forward_final = slow_state
    for bias in biases[::-1]:
        slow_state = _relax_slow_state(slow_state, float(bias), parameters)
        rows.append(
            {
                "sweep": "toward_recovery",
                "net_state_bias": float(bias),
                "slow_state_z": slow_state,
            }
        )
    _write_csv(
        ARTIFACTS / "energetic_state_reversal_hysteresis.csv",
        list(rows[0]),
        rows,
    )
    forward_jump = next(
        (
            row["net_state_bias"]
            for row in rows
            if row["sweep"] == "toward_restriction"
            and row["slow_state_z"] > parameters.separatrix
        ),
        None,
    )
    reverse_jump = next(
        (
            row["net_state_bias"]
            for row in rows
            if row["sweep"] == "toward_recovery"
            and row["slow_state_z"] < parameters.separatrix
        ),
        None,
    )
    return {
        "bias_range": [float(biases.min()), float(biases.max())],
        "relaxation_cycles_per_bias": 8.0,
        "forward_jump_bias": forward_jump,
        "reverse_jump_bias": reverse_jump,
        "forward_final_slow_state": forward_final,
        "reverse_final_slow_state": slow_state,
    }


def _equation_specification(
    parameters: EnergeticStateReversalParameters,
    protocol_result: dict[str, np.ndarray],
) -> dict[str, object]:
    crossing_mask = protocol_result["event_direction"] != "initial_projection"
    crossing_residuals = protocol_result["event_guard_residual_v"][crossing_mask]
    max_guard_residual_v = (
        float(np.max(crossing_residuals)) if crossing_residuals.size else 0.0
    )
    u_crit_restriction = float(
        parameters.landscape_strength * (parameters.separatrix**2) / 4.0
    )
    u_crit_recovery = float(
        parameters.landscape_strength * ((1.0 - parameters.separatrix) ** 2) / 4.0
    )
    return {
        "slow_state_ode": (
            "tau_z * dz/dt = lambda_z * z * (1 - z) * (z - theta) "
            "+ u_res(t) * (1 - z) - u_rec(t) * z"
        ),
        "slow_state_ode_latex": (
            r"\tau_z \dot{z} = 4 z(1 - z)(z - \theta) "
            r"+ u_{\mathrm{res}}(t)(1 - z) - u_{\mathrm{rec}}(t) z"
        ),
        "slow_state_parameters": {
            "tau_z_cycles": float(parameters.commitment_time),
            "theta": float(parameters.separatrix),
            "landscape_strength_lambda_z": float(parameters.landscape_strength),
        },
        "domain_invariance": (
            "z in [0, 1] is strictly positively invariant for all u_res >= 0, "
            "u_rec >= 0 because dz/dt|_{z=0} = u_res / tau_z >= 0 and "
            "dz/dt|_{z=1} = -u_rec / tau_z <= 0."
        ),
        "quasistatic_saddle_node": {
            "u_crit": u_crit_restriction,
            "u_crit_restriction": u_crit_restriction,
            "u_crit_recovery": u_crit_recovery,
            "z_saddle_node_restriction": float(0.5 * parameters.separatrix),
            "z_saddle_node_recovery": float(0.5 * (1.0 + parameters.separatrix)),
        },
        "coupling_equations": {
            "cycle_modulation": "mu(z) = 1 - z",
            "source_gain_effective": (
                f"s_c_eff(t, z) = {ETC_SOURCE_GAIN_MEAN:.3f} "
                f"+ (1 - z) * (s_c(t) - {ETC_SOURCE_GAIN_MEAN:.3f})"
            ),
            "atp_return_load_effective": (
                f"D_c_eff(t, z) = {ATP_RETURN_LOAD_MEAN:.3f} "
                f"+ (1 - z) * (D_c(t) - {ATP_RETURN_LOAD_MEAN:.3f})"
            ),
            "effective_engagement": "q_eff(q, z) = (1 - z) * q + z * q_steady",
            "pmf_setpoint_v": "Delta_p_star = 0.5 * (p_on + p_off)",
            "steady_engagement": (
                "q_steady = ([(g_ATP * D_c_bar + g_L) * (Delta_p_star / V_0)] "
                "/ (1 - Delta_p_star / Delta_p_rev) - b_0) "
                "/ ((1 - b_0) * (1 + k_c * s_c_bar))"
            ),
            "coupling_mechanism_note": (
                "The slow state z attenuates cell-cycle phase modulation (mu = 1 - z) "
                "and blends the binary relay q into the derived continuous steady "
                "engagement q_steady; it does not attenuate maximal ETC source capacity."
            ),
        },
        "numerical_solver": {
            "method": "scipy.integrate.solve_ivp(method='DOP853')",
            "event_handling": (
                "exact directed terminal guard events (delta_p = p_on falling "
                "when q = 0; delta_p = p_off rising when q = 1) with exact segment "
                "splitting at cell-cycle boundaries (0.25, 0.40, 0.80, 1.0) and "
                "external rectangular pulse start/end breakpoints"
            ),
            "relative_tolerance": 1e-10,
            "absolute_tolerance": 1e-12,
            "max_internal_step": 1.0 / 64.0,
            "protocol_relay_event_count": int(crossing_residuals.size),
            "max_guard_residual_v": max_guard_residual_v,
            "max_guard_residual_mV": 1000.0 * max_guard_residual_v,
        },
    }


def main() -> None:
    parameters = EnergeticStateReversalParameters()
    parameters.validate()
    protocol, protocol_result = _protocol_artifacts(parameters)
    dose_duration = _dose_duration_artifact(parameters)
    hysteresis = _hysteresis_artifact(parameters)
    equation_spec = _equation_specification(parameters, protocol_result)
    report = {
        "model": "mitochondrial-energetic-state-reversal-v0.1",
        "status": "prospective-bioenergetic-persistence-hypothesis",
        "fast_plant": "minimal-electrochemical-hysteresis-v0.2",
        "state_definition": {
            "z": (
                "latent slow coordinate; 0 phase-responsive attractor, "
                "1 phase-restricted attractor"
            ),
            "cycle_modulation": "mu = 1-z; attenuation factor for phase schedules",
            "claim_boundary": (
                "z quantifies modeled attenuation of phase-resolved "
                "bioenergetic variation and is neither a measured biomarker "
                "nor a cell-identity variable"
            ),
        },
        "equation_specification": equation_spec,
        "free_parameter_count": len(parameters.free_parameter_names),
        "free_parameter_names": list(parameters.free_parameter_names),
        "new_free_parameter_count": 1,
        "new_free_parameter": "commitment_time",
        "slow_parameters": {
            "commitment_time_cycles": parameters.commitment_time,
            "fixed_separatrix": parameters.separatrix,
            "fixed_landscape_strength": parameters.landscape_strength,
        },
        "derived_coupling": {
            "pmf_setpoint_mV": 1000 * parameters.pmf_setpoint_v,
            "steady_pump_engagement": parameters.steady_engagement,
            "description": (
                "No new setpoint parameter: the anchor is the midpoint of the "
                "existing relay thresholds, and the continuous relay-equivalent "
                "value balances mean proton return at that PMF anchor."
            ),
        },
        **protocol,
        "dose_duration": dose_duration,
        "quasistatic_hysteresis": hysteresis,
        "falsification_boundary": (
            "The bioenergetic-persistence hypothesis is not supported if matched "
            "post-withdrawal conditions show convergent phase-resolved trajectories. "
            "Any biological interpretation beyond bioenergetic persistence requires "
            "concordant independent molecular and functional measurements."
        ),
    }
    path = ARTIFACTS / "energetic_state_reversal_validation.json"
    path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
