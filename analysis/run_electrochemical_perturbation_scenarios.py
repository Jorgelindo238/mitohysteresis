"""Generate periodicity-verified summaries for the five perturbation scenarios.

The calculation uses the active event-resolved two-state model.  For each
perturbation, the trailing trajectory is tested for genuine Poincaré endpoint
closure across candidate integer periods k in {1, 2, 3, 4} (matching continuous
states DeltaPsi_m, Delta pH, Delta p, and discrete relay state q with even
switch count).  All cycle-averaged quantities are computed over the full
detected periodic orbit using trapezoidal quadrature, and relay duty is
integrated exactly from root-localized switching times.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.electrochemical_hysteresis import (  # noqa: E402
    ElectrochemicalParameters,
    simulate_cycle,
)

ARTIFACTS = ROOT / "artifacts"
CYCLES = 32
SAMPLES_PER_CYCLE = 1200
CANDIDATE_PERIODS = (1, 2, 3, 4)
CLOSURE_DELTA_P_MV_TOL = 0.05
CLOSURE_DELTA_PSI_MV_TOL = 0.05
CLOSURE_DELTA_PH_TOL = 0.002

SCENARIOS = {
    "nominal": {},
    "proton_leak_1.8x": {"leak_scale": 1.8},
    "atp_linked_return_1.3x": {"demand_scale": 1.3},
    "etc_source_0.6x": {"pump_scale": 0.6},
    "etc_source_0.3x": {"pump_scale": 0.3},
}


def _event_localized_duty(
    result: dict[str, np.ndarray],
    start: float,
    duration: float,
    initial_relay: int,
) -> float:
    """Integrate the binary relay exactly between events over ``[start, start + duration]``."""

    end = start + duration
    mask = (
        (result["event_time"] >= start - 1e-12)
        & (result["event_time"] < end - 1e-12)
        & (result["event_direction"] != "initial_projection")
    )
    events = sorted(
        zip(
            result["event_time"][mask],
            result["event_to_relay"][mask],
            strict=True,
        )
    )
    relay = int(initial_relay)
    previous = start
    on_time = 0.0
    for event_time, next_relay in events:
        event_time = float(event_time)
        on_time += relay * (event_time - previous)
        relay = int(next_relay)
        previous = event_time
    on_time += relay * (end - previous)
    return float(on_time / duration)


def detect_periodic_orbit(
    result: dict[str, np.ndarray],
    *,
    candidate_periods: tuple[int, ...] = CANDIDATE_PERIODS,
    closure_delta_p_mv_tol: float = CLOSURE_DELTA_P_MV_TOL,
    closure_delta_psi_mv_tol: float = CLOSURE_DELTA_PSI_MV_TOL,
    closure_delta_ph_tol: float = CLOSURE_DELTA_PH_TOL,
) -> dict[str, object]:
    """Detect the smallest integer period k in ``candidate_periods`` that closes."""

    time = np.asarray(result["time"], dtype=float)
    total_cycles = int(round(float(time[-1] - time[0])))
    steps_per_cycle = (len(time) - 1) // total_cycles
    end_idx = len(time) - 1
    end_time = float(time[end_idx])
    end_relay = int(result["relay"][end_idx])

    fallback: dict[str, object] | None = None
    for period in candidate_periods:
        if period > total_cycles:
            continue
        start_idx = end_idx - period * steps_per_cycle
        start_time = float(time[start_idx])
        start_relay = int(result["relay"][start_idx])
        closure_delta_p_mv = 1000.0 * float(
            abs(result["delta_p"][end_idx] - result["delta_p"][start_idx])
        )
        closure_delta_psi_mv = 1000.0 * float(
            abs(result["delta_psi"][end_idx] - result["delta_psi"][start_idx])
        )
        closure_delta_ph = float(
            abs(result["delta_pH"][end_idx] - result["delta_pH"][start_idx])
        )
        event_mask = (
            (result["event_time"] >= start_time - 1e-12)
            & (result["event_time"] < end_time - 1e-12)
            & (result["event_direction"] != "initial_projection")
        )
        switches = int(np.count_nonzero(event_mask))
        closed = (
            start_relay == end_relay
            and (switches % 2 == 0)
            and closure_delta_p_mv <= closure_delta_p_mv_tol
            and closure_delta_psi_mv <= closure_delta_psi_mv_tol
            and closure_delta_ph <= closure_delta_ph_tol
        )
        info: dict[str, object] = {
            "detected_period_cycles": int(period) if closed else None,
            "periodic_orbit_closed": bool(closed),
            "window_cycles": int(period),
            "start_idx": int(start_idx),
            "end_idx": int(end_idx),
            "switches_per_period": switches,
            "closure_delta_p_mV": closure_delta_p_mv,
            "closure_delta_psi_mV": closure_delta_psi_mv,
            "closure_delta_pH": closure_delta_ph,
        }
        if fallback is None:
            fallback = info
        if closed:
            return info

    assert fallback is not None
    return fallback


def summarize_scenario(
    scenario: str,
    scales: dict[str, float],
    parameters: ElectrochemicalParameters,
    *,
    cycles: int = CYCLES,
    samples_per_cycle: int = SAMPLES_PER_CYCLE,
) -> dict[str, object]:
    """Simulate and summarize a single perturbation scenario over its periodic orbit."""

    result = simulate_cycle(
        parameters,
        cycles=cycles,
        steps_per_cycle=samples_per_cycle,
        max_internal_step=1.0 / 64.0,
        relative_tolerance=1e-10,
        absolute_tolerance=1e-12,
        **scales,
    )
    orbit_info = detect_periodic_orbit(result)
    start_idx = int(orbit_info["start_idx"])
    end_idx = int(orbit_info["end_idx"])
    orbit = slice(start_idx, end_idx + 1)
    t = result["time"][orbit]
    duration = float(t[-1] - t[0])
    start_time = float(t[0])
    switches_per_period = int(orbit_info["switches_per_period"])
    window_cycles = int(orbit_info["window_cycles"])

    duty_fraction = _event_localized_duty(
        result, start_time, duration, int(result["relay"][start_idx])
    )
    mean_delta_p_mv = 1000.0 * float(
        np.trapezoid(result["delta_p"][orbit], t) / duration
    )
    min_delta_p_mv = 1000.0 * float(np.min(result["delta_p"][orbit]))
    max_delta_p_mv = 1000.0 * float(np.max(result["delta_p"][orbit]))
    mean_pump_flux = float(
        np.trapezoid(result["pump_flux_equivalent"][orbit], t) / duration
    )
    return_flux = (
        result["atp_return_flux_equivalent"][orbit]
        + result["leak_flux_equivalent"][orbit]
    )
    mean_return_flux = float(np.trapezoid(return_flux, t) / duration)
    flux_balance_residual = float(mean_pump_flux - mean_return_flux)

    return {
        "scenario": scenario,
        "pump_scale": float(scales.get("pump_scale", 1.0)),
        "leak_scale": float(scales.get("leak_scale", 1.0)),
        "demand_scale": float(scales.get("demand_scale", 1.0)),
        "detected_period_cycles": orbit_info["detected_period_cycles"],
        "periodic_orbit_closed": bool(orbit_info["periodic_orbit_closed"]),
        "switches_per_period": switches_per_period,
        "switches_per_cycle": float(switches_per_period / window_cycles),
        "duty_fraction": duty_fraction,
        "relay_on_fraction": duty_fraction,
        "mean_delta_p_mV": mean_delta_p_mv,
        "min_delta_p_mV": min_delta_p_mv,
        "max_delta_p_mV": max_delta_p_mv,
        "upper_threshold_margin_mV": max_delta_p_mv
        - 1000.0 * parameters.hysteresis_off_v,
        "mean_pump_flux_equivalent": mean_pump_flux,
        "mean_return_flux_equivalent": mean_return_flux,
        "flux_balance_residual": flux_balance_residual,
        "closure_delta_p_mV": float(orbit_info["closure_delta_p_mV"]),
        "closure_delta_psi_mV": float(orbit_info["closure_delta_psi_mV"]),
        "closure_delta_pH": float(orbit_info["closure_delta_pH"]),
    }


def build_report(*, write_artifacts: bool = True) -> dict[str, object]:
    parameters = ElectrochemicalParameters()
    rows = [
        summarize_scenario(scenario, scales, parameters)
        for scenario, scales in SCENARIOS.items()
    ]

    report = {
        "analysis": "event-resolved-electrochemical-perturbation-scenarios-v2",
        "model": "minimal-electrochemical-hysteresis-v0.3",
        "cycles": CYCLES,
        "output_samples_per_cycle": SAMPLES_PER_CYCLE,
        "candidate_periods_cycles": list(CANDIDATE_PERIODS),
        "closure_tolerances": {
            "delta_p_mV": CLOSURE_DELTA_P_MV_TOL,
            "delta_psi_mV": CLOSURE_DELTA_PSI_MV_TOL,
            "delta_pH": CLOSURE_DELTA_PH_TOL,
        },
        "relay_duty_source": "root-localized event times over detected periodic orbit",
        "quadrature_method": "trapezoidal integration over full detected periodic orbit",
        "scenarios": rows,
        "claim_boundary": (
            "Synthetic perturbation scenarios under the prescribed input schedule; "
            "not biological calibration, validation, or population inference."
        ),
    }

    if write_artifacts:
        ARTIFACTS.mkdir(parents=True, exist_ok=True)
        csv_path = ARTIFACTS / "electrochemical_perturbation_scenarios.csv"
        with csv_path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)

        (ARTIFACTS / "electrochemical_perturbation_scenarios.json").write_text(
            json.dumps(report, indent=2) + "\n", encoding="utf-8"
        )
    return report


if __name__ == "__main__":
    print(json.dumps(build_report(), indent=2))
