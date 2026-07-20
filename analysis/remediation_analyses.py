"""Generate validated analyses for the control-and-hysteresis manuscript."""

from __future__ import annotations

import csv
import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.model_circuit import CircuitParameters, MitochondrialCircuitModel
from src.simulation_circuit import (
    CircuitSimulationResult,
    continuation_sweep,
    simulate,
    simulate_to_periodic_cycle,
)

ARTIFACT_DIR = REPO_ROOT / "artifacts"
PHASE_T = np.linspace(0.0, 24.0, 241)
STRESS_VALUES = np.round(np.arange(0.0, 1.41, 0.1), 2)
COEXISTENCE_SIGMA = 0.2
RECOVERY_START_SIGMA = 1.2
RECOVERY_FINAL_SIGMA = 0.0
RECOVERY_CYCLES = 8


def summarize(result: CircuitSimulationResult) -> dict[str, float | int | bool]:
    summary = result.cycle_summary()
    summary.update(
        {
            "periodic": bool(result.check_periodicity()["passed"]),
            "delta_psi_min": float(np.min(result.delta_psi)),
            "delta_psi_max": float(np.max(result.delta_psi)),
            "delta_pH_min": float(np.min(result.delta_pH)),
            "delta_pH_max": float(np.max(result.delta_pH)),
            "delta_p_min": float(np.min(result.delta_p)),
            "delta_p_max": float(np.max(result.delta_p)),
            "geometry_min": float(np.min(result.geometry)),
            "geometry_max": float(np.max(result.geometry)),
            "override_min": float(np.min(result.override)),
            "override_max": float(np.max(result.override)),
            "oxidative_fraction_min": float(np.min(result.oxidative_fraction)),
            "oxidative_fraction_max": float(np.max(result.oxidative_fraction)),
        }
    )
    return summary


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError(f"No rows for {path}")
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(
            {
                key: "" if isinstance(value, float) and not np.isfinite(value) else value
                for key, value in row.items()
            }
            for row in rows
        )


def json_safe(value):
    """Convert NumPy scalars and non-finite floats to strict JSON values."""
    if isinstance(value, dict):
        return {key: json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def phase_rows(label: str, result: CircuitSimulationResult) -> list[dict[str, float | str]]:
    rows: list[dict[str, float | str]] = []
    for idx, time_h in enumerate(result.t):
        rows.append(
            {
                "condition": label,
                "time_h": float(time_h),
                "delta_psi": float(result.delta_psi[idx]),
                "delta_pH": float(result.delta_pH[idx]),
                "delta_p": float(result.delta_p[idx]),
                "h": float(result.h[idx]),
                "geometry_setpoint": float(result.geometry_setpoint[idx]),
                "geometry": float(result.geometry[idx]),
                "geometry_error": float(result.geometry_error[idx]),
                "delta_p_setpoint": float(result.delta_p_setpoint[idx]),
                "pump_command": float(result.pump_command[idx]),
                "rho": float(result.rho[idx]),
                "override": float(result.override[idx]),
                "oxidative_fraction": float(result.oxidative_fraction[idx]),
            }
        )
    return rows


def main() -> None:
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)

    healthy_model = MitochondrialCircuitModel(sigma=0.0)
    healthy = simulate_to_periodic_cycle(healthy_model, t_eval=PHASE_T)

    forward, _ = continuation_sweep(STRESS_VALUES)
    reverse, _ = continuation_sweep(
        STRESS_VALUES[::-1],
        initial_state=forward[-1].y[:, 0],
    )
    forward_rows = [{"direction": "ascending", **summarize(result)} for result in forward]
    reverse_rows_desc = [{"direction": "descending", **summarize(result)} for result in reverse]
    reverse_rows = sorted(reverse_rows_desc, key=lambda row: float(row["sigma"]))

    low_model = MitochondrialCircuitModel(sigma=COEXISTENCE_SIGMA)
    high_model = MitochondrialCircuitModel(sigma=COEXISTENCE_SIGMA)
    low_branch = simulate_to_periodic_cycle(
        low_model,
        y0=low_model.get_initial_conditions("healthy"),
        t_eval=PHASE_T,
    )
    high_branch = simulate_to_periodic_cycle(
        high_model,
        y0=high_model.get_initial_conditions("high_override"),
        t_eval=PHASE_T,
    )

    high_start_model = MitochondrialCircuitModel(sigma=RECOVERY_START_SIGMA)
    high_start = simulate_to_periodic_cycle(
        high_start_model,
        y0=high_start_model.get_initial_conditions("high_override"),
        t_eval=PHASE_T,
    )
    recovery_rows: list[dict[str, float | int]] = []
    recovery_phase_rows: list[dict[str, float | str]] = []
    recovery_seed = high_start.y[:, 0].copy()
    for cycle in range(1, RECOVERY_CYCLES + 1):
        recovery_model = MitochondrialCircuitModel(sigma=RECOVERY_FINAL_SIGMA)
        recovery = simulate(
            recovery_model,
            (0.0, 24.0),
            y0=recovery_seed,
            t_eval=PHASE_T,
        )
        recovery_seed = recovery.final_state
        recovery_rows.append({"cycle": cycle, **recovery.cycle_summary()})
        for row in phase_rows(f"recovery_cycle_{cycle}", recovery):
            row["time_h"] = float(row["time_h"]) + (cycle - 1) * 24.0
            recovery_phase_rows.append(row)

    closed_loop = simulate_to_periodic_cycle(
        MitochondrialCircuitModel(sigma=0.6, outer_loop_enabled=True),
        t_eval=PHASE_T,
    )
    feedforward_params = replace(
        CircuitParameters(),
        geometry_to_proton_gain=0.0,
        proton_gain=0.0,
    )
    feedback_disabled = simulate_to_periodic_cycle(
        MitochondrialCircuitModel(feedforward_params, sigma=0.6, outer_loop_enabled=False),
        t_eval=PHASE_T,
    )

    no_feedback_params = replace(CircuitParameters(), override_self_feedback=0.0)
    no_feedback_model = MitochondrialCircuitModel(no_feedback_params, sigma=COEXISTENCE_SIGMA)
    no_feedback = simulate_to_periodic_cycle(
        no_feedback_model,
        y0=no_feedback_model.get_initial_conditions("high_override"),
        t_eval=PHASE_T,
    )

    forward_w = np.array([float(row["override_mean"]) for row in forward_rows])
    reverse_w = np.array([float(row["override_mean"]) for row in reverse_rows])
    hysteresis_area = float(np.trapezoid(np.abs(reverse_w - forward_w), STRESS_VALUES))
    forward_transition = float(
        next(row["sigma"] for row in forward_rows if float(row["override_mean"]) >= 0.5)
    )
    descending_transition = float(
        next(row["sigma"] for row in reverse_rows_desc if float(row["override_mean"]) < 0.5)
    )

    results = {
        "model_revision": "five-state-cascade-override-v0.5.0",
        "analysis_settings": {
            "stress_values": STRESS_VALUES.tolist(),
            "coexistence_sigma": COEXISTENCE_SIGMA,
            "recovery_start_sigma": RECOVERY_START_SIGMA,
            "recovery_final_sigma": RECOVERY_FINAL_SIGMA,
            "recovery_cycles": RECOVERY_CYCLES,
            "phase_samples": int(PHASE_T.size),
            "solver": "RK45",
            "rtol": 1e-7,
            "atol": 1e-9,
            "max_step_h": 0.25,
        },
        "healthy_reference": summarize(healthy),
        "forward_stress_sweep": forward_rows,
        "reverse_stress_sweep": reverse_rows,
        "hysteresis": {
            "forward_transition_sigma": forward_transition,
            "descending_transition_sigma": descending_transition,
            "override_loop_area": hysteresis_area,
            "coexistence_sigma": COEXISTENCE_SIGMA,
            "low_branch": summarize(low_branch),
            "high_branch": summarize(high_branch),
        },
        "recovery": recovery_rows,
        "controller_comparison": {
            "sigma": 0.6,
            "closed_cascade": summarize(closed_loop),
            "feedback_disabled": summarize(feedback_disabled),
        },
        "selector_feedback_ablation": {
            "sigma": COEXISTENCE_SIGMA,
            "high_seed_with_feedback": summarize(high_branch),
            "high_seed_without_feedback": summarize(no_feedback),
        },
    }
    strict_results = json_safe(results)
    (ARTIFACT_DIR / "validated_results.json").write_text(
        json.dumps(strict_results, indent=2, ensure_ascii=False, allow_nan=False),
        encoding="utf-8",
        newline="\n",
    )

    write_csv(ARTIFACT_DIR / "stress_sweep.csv", forward_rows + reverse_rows)
    write_csv(ARTIFACT_DIR / "recovery_trajectories.csv", recovery_rows)
    write_csv(
        ARTIFACT_DIR / "controller_comparison.csv",
        [
            {"configuration": "closed_cascade", **summarize(closed_loop)},
            {"configuration": "feedback_disabled", **summarize(feedback_disabled)},
        ],
    )
    write_csv(
        ARTIFACT_DIR / "healthy_cycle_source_data.csv",
        phase_rows("healthy", healthy),
    )
    write_csv(
        ARTIFACT_DIR / "branch_cycle_source_data.csv",
        phase_rows("low_branch", low_branch) + phase_rows("high_branch", high_branch),
    )
    write_csv(
        ARTIFACT_DIR / "recovery_source_data.csv",
        recovery_phase_rows,
    )

    print(json.dumps(strict_results["hysteresis"], indent=2, allow_nan=False))
    print(f"Artifacts written to {ARTIFACT_DIR}")


if __name__ == "__main__":
    main()
