"""Generate manuscript-aligned summaries for the five perturbation scenarios.

The calculation uses the active event-resolved two-state model.  The final
complete cycle is summarized after 16 cycles; relay duty is calculated from
root-localized switching times rather than from the plotting grid.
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
    cycle_slice,
    simulate_cycle,
)

ARTIFACTS = ROOT / "artifacts"
CYCLES = 16
SAMPLES_PER_CYCLE = 1200

SCENARIOS = {
    "nominal": {},
    "proton_leak_1.8x": {"leak_scale": 1.8},
    "atp_linked_return_1.3x": {"demand_scale": 1.3},
    "etc_source_0.6x": {"pump_scale": 0.6},
    "etc_source_0.3x": {"pump_scale": 0.3},
}


def _event_localized_duty(
    result: dict[str, np.ndarray], start: float, initial_relay: int
) -> float:
    """Integrate the binary relay exactly between events in one unit cycle."""

    end = start + 1.0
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
    return float(on_time)


def build_report() -> dict[str, object]:
    parameters = ElectrochemicalParameters()
    rows: list[dict[str, object]] = []
    for scenario, scales in SCENARIOS.items():
        result = simulate_cycle(
            parameters,
            cycles=CYCLES,
            steps_per_cycle=SAMPLES_PER_CYCLE,
            max_internal_step=1.0 / 64.0,
            relative_tolerance=1e-10,
            absolute_tolerance=1e-12,
            **scales,
        )
        tail = cycle_slice(result, -1)
        start = float(result["time"][tail.start])
        event_mask = (
            (result["event_time"] >= start - 1e-12)
            & (result["event_time"] < start + 1.0 - 1e-12)
            & (result["event_direction"] != "initial_projection")
        )
        maximum_delta_p = 1000.0 * float(np.max(result["delta_p"][tail]))
        rows.append(
            {
                "scenario": scenario,
                "pump_scale": float(scales.get("pump_scale", 1.0)),
                "leak_scale": float(scales.get("leak_scale", 1.0)),
                "demand_scale": float(scales.get("demand_scale", 1.0)),
                "relay_on_fraction": _event_localized_duty(
                    result, start, int(result["relay"][tail.start])
                ),
                "switches_per_cycle": int(np.count_nonzero(event_mask)),
                "mean_delta_p_mV": 1000.0 * float(np.mean(result["delta_p"][tail])),
                "min_delta_p_mV": 1000.0 * float(np.min(result["delta_p"][tail])),
                "max_delta_p_mV": maximum_delta_p,
                "upper_threshold_margin_mV": maximum_delta_p
                - 1000.0 * parameters.hysteresis_off_v,
                "mean_pump_flux_equivalent": float(
                    np.mean(result["pump_flux_equivalent"][tail])
                ),
            }
        )

    csv_path = ARTIFACTS / "electrochemical_perturbation_scenarios.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    report = {
        "analysis": "event-resolved-electrochemical-perturbation-scenarios-v1",
        "model": "minimal-electrochemical-hysteresis-v0.2",
        "cycles": CYCLES,
        "output_samples_per_cycle": SAMPLES_PER_CYCLE,
        "relay_duty_source": "root-localized event times",
        "scenarios": rows,
        "claim_boundary": (
            "Synthetic perturbation scenarios under the prescribed input schedule; "
            "not biological calibration, validation, or population inference."
        ),
    }
    (ARTIFACTS / "electrochemical_perturbation_scenarios.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    return report


if __name__ == "__main__":
    print(json.dumps(build_report(), indent=2))
