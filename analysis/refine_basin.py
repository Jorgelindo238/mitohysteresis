"""Run and freeze a refined phase-aligned rho-W basin slice at sigma=0.2."""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from analysis.formal_dynamics import basin_map


ARTIFACTS = ROOT / "artifacts"


def json_safe(value):
    if isinstance(value, dict):
        return {str(key): json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def main() -> None:
    formal_path = ARTIFACTS / "formal_validation.json"
    formal = json.loads(formal_path.read_text(encoding="utf-8"))
    references = {
        "low": formal["floquet"]["low_sigma_0_2"]["phase_state"],
        "high": formal["floquet"]["high_sigma_0_2"]["phase_state"],
    }
    basin = basin_map(
        0.2,
        axes={3: np.linspace(0.05, 0.45, 15), 4: np.linspace(0.0, 1.0, 21)},
        reference_states=references,
        ambiguity_ratio=1.05,
    )
    basin["interpretation_limit"] = (
        "Nearest-reference classification on one phase-zero rho-W slice. It is not "
        "a five-dimensional basin volume or a phase-invariant accessibility measure."
    )
    output = ARTIFACTS / "basin_validation_315.json"
    output.write_text(
        json.dumps(json_safe(basin), indent=2, ensure_ascii=False, allow_nan=False),
        encoding="utf-8",
        newline="\n",
    )

    rows = []
    for row in basin["rows"]:
        flat = {key: value for key, value in row.items() if key not in {"distances", "phase_state"}}
        for label, distance in row.get("distances", {}).items():
            flat[f"distance_{label}"] = distance
        rows.append(flat)
    csv_path = ARTIFACTS / "basin_map.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        fieldnames = []
        for row in rows:
            for key in row:
                if key not in fieldnames:
                    fieldnames.append(key)
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    formal["basin"] = basin
    formal_path.write_text(
        json.dumps(json_safe(formal), indent=2, ensure_ascii=False, allow_nan=False),
        encoding="utf-8",
        newline="\n",
    )
    validated_path = ARTIFACTS / "validated_results.json"
    validated = json.loads(validated_path.read_text(encoding="utf-8"))
    validated["formal_validation_summary"]["basin_grid_shape"] = [15, 21]
    validated["formal_validation_summary"]["basin_counts"] = basin["counts"]
    validated_path.write_text(
        json.dumps(json_safe(validated), indent=2, ensure_ascii=False, allow_nan=False),
        encoding="utf-8",
        newline="\n",
    )
    print(json.dumps({"grid_shape": [15, 21], "counts": basin["counts"]}, indent=2))


if __name__ == "__main__":
    main()
