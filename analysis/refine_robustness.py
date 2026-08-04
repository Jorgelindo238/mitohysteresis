"""Run and freeze the 128-sample Latin-hypercube robustness analysis."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from analysis.formal_dynamics import (
    default_robustness_bounds,
    robustness_ensemble,
    spearman_global_sensitivity,
)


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
    standalone = ARTIFACTS / "robustness_validation_128.json"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reuse-existing", action="store_true")
    args = parser.parse_args()
    if args.reuse_existing:
        robustness = json.loads(standalone.read_text(encoding="utf-8"))
    else:
        robustness = robustness_ensemble(sigma=0.2, n_samples=128, seed=20260721)
        successful = [row for row in robustness["rows"] if row.get("success")]
        robustness["spearman"] = spearman_global_sensitivity(
            successful,
            list(default_robustness_bounds()),
            ("override_gap", "delta_p_gap"),
        )
        robustness["interpretation_limit"] = (
            "Prespecified broad sensitivity intervals, not calibrated priors. Spearman "
            "coefficients are exploratory monotonic associations, not variance decomposition."
        )
        standalone.write_text(
            json.dumps(json_safe(robustness), indent=2, ensure_ascii=False, allow_nan=False),
            encoding="utf-8",
            newline="\n",
        )
    csv_path = ARTIFACTS / "robustness_ensemble.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(robustness["rows"][0]))
        writer.writeheader()
        writer.writerows(robustness["rows"])

    formal_path = ARTIFACTS / "formal_validation.json"
    formal = json.loads(formal_path.read_text(encoding="utf-8"))
    formal["robustness"] = robustness
    formal_path.write_text(
        json.dumps(json_safe(formal), indent=2, ensure_ascii=False, allow_nan=False),
        encoding="utf-8",
        newline="\n",
    )

    validated_path = ARTIFACTS / "validated_results.json"
    validated = json.loads(validated_path.read_text(encoding="utf-8"))
    summary = validated["formal_validation_summary"]
    summary["robustness_sample_count"] = robustness["n_samples"]
    summary["robustness_successful_fraction"] = robustness["successful_fraction"]
    summary["robustness_coexistence_fraction"] = robustness["coexistence_fraction"]
    validated_path.write_text(
        json.dumps(json_safe(validated), indent=2, ensure_ascii=False, allow_nan=False),
        encoding="utf-8",
        newline="\n",
    )
    print(
        json.dumps(
            {
                "n_samples": robustness["n_samples"],
                "successful_fraction": robustness["successful_fraction"],
                "coexistence_fraction": robustness["coexistence_fraction"],
                "coexistence_count": sum(
                    bool(row.get("coexistence")) for row in robustness["rows"]
                ),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
