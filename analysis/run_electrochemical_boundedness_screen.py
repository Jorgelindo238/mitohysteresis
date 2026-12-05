"""Run the finite-horizon 128-draw Latin-hypercube boundedness and closure screen.

This isolates the seeded Latin-hypercube parameter screen under the current
fixed basal-source law (b0 = 0.05), separating numerical boundedness from
genuine period-1 two-switch periodic closure and labeling its limited
evidential scope explicitly.
"""

from __future__ import annotations

import csv
import json
import sys
from dataclasses import asdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from analysis.run_electrochemical_validation import _robustness  # noqa: E402
from src.electrochemical_hysteresis import ElectrochemicalParameters  # noqa: E402


ARTIFACTS = ROOT / "artifacts"


def main() -> None:
    parameters = ElectrochemicalParameters()
    summary, rows = _robustness(parameters)
    report = {
        "analysis": "finite-horizon-electrochemical-boundedness-screen-v2",
        "model": "minimal-electrochemical-hysteresis-v0.3",
        "model_parameters": asdict(parameters),
        "fixed_basal_source_fraction": parameters.basal_pump_fraction,
        "screen": summary,
        "claim_boundary": (
            "This is a seeded finite-horizon Latin-hypercube boundedness and "
            "period-1 closure screen under a prespecified artificial parameter "
            "distribution. It is not a global-stability, biological-robustness, "
            "or population probability result."
        ),
        "supersedes_boundedness_section_only_of": (
            "artifacts/electrochemical_minimal_validation.json"
        ),
    }
    ARTIFACTS.mkdir(parents=True, exist_ok=True)
    (ARTIFACTS / "electrochemical_boundedness_screen.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    with (ARTIFACTS / "electrochemical_boundedness_screen.csv").open(
        "w", newline="", encoding="utf-8"
    ) as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
