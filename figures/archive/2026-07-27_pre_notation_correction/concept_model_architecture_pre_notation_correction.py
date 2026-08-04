"""Prepare the author-supplied conceptual reference figures.

Figures 1 and 2 are authoritative raster assets supplied by the authors.  This
module copies them to the stable filenames consumed by the manuscript build so
that regenerating the remaining figures cannot replace their content.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
REFERENCE_DIR = SCRIPT_DIR / "reference"
MANUSCRIPT_FIGURE_DIR = REPO_ROOT / "manuscript" / "figures"

FIGURE_SPECS = {
    "Fig1": (
        REFERENCE_DIR / "Fig1_reference.png",
        SCRIPT_DIR / "fig01_mitocycle_revised.png",
    ),
    "Fig2": (
        REFERENCE_DIR / "Fig2_reference.png",
        SCRIPT_DIR / "fig02_control_architecture_revised.png",
    ),
}


def prepare_reference_figures() -> dict[str, str]:
    """Copy the master assets to every canonical manuscript source location."""
    MANUSCRIPT_FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    outputs: dict[str, str] = {}
    for label, (source, repository_target) in FIGURE_SPECS.items():
        if not source.exists():
            raise FileNotFoundError(f"Missing author-supplied reference: {source}")
        manuscript_target = MANUSCRIPT_FIGURE_DIR / repository_target.name
        shutil.copy2(source, repository_target)
        shutil.copy2(source, manuscript_target)
        outputs[label] = str(repository_target)
    return outputs


def main() -> dict[str, str]:
    outputs = prepare_reference_figures()
    print(json.dumps(outputs, indent=2))
    return outputs


if __name__ == "__main__":
    main()
