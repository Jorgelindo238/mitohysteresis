"""Install the author-approved control architecture as Figure 2."""

from __future__ import annotations

import shutil
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SOURCE = REPO_ROOT / "figures" / "fig02_control_architecture_source.png"
OUTPUT = REPO_ROOT / "figures" / "fig02_control_architecture.png"
MANUSCRIPT_OUTPUT = REPO_ROOT / "manuscript" / "figures" / "fig02_control_architecture.png"


def main() -> str:
    """Copy the approved raster source into every active Figure 2 location."""
    if not SOURCE.exists():
        raise FileNotFoundError(f"Approved Figure 2 source is missing: {SOURCE}")
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    MANUSCRIPT_OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(SOURCE, OUTPUT)
    shutil.copy2(SOURCE, MANUSCRIPT_OUTPUT)
    return str(OUTPUT)


if __name__ == "__main__":
    print(main())
