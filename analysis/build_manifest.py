"""Create a hash-based reproducibility manifest for the active model."""

from __future__ import annotations

import hashlib
import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
import numpy as np
import scipy

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.model_circuit import CircuitParameters


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    artifact_dir = REPO_ROOT / "artifacts"
    results_path = artifact_dir / "validated_results.json"
    results = json.loads(results_path.read_text(encoding="utf-8"))
    source_files = sorted(
        {
            *(REPO_ROOT / "src").rglob("*.py"),
            *(REPO_ROOT / "analysis").rglob("*.py"),
            *(REPO_ROOT / "figures").glob("*.py"),
            *(REPO_ROOT / "tests").rglob("*.py"),
            REPO_ROOT / "pyproject.toml",
            REPO_ROOT / "requirements.txt",
            REPO_ROOT / "requirements-lock.txt",
        }
    )
    manifest = {
        "model_revision": results["model_revision"],
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "matplotlib": matplotlib.__version__,
        "integrated_states": list(("delta_psi", "delta_pH", "geometry", "rho", "override")),
        "solver": results["analysis_settings"],
        "parameters": CircuitParameters().to_dict(),
        "source_sha256": {
            str(path.relative_to(REPO_ROOT)): sha256(path)
            for path in source_files
            if path.exists()
        },
        "result_sha256": sha256(results_path),
    }
    (artifact_dir / "model_manifest.json").write_text(
        json.dumps(manifest, indent=2, allow_nan=False),
        encoding="utf-8",
        newline="\n",
    )


if __name__ == "__main__":
    main()
