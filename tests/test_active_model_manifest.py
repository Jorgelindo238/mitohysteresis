"""Regression checks for the manuscript-aligned hash manifest."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "artifacts" / "model_manifest.json"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def test_manifest_describes_only_the_active_electrochemical_model() -> None:
    report = json.loads(MANIFEST.read_text(encoding="utf-8"))
    assert report["model_revision"] == "minimal-electrochemical-hysteresis-v0.2"
    contract = report["primary_model_contract"]
    assert contract["continuous_states"] == [
        "delta_psi_magnitude_v",
        "delta_pH_matrix_minus_IMS",
    ]
    assert len(contract["adjustable_parameters"]) == 7
    assert contract["fixed_structural_constants"]["basal_pump_fraction"] == 0.05
    serialized = json.dumps(report).lower()
    assert "geometry_index" not in serialized
    assert "disturbanceinputs" not in serialized


def test_manifest_hashes_match_every_declared_file() -> None:
    report = json.loads(MANIFEST.read_text(encoding="utf-8"))
    for group in ("source_sha256", "artifact_sha256"):
        for relative, expected in report[group].items():
            path = ROOT / relative
            assert path.is_file(), relative
            assert _sha256(path) == expected, relative
