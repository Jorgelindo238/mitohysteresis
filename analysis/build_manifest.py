"""Create a hash-based manifest for the manuscript-aligned active model."""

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


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.electrochemical_hysteresis import ElectrochemicalParameters  # noqa: E402
from src.energetic_state_reversal import (  # noqa: E402
    EnergeticStateReversalParameters,
)


ACTIVE_SOURCE_FILES = (
    "README.md",
    "LICENSE",
    "pyproject.toml",
    "requirements.txt",
    "requirements-lock.txt",
    "src/__init__.py",
    "src/electrochemical_hysteresis.py",
    "src/energetic_state_reversal.py",
    "src/experimental_observation.py",
    "analysis/build_manifest.py",
    "analysis/run_hybrid_numerics_validation.py",
    "analysis/run_electrochemical_boundedness_screen.py",
    "analysis/run_electrochemical_perturbation_scenarios.py",
    "analysis/run_biological_forcing_scenarios.py",
    "analysis/run_event_resolved_bifurcation.py",
    "analysis/electrochemical_model_discrimination.py",
    "analysis/run_model_discrimination_identifiability.py",
    "analysis/run_experimental_observation_contract.py",
    "analysis/run_energetic_state_reversal.py",
    "figures/generate_electrochemical_replan.py",
    "figures/generate_energetic_state_reversal_figures.py",
    "figures/prepare_minimal_reference_figures.py",
    "revision_srep/drive_form/README.md",
    "revision_srep/drive_form/Historical_sources.md",
    "revision_srep/drive_form/supplement_final.html",
    "revision_srep/README.md",
    "revision_srep/robustness/README.md",
    "review/dynamics/reintegrate.py",
    "review/dynamics/long_run.py",
    "review/dynamics/flow.py",
    "revision_srep/convergence/README.md",
    "revision_srep/centre/README.md",
    "revision_srep/flux/README.md",
    "tests/test_simulated_mitosis.py",
    "manuscript/requirements.txt",
    "tests/test_active_model_manifest.py",
    "tests/test_energetic_state_reversal.py",
    "tests/test_event_resolved_bifurcation.py",
    "tests/test_model_discrimination_identifiability.py",
)

ACTIVE_ARTIFACT_PATTERNS = (
    "electrochemical_boundedness_screen.*",
    "electrochemical_basal_fraction_sensitivity.csv",
    "electrochemical_comparison_solver_convergence.csv",
    "electrochemical_controller_*.csv",
    "electrochemical_cross_recovery_matrix.csv",
    "electrochemical_event_bifurcation*.csv",
    "electrochemical_event_bifurcation.json",
    "electrochemical_forcing_scenario*.csv",
    "electrochemical_forcing_scenarios.json",
    "electrochemical_heldout_*.csv",
    "electrochemical_hybrid_*.csv",
    "electrochemical_hybrid_numerics_validation.json",
    "electrochemical_model_discrimination.json",
    "electrochemical_multiscale_identifiability.json",
    "electrochemical_parameter_*.csv",
    "electrochemical_perturbation_scenarios.*",
    "electrochemical_single_threshold_ablation.csv",
    "electrochemical_structural_sensitivity.csv",
    "electrochemical_unknown_q0_heldout.csv",
    "energetic_state_reversal_*.csv",
    "energetic_state_reversal_validation.json",
    "experimental_observation_operator.json",
    "Fig3*_source_data.csv",
    "Fig4*_source_data.csv",
    "Fig5*_source_data.csv",
    "Fig6_slow_state_source_data.csv",
    "Fig6_cycle_span_source_data.csv",
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _active_sources() -> list[Path]:
    paths = [ROOT / relative for relative in ACTIVE_SOURCE_FILES]
    paths.extend((ROOT / "revision_srep").rglob("*.py"))
    paths.append(ROOT / "revision_srep" / "supplement.html")
    paths.extend(sorted((ROOT / "tests").glob("test_electrochemical*.py")))
    paths.extend(sorted((ROOT / "tests").glob("test_*hysteresis*.py")))
    paths.extend(sorted((ROOT / "tests").glob("test_*hybrid*.py")))
    paths.extend(sorted((ROOT / "tests").glob("test_*observation*.py")))
    paths.extend(sorted((ROOT / "tests").glob("test_*forcing*.py")))
    paths.extend(
        sorted((ROOT / "tests").glob("test_manuscript_scientific_consistency.py"))
    )
    retired_tests = {
        ROOT / "tests" / "test_electrochemical_validation_artifact.py",
        ROOT / "tests" / "test_electrochemical_validation_integration.py",
    }
    unique = sorted(
        set(paths) - retired_tests,
        key=lambda path: path.relative_to(ROOT).as_posix(),
    )
    missing = [path.relative_to(ROOT).as_posix() for path in unique if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing active source files: {missing}")
    return unique


def _active_artifacts() -> list[Path]:
    artifact_dir = ROOT / "artifacts"
    paths = {
        path
        for pattern in ACTIVE_ARTIFACT_PATTERNS
        for path in artifact_dir.glob(pattern)
        if path.is_file() and path.name != "model_manifest.json"
    }
    for pattern in ("*.csv", "*.json", "*.svg"):
        paths.update((ROOT / "revision_srep").rglob(pattern))
    paths.update((ROOT / "Supplementary_Figures").glob("*.svg"))
    paths.update(ROOT / "review/dynamics" / name for name in ("periods.csv","orbits.csv"))
    return sorted(paths, key=lambda path: path.relative_to(ROOT).as_posix())


def main() -> None:
    fast = ElectrochemicalParameters()
    slow = EnergeticStateReversalParameters()
    hybrid = json.loads(
        (ROOT / "artifacts" / "electrochemical_hybrid_numerics_validation.json").read_text(
            encoding="utf-8"
        )
    )
    sources = _active_sources()
    artifacts = _active_artifacts()
    manifest = {
        "model_revision": "minimal-electrochemical-hysteresis-v0.2",
        "journal": "Scientific Reports",
        "manuscript_title": (
            'Hidden and lost hysteresis in a model of mitochondrial energetics'
        ),
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "matplotlib": matplotlib.__version__,
        },
        "contract_scope": "The versioned contract below describes the relay benchmark in src.",
        "primary_model_contract": {
            "continuous_states": ["delta_psi_magnitude_v", "delta_pH_matrix_minus_IMS"],
            "derived_output": "delta_p = delta_psi + Z_T * delta_pH",
            "latent_command": "two-threshold relay q",
            "adjustable_parameters": {
                name: float(getattr(fast, name)) for name in fast.free_parameter_names
            },
            "fixed_structural_constants": {
                "temperature_k": fast.temperature_k,
                "pump_reversal_v": fast.pump_reversal_v,
                "electrical_partition": fast.electrical_partition,
                "reference_voltage_v": fast.reference_voltage_v,
                "basal_pump_fraction": fast.basal_pump_fraction,
            },
            "integration_contract": hybrid["integration_contract"],
        },
        "supporting_extension_contract": {
            "status": "prospective; outside the primary evidential chain",
            "continuous_state": "latent slow bioenergetic state z",
            "additional_adjustable_parameter": {
                "commitment_time": slow.commitment_time
            },
        },
        "evidence_boundary": (
            "The relay benchmark uses synthetic observations. The continuous model in "
            "revision_srep/convergence is compared with published respiratory and yeast summaries. "
            "These comparisons do not establish biological hysteresis."
        ),
        "source_sha256": {
            path.relative_to(ROOT).as_posix(): sha256(path) for path in sources
        },
        "artifact_sha256": {
            path.relative_to(ROOT).as_posix(): sha256(path) for path in artifacts
        },
    }
    output = ROOT / "artifacts" / "model_manifest.json"
    output.write_text(
        json.dumps(manifest, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    print(f"Wrote {output} with {len(sources)} sources and {len(artifacts)} artifacts")


if __name__ == "__main__":
    main()
