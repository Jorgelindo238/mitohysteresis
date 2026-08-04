"""Reinterpret frozen sensitivity/ensemble outputs under the remediated schema.

This fast migration does not rerun ODE integrations. It removes direct latent
``rho``/``W`` observations from the frozen local-sensitivity design, replaces
the singular-FIM pseudoinverse display with sensitivity-column geometry, and
reclassifies the frozen conditional-design rows across declared thresholds.

Use ``analysis/run_formal_validation.py`` for from-scratch finite-difference
step recomputation and replicated Latin-hypercube designs.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from analysis.formal_dynamics import (
    _equal_budget_mean_sensitivity,
    _whiten_phase_blocks,
    experimental_observation_operator,
    information_from_sensitivity,
    robustness_data_dictionary,
    robustness_threshold_sensitivity,
)
from analysis.run_formal_validation import json_safe, write_csv, write_json


ARTIFACT_DIR = REPO_ROOT / "artifacts"
DIRECT_OBSERVABLE_ALIASES = {
    "V": ("V", "delta_psi"),
    "delta_pH": ("delta_pH",),
    "G": ("G", "geometry"),
}


def _source_information(formal: dict) -> dict:
    local = formal.get("local_sensitivity_information")
    if isinstance(local, dict) and {
        "low_stress_reference",
        "high_override_sigma_0_2",
    }.issubset(local):
        return local
    if "identifiability" in formal:
        return formal["identifiability"]
    raise KeyError("No frozen sensitivity-information container found")


def _observable_indices(report: dict) -> list[int]:
    available = list(report["observable_names"])
    indices = []
    for canonical, aliases in DIRECT_OBSERVABLE_ALIASES.items():
        matches = [available.index(alias) for alias in aliases if alias in available]
        if not matches:
            raise KeyError(
                f"Frozen report lacks required direct observable {canonical!r}: {available}"
            )
        indices.append(matches[0])
    return indices


def _filtered_blocks(report: dict) -> tuple[np.ndarray, np.ndarray]:
    phase_count = int(report["phase_count"])
    indices = _observable_indices(report)
    phase = np.asarray(report["phase_resolved"]["scaled_sensitivity"], dtype=float)
    means = np.asarray(report["cycle_means"]["scaled_sensitivity"], dtype=float)
    phase_rows = np.concatenate(
        [
            np.arange(index * phase_count, (index + 1) * phase_count)
            for index in indices
        ]
    )
    return phase[phase_rows], means[indices]


def reanalyze_information(formal: dict) -> dict:
    source = _source_information(formal)
    low = source["low_stress_reference"]
    high = source["high_override_sigma_0_2"]
    parameters = list(low["parameter_names"])
    phase_count = int(low["phase_count"])
    observables = tuple(DIRECT_OBSERVABLE_ALIASES)
    unit_noise = {name: 1.0 for name in observables}
    low_phase, low_means = _filtered_blocks(low)
    high_phase, high_means = _filtered_blocks(high)
    phase_matrix = np.vstack([low_phase, high_phase])
    mean_matrix = np.vstack([low_means, high_means])
    equal_budget_matrix = np.sqrt(float(phase_count)) * mean_matrix
    temporal_scenarios = {}
    for coefficient in (0.0, 0.4, 0.8):
        phase_correlated = np.vstack(
            [
                _whiten_phase_blocks(
                    low_phase,
                    observables,
                    phase_count,
                    unit_noise,
                    coefficient,
                ),
                _whiten_phase_blocks(
                    high_phase,
                    observables,
                    phase_count,
                    unit_noise,
                    coefficient,
                ),
            ]
        )
        low_equal, effective_noise = _equal_budget_mean_sensitivity(
            low_means,
            observables,
            phase_count,
            unit_noise,
            coefficient,
        )
        high_equal, _ = _equal_budget_mean_sensitivity(
            high_means,
            observables,
            phase_count,
            unit_noise,
            coefficient,
        )
        temporal_scenarios[f"ar1_{coefficient:.2f}"] = {
            "temporal_correlation": coefficient,
            "phase_resolved": information_from_sensitivity(
                phase_correlated, column_names=parameters
            ),
            "equal_budget_cycle_means": information_from_sensitivity(
                np.vstack([low_equal, high_equal]), column_names=parameters
            ),
            "equal_budget_mean_noise_relative_to_single_acquisition": effective_noise,
        }
    return {
        "schema_version": "frozen-local-synthetic-information-reanalysis-v2",
        "analysis_type": "local synthetic sensitivity information",
        "source": {
            "artifact": "artifacts/formal_validation.json",
            "operation": (
                "filtered the frozen scaled-sensitivity rows to direct V, "
                "physical delta_pH, and G; no ODE integration was rerun"
            ),
        },
        "parameter_names": parameters,
        "observable_names": list(observables),
        "phase_count": phase_count,
        "observation_operator": experimental_observation_operator(),
        "phase_resolved": information_from_sensitivity(
            phase_matrix, column_names=parameters
        ),
        "cycle_means": information_from_sensitivity(
            mean_matrix, column_names=parameters
        ),
        "equal_budget_cycle_means": information_from_sensitivity(
            equal_budget_matrix, column_names=parameters
        ),
        "temporal_error_correlation_scenarios": temporal_scenarios,
        "finite_difference_step_sensitivity": {
            "status": "implemented for from-scratch workflow; not inferred from one frozen step",
            "command": "python analysis/run_formal_validation.py --information-steps 0.005 0.01 0.02",
        },
        "claim_limits": {
            "structural_identifiability_claimed": False,
            "practical_identifiability_claimed": False,
            "parameter_covariance_estimated": False,
            "rho_or_W_directly_observed": False,
        },
    }


def _load_ensemble_rows(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    output = []
    for row in rows:
        output.append(
            {
                **row,
                "success": str(row.get("success", "")).strip().lower() == "true",
                "override_gap": float(row["override_gap"]) if row.get("override_gap") else -np.inf,
                "delta_p_gap": float(row["delta_p_gap"]) if row.get("delta_p_gap") else -np.inf,
            }
        )
    return output


def main() -> None:
    formal_path = ARTIFACT_DIR / "formal_validation.json"
    formal = json.loads(formal_path.read_text(encoding="utf-8"))
    observation_operator = experimental_observation_operator()
    for container_name in ("local_sensitivity_information", "identifiability"):
        container = formal.get(container_name)
        if not isinstance(container, dict):
            continue
        container["observation_operator"] = observation_operator
        for condition_name in (
            "low_stress_reference",
            "high_override_sigma_0_2",
            "combined_two_condition_design",
        ):
            condition = container.get(condition_name)
            if isinstance(condition, dict):
                condition["observation_operator"] = observation_operator
    formal["experimental_observation_operator"] = observation_operator
    information = reanalyze_information(formal)
    information["combined_two_condition_design"] = {
        "parameter_names": information["parameter_names"],
        "observable_names": information["observable_names"],
        "phase_resolved": information["phase_resolved"],
        "cycle_means": information["cycle_means"],
        "equal_budget_cycle_means": information["equal_budget_cycle_means"],
        "observation_operator": observation_operator,
    }
    formal["local_sensitivity_information"] = information
    write_json(formal_path, formal)
    for name in (
        "local_sensitivity_information.json",
        "local_sensitivity_information_reanalysis.json",
    ):
        write_json(ARTIFACT_DIR / name, information)
    write_json(
        ARTIFACT_DIR / "experimental_observation_operator.json",
        observation_operator,
    )
    write_json(
        ARTIFACT_DIR / "robustness_data_dictionary.json",
        robustness_data_dictionary(),
    )

    ensemble_path = ARTIFACT_DIR / "robustness_ensemble.csv"
    if ensemble_path.exists():
        threshold_rows = robustness_threshold_sensitivity(
            _load_ensemble_rows(ensemble_path)
        )
        for name in (
            "robustness_threshold_sensitivity.csv",
            "robustness_threshold_sensitivity_reanalysis.csv",
        ):
            write_csv(ARTIFACT_DIR / name, threshold_rows)

    summary = {
        "phase_resolved_rank": information["phase_resolved"]["rank"],
        "cycle_mean_rank": information["cycle_means"]["rank"],
        "equal_budget_cycle_mean_rank": information[
            "equal_budget_cycle_means"
        ]["rank"],
        "rank_threshold_profile": information["phase_resolved"][
            "rank_threshold_profile"
        ],
        "least_informed_direction": information["phase_resolved"][
            "least_informed_direction"
        ],
    }
    print(json.dumps(json_safe(summary), indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
