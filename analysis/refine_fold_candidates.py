"""Locally refine the two sigma reversals from the global shooting branch."""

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
    annotate_pseudo_arclength_stability,
    pseudo_arclength_shooting,
)
from src.model_circuit import CircuitParameters, MitochondrialCircuitModel
from src.simulation_circuit import simulate_to_periodic_cycle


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


def refine(name: str, first: dict, second: dict, *, step: float) -> dict:
    parameters = CircuitParameters()

    def factory(sigma: float) -> MitochondrialCircuitModel:
        return MitochondrialCircuitModel(parameters, sigma=float(sigma))

    report = pseudo_arclength_shooting(
        factory,
        float(first["sigma"]),
        first["phase_state"],
        float(second["sigma"]),
        second["phase_state"],
        n_steps=14 if name == "upper" and step >= 0.003 else 10,
        arclength_step=step,
        min_arclength_step=step / 8.0,
        max_arclength_step=step,
        sigma_scale=0.5,
        sigma_bounds=(0.0, 1.2),
        refine_initial_points=True,
        corrector_tolerance=2e-8,
        max_corrector_nfev=45,
        fold_multiplier_tolerance=0.03,
        compute_stability=False,
        corrector_jacobian="2-point",
        map_rtol=5e-8,
        map_atol=5e-10,
        map_max_step=0.20,
    )
    selected: set[int] = {0, 1, len(report["points"]) - 1}
    for fold in report["fold_candidates"]:
        center = int(fold["point_index"])
        selected.update(
            index
            for index in range(center - 2, center + 3)
            if 0 <= index < len(report["points"])
        )
    report = annotate_pseudo_arclength_stability(
        report,
        factory,
        indices=sorted(selected),
        fold_multiplier_tolerance=0.03,
        map_rtol=2e-9,
        map_atol=2e-11,
        map_max_step=0.10,
    )
    lookup = {int(point["index"]): point for point in report["points"]}
    for fold in report["fold_candidates"]:
        center = int(fold["point_index"])
        left = lookup.get(center - 1, {})
        right = lookup.get(center + 1, {})
        fold["stability_changes"] = (
            None
            if left.get("stable") is None or right.get("stable") is None
            else bool(left["stable"] != right["stable"])
        )
    report["label"] = name
    report["interpretation"] = (
        "Local high-resolution shooting refinement of a sigma-tangent reversal. "
        "This reduces the discrete bracket and Floquet distance but is not an "
        "independent collocation confirmation or augmented fold solve."
    )
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=("upper", "lower", "both"), default="both")
    args = parser.parse_args()
    formal_path = ARTIFACTS / "formal_validation.json"
    formal = json.loads(formal_path.read_text(encoding="utf-8"))
    points = formal["pseudo_arclength"]["points"]
    prior_path = ARTIFACTS / "fold_refinement.json"
    refinements = {}
    if prior_path.exists():
        prior = json.loads(prior_path.read_text(encoding="utf-8"))
        refinements.update(prior.get("refinements", {}))
    if args.only in {"upper", "both"}:
        previous_upper = refinements.get("upper", {})
        if previous_upper and not previous_upper.get("fold_candidates"):
            local_points = previous_upper["points"]
            first = local_points[-2]
            second = local_points[-1]
            step = 0.002
        else:
            parameters = CircuitParameters()
            first_model = MitochondrialCircuitModel(parameters, sigma=0.57)
            first_orbit = simulate_to_periodic_cycle(
                first_model,
                y0=first_model.get_initial_conditions("low_override"),
                rtol=2e-8,
                atol=2e-10,
                max_step=0.125,
            )
            second_orbit = simulate_to_periodic_cycle(
                MitochondrialCircuitModel(parameters, sigma=0.58),
                y0=first_orbit.y[:, 0],
                rtol=2e-8,
                atol=2e-10,
                max_step=0.125,
            )
            first = {"sigma": 0.57, "phase_state": first_orbit.y[:, 0].tolist()}
            second = {"sigma": 0.58, "phase_state": second_orbit.y[:, 0].tolist()}
            step = 0.003
        refinements["upper"] = refine("upper", first, second, step=step)
    if args.only in {"lower", "both"}:
        refinements["lower"] = refine(
            "lower", points[25], points[26], step=0.006
        )
    payload = {
        "model_revision": formal["model_revision"],
        "method": "local high-resolution phase-fixed pseudo-arclength shooting",
        "refinements": refinements,
        "independent_collocation_confirmation_performed": False,
    }
    output = ARTIFACTS / "fold_refinement.json"
    output.write_text(
        json.dumps(json_safe(payload), indent=2, ensure_ascii=False, allow_nan=False),
        encoding="utf-8",
        newline="\n",
    )

    rows = []
    for label, report in refinements.items():
        for point in report["points"]:
            rows.append(
                {
                    "refinement": label,
                    "index": point["index"],
                    "sigma": point["sigma"],
                    "phase_override": point["phase_state"][4],
                    "tangent_sigma": point["tangent_sigma"],
                    "scaled_shooting_residual": point["scaled_shooting_residual"],
                    "spectral_radius": point.get("spectral_radius"),
                    "stable": point.get("stable"),
                    "distance_to_unit_multiplier": point.get(
                        "distance_to_unit_multiplier"
                    ),
                }
            )
    csv_path = ARTIFACTS / "fold_refinement.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    formal["fold_refinement"] = payload
    formal["claim_limits"]["independent_collocation_confirmation_performed"] = False
    formal_path.write_text(
        json.dumps(json_safe(formal), indent=2, ensure_ascii=False, allow_nan=False),
        encoding="utf-8",
        newline="\n",
    )
    validated_path = ARTIFACTS / "validated_results.json"
    validated = json.loads(validated_path.read_text(encoding="utf-8"))
    validated["formal_validation_summary"]["fold_refinement"] = {
        label: report["fold_candidates"] for label, report in refinements.items()
    }
    validated_path.write_text(
        json.dumps(json_safe(validated), indent=2, ensure_ascii=False, allow_nan=False),
        encoding="utf-8",
        newline="\n",
    )
    print(json.dumps(validated["formal_validation_summary"]["fold_refinement"], indent=2))


if __name__ == "__main__":
    main()
