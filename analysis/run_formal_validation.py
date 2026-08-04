"""Run formal stability, bifurcation, basin, robustness and information checks.

The workflow is intentionally explicit about evidentiary levels:

* Floquet multipliers establish local stability of selected periodic orbits.
* Pseudo-arclength shooting follows attracting and saddle-type periodic orbits
  and brackets fold candidates; it is not a substitute for an independent
  collocation implementation.
* Basin grids establish accessibility only on a declared phase-aligned slice.
* Latin-hypercube sampling is a two-seed conditional-design pilot, not a
  calibrated prior or global coexistence probability.
* Synthetic sensitivity matrices use a prospective scalar-proxy observation
  operator whose G channel assumes an independently calibrated mapping not
  supplied here. They diagnose local information geometry, not structural or
  practical identifiability.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from analysis.formal_dynamics import (
    annotate_pseudo_arclength_stability,
    basin_map,
    default_robustness_bounds,
    experimental_observation_operator,
    floquet_analysis,
    information_from_sensitivity,
    phase_resolved_information_diagnostics,
    pseudo_arclength_current_model,
    replicated_robustness_pilot,
    robustness_data_dictionary,
    robustness_ensemble,
    spearman_global_sensitivity,
)
from src.model_circuit import CircuitParameters, MitochondrialCircuitModel
from src.simulation_circuit import simulate, simulate_to_periodic_cycle


ARTIFACT_DIR = REPO_ROOT / "artifacts"
PHASE_T = np.linspace(0.0, 24.0, 121)
COEXISTENCE_SIGMA = 0.20


def json_safe(value):
    if isinstance(value, dict):
        return {str(key): json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    if isinstance(value, np.ndarray):
        return json_safe(value.tolist())
    if isinstance(value, np.generic):
        return json_safe(value.item())
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def write_json(path: Path, payload) -> None:
    path.write_text(
        json.dumps(json_safe(payload), indent=2, ensure_ascii=False, allow_nan=False),
        encoding="utf-8",
        newline="\n",
    )


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError(f"No rows supplied for {path}")
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in fieldnames})


def periodic_seed(sigma: float, regime: str):
    model = MitochondrialCircuitModel(sigma=sigma)
    return simulate_to_periodic_cycle(
        model,
        y0=model.get_initial_conditions(regime),
        t_eval=PHASE_T,
        rtol=2e-8,
        atol=2e-10,
        max_step=0.125,
        max_cycles=160,
    )


def annotate_orbit_metrics(report: dict) -> list[dict]:
    rows: list[dict] = []
    for point in report["points"]:
        sigma = float(point["sigma"])
        state = np.asarray(point["phase_state"], dtype=float)
        model = MitochondrialCircuitModel(sigma=sigma)
        orbit = simulate(
            model,
            (0.0, model.params.cell_cycle_period),
            y0=state,
            t_eval=PHASE_T,
            method="DOP853",
            rtol=2e-8,
            atol=2e-10,
            max_step=0.125,
        )
        summary = orbit.cycle_summary()
        row = {
            "index": int(point["index"]),
            "sigma": sigma,
            "phase_override": float(state[model.IDX_W]),
            "phase_rho": float(state[model.IDX_RHO]),
            "scaled_shooting_residual": float(point["scaled_shooting_residual"]),
            "tangent_sigma": float(point["tangent_sigma"]),
            "spectral_radius": point.get("spectral_radius"),
            "stable": point.get("stable"),
            "distance_to_unit_multiplier": point.get("distance_to_unit_multiplier"),
            "delta_psi_mean": float(summary["delta_psi_mean"]),
            "delta_pH_mean": float(summary["delta_pH_mean"]),
            "delta_pH_eq_mean": float(summary["delta_pH_eq_mean"]),
            "delta_p_mean": float(summary["delta_p_mean"]),
            "h_mean": float(summary["h_mean"]),
            "chemical_fraction_mean": float(summary["chemical_fraction_mean"]),
            "geometry_mean": float(summary["geometry_mean"]),
            "rho_mean": float(summary["rho_mean"]),
            "override_mean": float(summary["override_mean"]),
            "pump_saturation_any_fraction": float(
                summary["pump_saturation_any_fraction"]
            ),
        }
        point.update(row)
        rows.append(row)
    return rows


def selected_stability_indices(report: dict, stride: int) -> list[int]:
    count = len(report["points"])
    selected = {0, 1, count - 1}
    selected.update(range(0, count, stride))
    for fold in report.get("fold_candidates", []):
        center = int(fold["point_index"])
        selected.update(index for index in (center - 1, center, center + 1) if 0 <= index < count)
    return sorted(selected)


def combined_information(low: dict, high: dict) -> dict:
    low_phase = np.asarray(low["phase_resolved"]["scaled_sensitivity"], dtype=float)
    high_phase = np.asarray(high["phase_resolved"]["scaled_sensitivity"], dtype=float)
    low_mean = np.asarray(low["cycle_means"]["scaled_sensitivity"], dtype=float)
    high_mean = np.asarray(high["cycle_means"]["scaled_sensitivity"], dtype=float)
    low_equal_mean = np.asarray(
        low["equal_budget_cycle_means"]["scaled_sensitivity"], dtype=float
    )
    high_equal_mean = np.asarray(
        high["equal_budget_cycle_means"]["scaled_sensitivity"], dtype=float
    )
    parameters = low["parameter_names"]
    phase = information_from_sensitivity(
        np.vstack([low_phase, high_phase]), column_names=parameters
    )
    means = information_from_sensitivity(
        np.vstack([low_mean, high_mean]), column_names=parameters
    )
    equal_means = information_from_sensitivity(
        np.vstack([low_equal_mean, high_equal_mean]), column_names=parameters
    )
    temporal_scenarios = {}
    common_scenarios = sorted(
        set(low["temporal_error_correlation_scenarios"])
        & set(high["temporal_error_correlation_scenarios"])
    )
    for key in common_scenarios:
        low_scenario = low["temporal_error_correlation_scenarios"][key]
        high_scenario = high["temporal_error_correlation_scenarios"][key]
        scenario_phase = information_from_sensitivity(
            np.vstack(
                [
                    low_scenario["phase_resolved"]["scaled_sensitivity"],
                    high_scenario["phase_resolved"]["scaled_sensitivity"],
                ]
            ),
            column_names=parameters,
        )
        scenario_mean = information_from_sensitivity(
            np.vstack(
                [
                    low_scenario["equal_budget_cycle_means"]["scaled_sensitivity"],
                    high_scenario["equal_budget_cycle_means"]["scaled_sensitivity"],
                ]
            ),
            column_names=parameters,
        )
        temporal_scenarios[key] = {
            "temporal_correlation": low_scenario["temporal_correlation"],
            "phase_resolved": scenario_phase,
            "equal_budget_cycle_means": scenario_mean,
            "rank_gain_at_equal_budget": int(
                scenario_phase["rank"] - scenario_mean["rank"]
            ),
        }
    return {
        "schema_version": "combined-local-synthetic-information-v2",
        "analysis_type": "local synthetic sensitivity information",
        "parameter_names": parameters,
        "observable_names": low["observable_names"],
        "observation_operator": experimental_observation_operator(),
        "design": (
            "Stacked low-stress reference and sigma=0.2 high-override synthetic "
            "designs using direct V, physical delta_pH, and preregistered G only"
        ),
        "phase_resolved": phase,
        "cycle_means": means,
        "equal_budget_cycle_means": equal_means,
        "rank_gain": int(phase["rank"] - means["rank"]),
        "equal_budget_rank_gain": int(phase["rank"] - equal_means["rank"]),
        "temporal_error_correlation_scenarios": temporal_scenarios,
        "interpretation_limit": (
            "Local synthetic sensitivity information under declared observation "
            "and error models. It is not a fit, does not establish structural or "
            "practical identifiability, and excludes direct rho/W observation."
        ),
    }


def finite_difference_step_summary(
    reports_by_step: dict[str, dict],
    *,
    reference_step: float = 0.01,
) -> dict:
    """Summarize numerical sensitivity across recomputed log-parameter steps."""
    if not reports_by_step:
        raise ValueError("No finite-difference reports supplied")
    reference_key = min(
        reports_by_step, key=lambda key: abs(float(key) - float(reference_step))
    )
    reference = np.asarray(
        reports_by_step[reference_key]["phase_resolved"]["sensitivity_column_correlation"],
        dtype=float,
    )
    rows = []
    for key in sorted(reports_by_step, key=float):
        report = reports_by_step[key]
        correlation = np.asarray(
            report["phase_resolved"]["sensitivity_column_correlation"], dtype=float
        )
        rows.append(
            {
                "relative_step": float(key),
                "phase_resolved_rank": int(report["phase_resolved"]["rank"]),
                "equal_budget_cycle_mean_rank": int(
                    report["equal_budget_cycle_means"]["rank"]
                ),
                "relative_column_geometry_change": float(
                    np.linalg.norm(correlation - reference)
                    / max(float(np.linalg.norm(reference)), 1e-15)
                ),
                "phase_rank_threshold_profile": report["phase_resolved"][
                    "rank_threshold_profile"
                ],
                "least_informed_direction": report["phase_resolved"][
                    "least_informed_direction"
                ],
            }
        )
    return {
        "analysis_type": "finite-difference and rank-threshold sensitivity",
        "reference_step": float(reference_key),
        "summary": rows,
        "interpretation_limit": (
            "Numerical sensitivity of one local synthetic design; rank changes "
            "must not be interpreted as empirical identifiability."
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pseudo-steps", type=int, default=28)
    parser.add_argument("--stability-stride", type=int, default=3)
    parser.add_argument("--robustness-samples", type=int, default=64)
    parser.add_argument("--robustness-replicates", type=int, default=3)
    parser.add_argument("--replicate-samples", type=int, default=16)
    parser.add_argument("--basin-rho", type=int, default=7)
    parser.add_argument("--basin-w", type=int, default=11)
    parser.add_argument(
        "--information-steps",
        type=float,
        nargs="+",
        default=(0.005, 0.01, 0.02),
        help="Relative log-parameter steps for numerical information sensitivity",
    )
    parser.add_argument("--quick", action="store_true")
    parser.add_argument(
        "--reuse-static",
        action="store_true",
        help=(
            "Reuse current-schema Floquet and local-sensitivity blocks while "
            "rerunning continuation, basin, and conditional-design pilots"
        ),
    )
    args = parser.parse_args()
    if args.quick:
        args.pseudo_steps = min(args.pseudo_steps, 8)
        args.robustness_samples = min(args.robustness_samples, 16)
        args.robustness_replicates = min(args.robustness_replicates, 2)
        args.replicate_samples = min(args.replicate_samples, 4)
        args.basin_rho = min(args.basin_rho, 4)
        args.basin_w = min(args.basin_w, 6)
        args.information_steps = (0.01,)

    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)
    base = CircuitParameters()
    factory = lambda sigma: MitochondrialCircuitModel(base, sigma=float(sigma))

    reference = periodic_seed(0.0, "reference")
    low = periodic_seed(COEXISTENCE_SIGMA, "low_override")
    high = periodic_seed(COEXISTENCE_SIGMA, "high_override")
    prior_path = ARTIFACT_DIR / "formal_validation.json"
    prior = (
        json.loads(prior_path.read_text(encoding="utf-8"))
        if args.reuse_static and prior_path.exists()
        else None
    )
    if prior is not None:
        floquet_payload = prior["floquet"]
    else:
        floquet_objects = {
            "reference_sigma_0": floquet_analysis(
                reference.model,
                periodic_state=reference.y[:, 0],
                refine=True,
                relative_step=2e-5,
            ),
            "low_sigma_0_2": floquet_analysis(
                low.model,
                periodic_state=low.y[:, 0],
                refine=True,
                relative_step=2e-5,
            ),
            "high_sigma_0_2": floquet_analysis(
                high.model,
                periodic_state=high.y[:, 0],
                refine=True,
                relative_step=2e-5,
            ),
        }
        floquet_payload = {
            key: json_safe(value.__dict__) for key, value in floquet_objects.items()
        }

    pseudo = pseudo_arclength_current_model(
        0.35,
        0.45,
        regime="reference",
        n_steps=args.pseudo_steps,
        arclength_step=0.06,
        min_arclength_step=0.004,
        max_arclength_step=0.08,
        sigma_bounds=(0.0, 1.2),
        compute_stability=False,
        corrector_jacobian="2-point",
        corrector_tolerance=5e-7,
        map_rtol=5e-7,
        map_atol=2e-9,
        map_max_step=0.30,
        seed_rtol=5e-8,
        seed_atol=5e-10,
        seed_max_step=0.20,
    )
    stability_indices = selected_stability_indices(pseudo, args.stability_stride)
    pseudo = annotate_pseudo_arclength_stability(
        pseudo,
        factory,
        indices=stability_indices,
        map_rtol=2e-7,
        map_atol=1e-9,
        map_max_step=0.25,
    )
    pseudo_rows = annotate_orbit_metrics(pseudo)

    # Populate stability-change labels after the deferred Floquet pass.
    point_lookup = {int(point["index"]): point for point in pseudo["points"]}
    for fold in pseudo.get("fold_candidates", []):
        center = int(fold["point_index"])
        left = point_lookup.get(center - 1, {})
        right = point_lookup.get(center + 1, {})
        fold["stability_changes"] = (
            None
            if left.get("stable") is None or right.get("stable") is None
            else bool(left["stable"] != right["stable"])
        )

    basin = basin_map(
        COEXISTENCE_SIGMA,
        axes={
            3: np.linspace(0.05, 0.45, args.basin_rho),
            4: np.linspace(0.0, 1.0, args.basin_w),
        },
        reference_states={"low": low.y[:, 0], "high": high.y[:, 0]},
    )

    robustness = robustness_ensemble(
        sigma=COEXISTENCE_SIGMA,
        n_samples=args.robustness_samples,
        seed=20260721,
    )
    successful = [row for row in robustness["rows"] if row.get("success")]
    robustness["spearman"] = spearman_global_sensitivity(
        successful,
        list(default_robustness_bounds()),
        ("override_gap", "delta_p_gap"),
    )
    replicate_seeds = tuple(
        20260722 + index for index in range(max(args.robustness_replicates, 1))
    )
    robustness_replicates = replicated_robustness_pilot(
        sigma=COEXISTENCE_SIGMA,
        samples_per_replicate=max(args.replicate_samples, 1),
        seeds=replicate_seeds,
    )

    identifiable_parameters = (
        "pump_rate_max",
        "pump_stall_potential",
        "atp_return_rate_max",
        "proton_leak_rate",
        "counterion_conductance",
        "chemical_partition",
        "chemical_exchange_rate",
        "geometry_cristae_gain",
        "geometry_leak_gain",
        "geometry_to_proton_gain",
        "override_self_feedback",
        "override_authority_loss",
    )
    prior_information = (
        prior.get("local_sensitivity_information") if prior is not None else None
    )
    prior_current = bool(
        isinstance(prior_information, dict)
        and prior_information.get("schema_version")
        == "formal-local-synthetic-information-v2"
    )
    if prior_current:
        local_information = prior_information
    else:
        step_reports: dict[str, dict] = {}
        condition_reports: dict[str, tuple[dict, dict]] = {}
        for relative_step in sorted(set(map(float, args.information_steps))):
            low_information = phase_resolved_information_diagnostics(
                identifiable_parameters,
                sigma=0.0,
                regime="reference",
                phase_count=12,
                relative_step=relative_step,
            )
            high_information = phase_resolved_information_diagnostics(
                identifiable_parameters,
                sigma=COEXISTENCE_SIGMA,
                regime="high_override",
                phase_count=12,
                relative_step=relative_step,
            )
            step_key = f"{relative_step:.6g}"
            condition_reports[step_key] = (low_information, high_information)
            step_reports[step_key] = combined_information(
                low_information, high_information
            )
        central_key = min(step_reports, key=lambda key: abs(float(key) - 0.01))
        central_combined = step_reports[central_key]
        # Retain the two condition-specific reports for the declared central step.
        fim_low, fim_high = condition_reports[central_key]
        local_information = {
            "schema_version": "formal-local-synthetic-information-v2",
            "analysis_type": "local synthetic sensitivity information",
            "low_stress_reference": fim_low,
            "high_override_sigma_0_2": fim_high,
            "combined_two_condition_design": central_combined,
            "finite_difference_step_sensitivity": finite_difference_step_summary(
                step_reports, reference_step=0.01
            ),
            "observation_operator": experimental_observation_operator(),
            "claim_limits": {
                "structural_identifiability_claimed": False,
                "practical_identifiability_claimed": False,
                "parameter_covariance_estimated": False,
                "rho_or_W_directly_observed": False,
            },
        }

    # Compatibility container only; all new consumers should use the explicit
    # local_sensitivity_information path.
    identifiability = {
        **local_information,
        "schema_status": "deprecated container alias",
        "replacement_path": "local_sensitivity_information",
    }

    formal = {
        "model_revision": "biophysical-proton-flux-control-v1.0.0",
        "floquet": floquet_payload,
        "pseudo_arclength": pseudo,
        "basin": basin,
        "robustness": robustness,
        "robustness_data_dictionary": robustness_data_dictionary(),
        "robustness_replicated_design_pilot": robustness_replicates,
        "local_sensitivity_information": local_information,
        "identifiability": identifiability,
        "claim_limits": {
            "folds_are_discrete_pseudo_arclength_brackets": True,
            "independent_collocation_confirmation_performed": False,
            "basin_is_phase_aligned_slice_not_volume": True,
            "robustness_ranges_are_calibrated_priors": False,
            "fim_uses_observed_data": False,
            "structural_identifiability_claimed": False,
            "practical_identifiability_claimed": False,
            "robustness_fraction_is_probability": False,
        },
    }
    write_json(ARTIFACT_DIR / "formal_validation.json", formal)
    write_csv(ARTIFACT_DIR / "pseudo_arclength.csv", pseudo_rows)

    basin_rows: list[dict] = []
    for row in basin["rows"]:
        flat = {key: value for key, value in row.items() if key not in {"distances", "phase_state"}}
        for label, distance in row.get("distances", {}).items():
            flat[f"distance_{label}"] = distance
        basin_rows.append(flat)
    write_csv(ARTIFACT_DIR / "basin_map.csv", basin_rows)
    write_csv(ARTIFACT_DIR / "robustness_ensemble.csv", robustness["rows"])
    write_csv(
        ARTIFACT_DIR / "robustness_threshold_sensitivity.csv",
        robustness["threshold_sensitivity"],
    )
    write_csv(
        ARTIFACT_DIR / "robustness_replicated_design_pilot.csv",
        robustness_replicates["replicates"],
    )
    write_json(
        ARTIFACT_DIR / "experimental_observation_operator.json",
        experimental_observation_operator(),
    )
    write_json(
        ARTIFACT_DIR / "robustness_data_dictionary.json",
        robustness_data_dictionary(),
    )
    write_json(
        ARTIFACT_DIR / "local_sensitivity_information.json",
        local_information,
    )

    validated_path = ARTIFACT_DIR / "validated_results.json"
    validated = json.loads(validated_path.read_text(encoding="utf-8"))
    validated["formal_validation_summary"] = {
        "floquet": {
            key: {
                "spectral_radius": value["spectral_radius"],
                "stable": value["stable"],
                "scaled_residual_max": value["scaled_residual_max"],
                "fd_relative_spectral_change": value["fd_relative_spectral_change"],
            }
            for key, value in floquet_payload.items()
        },
        "pseudo_arclength_point_count": len(pseudo["points"]),
        "pseudo_arclength_fold_candidates": pseudo["fold_candidates"],
        "basin_counts": basin["counts"],
        "robustness_successful_fraction": robustness["successful_fraction"],
        "robustness_coexistence_fraction": robustness["coexistence_fraction"],
        "robustness_coexistence_count": robustness["coexistence_count"],
        "robustness_total_sample_count": robustness["n_samples"],
        "robustness_replicate_fraction_range": [
            robustness_replicates["min_conditional_design_fraction"],
            robustness_replicates["max_conditional_design_fraction"],
        ],
        "local_sensitivity_combined_cycle_mean_rank": local_information[
            "combined_two_condition_design"
        ]["cycle_means"]["rank"],
        "local_sensitivity_combined_equal_budget_cycle_mean_rank": local_information[
            "combined_two_condition_design"
        ]["equal_budget_cycle_means"]["rank"],
        "local_sensitivity_combined_phase_resolved_rank": local_information[
            "combined_two_condition_design"
        ]["phase_resolved"]["rank"],
        "local_sensitivity_parameter_count": len(identifiable_parameters),
        "local_sensitivity_observables": ["V", "delta_pH", "G"],
        # Deprecated summary keys retained for the current figure/manuscript
        # pipeline until all consumers migrate.
        "identifiability_combined_cycle_mean_rank": local_information[
            "combined_two_condition_design"
        ]["cycle_means"]["rank"],
        "identifiability_combined_phase_resolved_rank": local_information[
            "combined_two_condition_design"
        ]["phase_resolved"]["rank"],
        "identifiability_parameter_count": len(identifiable_parameters),
        "identifiability_summary_keys_status": "deprecated aliases",
    }
    write_json(validated_path, validated)

    print(
        json.dumps(
            json_safe(validated["formal_validation_summary"]),
            indent=2,
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
