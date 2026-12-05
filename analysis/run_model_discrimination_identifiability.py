"""Run bounded model-discrimination and practical-identifiability analyses."""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from analysis.electrochemical_model_discrimination import (  # noqa: E402
    HELDOUT_PROTOCOLS,
    PLANT_FIT_PARAMETER_NAMES,
    RANKED_CONTROLLER_KINDS,
    ControllerSettings,
    comparison_metric_convergence,
    conditional_coefficient_identifiability,
    cross_recovery_confusion_matrix,
    evaluate_heldout_discrimination,
    evaluate_unknown_initial_mode_heldout,
    fit_controller_competitors,
    multiscale_identifiability,
    noisy_parameter_recovery,
    simulate_competitor,
    structural_choice_sensitivity,
)
from src.electrochemical_hysteresis import ElectrochemicalParameters  # noqa: E402


ARTIFACTS = ROOT / "artifacts"
COMPARISON_DETERMINISTIC_STARTS = 5
COMPARISON_GLOBAL_SAMPLES = 120
COMPARISON_MAX_NFEV = 14


def _write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"Cannot write empty table: {path}")
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _controller_comparison_summary(
    fits: dict[str, dict[str, object]],
    heldout_rows: list[dict[str, object]],
) -> list[dict[str, object]]:
    rows = []
    for kind in RANKED_CONTROLLER_KINDS:
        selected = [
            row for row in heldout_rows if row["controller_kind"] == kind
        ]
        observation_count = int(
            sum(int(row["observation_count"]) for row in selected)
        )
        timing_values = np.asarray(
            [
                float(row["matched_event_time_mae_cycles"])
                for row in selected
            ],
            dtype=float,
        )
        finite_timing = timing_values[np.isfinite(timing_values)]
        rows.append(
            {
                "controller_kind": kind,
                "fitted_parameter_count": fits[kind]["fitted_parameter_count"],
                "calibration_weighted_rss": fits[kind][
                    "calibration_weighted_rss"
                ],
                "calibration_gaussian_nll": fits[kind][
                    "calibration_gaussian_nll"
                ],
                "heldout_observation_count": observation_count,
                "total_heldout_gaussian_nll": float(
                    sum(float(row["gaussian_nll"]) for row in selected)
                ),
                "mean_heldout_gaussian_nll": float(
                    sum(float(row["gaussian_nll"]) for row in selected)
                    / observation_count
                ),
                "mean_heldout_trajectory_nrmse": float(
                    np.mean([row["trajectory_nrmse"] for row in selected])
                ),
                "heldout_unmatched_events": int(
                    sum(row["unmatched_event_count"] for row in selected)
                ),
                "mean_heldout_event_time_mae_cycles": float(
                    np.mean(finite_timing)
                    if finite_timing.size
                    else float("nan")
                ),
                **{
                    f"fit_{name}": fits[kind][
                        "fitted_plant_parameters"
                    ][name]
                    for name in PLANT_FIT_PARAMETER_NAMES
                },
            }
        )
    rows.sort(key=lambda row: float(row["total_heldout_gaussian_nll"]))
    best_nll = float(rows[0]["total_heldout_gaussian_nll"])
    for rank, row in enumerate(rows, start=1):
        row["heldout_rank"] = rank
        row["delta_heldout_gaussian_nll"] = float(
            row["total_heldout_gaussian_nll"]
        ) - best_nll
        row["delta_heldout_nll_per_observation"] = float(
            row["delta_heldout_gaussian_nll"]
        ) / int(row["heldout_observation_count"])
    return rows


def _write_heldout_trajectories(
    traces: dict[str, dict[str, dict[str, np.ndarray]]],
) -> None:
    rows = []
    for protocol in HELDOUT_PROTOCOLS:
        for model, trace in traces[protocol].items():
            stride = max((len(trace["time"]) - 1) // 240, 1)
            for index in range(0, len(trace["time"]), stride):
                rows.append(
                    {
                        "protocol": protocol,
                        "model": model,
                        "time_cycles": float(trace["time"][index]),
                        "delta_psi_v": float(trace["delta_psi"][index]),
                        "delta_pH": float(trace["delta_pH"][index]),
                        "delta_p_v": float(trace["delta_p"][index]),
                        "controller_command": float(trace["command"][index]),
                    }
                )
    _write_csv(
        ARTIFACTS / "electrochemical_heldout_trajectories.csv",
        rows,
    )


def _write_single_threshold_ablation(
    fits: dict[str, dict[str, object]],
) -> dict[str, object]:
    relay_settings = ControllerSettings(
        **fits["two_threshold_relay"]["settings"]
    )
    threshold = relay_settings.center_v
    imposed_pmf = np.linspace(threshold - 0.020, threshold + 0.020, 401)
    rows = [
        {
            "imposed_delta_p_v": float(value),
            "ideal_single_threshold_command": float(value <= threshold),
        }
        for value in imposed_pmf
    ]
    _write_csv(
        ARTIFACTS / "electrochemical_single_threshold_ablation.csv",
        rows,
    )
    return {
        "threshold_v": threshold,
        "ranked_candidate": False,
        "single_threshold_is_memoryless": True,
        "interpretation": (
            "The ideal binary single-threshold map is retained only as a "
            "static diagnostic. Its coupled trajectory has a sliding/chattering "
            "singularity and is therefore not assigned a held-out rank."
        ),
    }


def _fit_diagnostic_rows(
    fits: dict[str, dict[str, object]],
) -> list[dict[str, object]]:
    rows = []
    for kind in RANKED_CONTROLLER_KINDS:
        for diagnostic in fits[kind]["deterministic_multistart"]:
            rows.append(
                {
                    "controller_kind": kind,
                    "start_index": diagnostic["start_index"],
                    "oracle_initialized": diagnostic["oracle_initialized"],
                    "calibration_weighted_rss": diagnostic[
                        "calibration_weighted_rss"
                    ],
                    "optimizer_success": diagnostic["optimizer_success"],
                    "optimizer_status": diagnostic["optimizer_status"],
                    "function_evaluations": diagnostic[
                        "function_evaluations"
                    ],
                    "selected_start": bool(
                        diagnostic["start_index"]
                        == fits[kind]["selected_start_index"]
                    ),
                    "initial_values_json": json.dumps(
                        diagnostic["initial_values"],
                        sort_keys=True,
                    ),
                    "final_values_json": json.dumps(
                        diagnostic["final_values"],
                        sort_keys=True,
                    ),
                }
            )
    return rows


def main(*, refresh_extended: bool = True) -> None:
    ARTIFACTS.mkdir(parents=True, exist_ok=True)
    parameters = ElectrochemicalParameters()
    report_path = ARTIFACTS / "electrochemical_model_discrimination.json"
    prior_report = (
        json.loads(report_path.read_text(encoding="utf-8"))
        if report_path.exists()
        else {}
    )

    fits, _ = fit_controller_competitors(
        parameters,
        deterministic_starts=COMPARISON_DETERMINISTIC_STARTS,
        global_samples=COMPARISON_GLOBAL_SAMPLES,
        max_nfev=COMPARISON_MAX_NFEV,
    )
    print("[stage 1/6] fit_controller_competitors complete", file=sys.stderr, flush=True)
    heldout_rows, traces = evaluate_heldout_discrimination(fits, parameters)
    comparison = _controller_comparison_summary(fits, heldout_rows)
    convergence, convergence_rows = comparison_metric_convergence(
        fits,
        parameters,
    )
    unknown_q0_report, unknown_q0_rows = evaluate_unknown_initial_mode_heldout(
        fits,
        parameters,
    )
    print("[stage 2/6] heldout + convergence + unknown_q0 complete", file=sys.stderr, flush=True)
    cross_recovery_report, cross_recovery_rows = (
        cross_recovery_confusion_matrix(
            parameters,
            deterministic_starts=3,
            global_samples=COMPARISON_GLOBAL_SAMPLES,
            max_nfev=COMPARISON_MAX_NFEV,
            precomputed_relay=(fits, heldout_rows),
        )
    )
    print("[stage 3/6] 3x3 cross_recovery complete", file=sys.stderr, flush=True)
    if refresh_extended:
        identifiability = multiscale_identifiability(parameters)
        conditional_identifiability = conditional_coefficient_identifiability(
            parameters
        )
        print("[stage 4/6] identifiability complete", file=sys.stderr, flush=True)
        recovery, recovery_rows, replicate_correlations = (
            noisy_parameter_recovery(parameters)
        )
        print("[stage 5/6] 10-replicate noisy_parameter_recovery complete", file=sys.stderr, flush=True)
        structural_rows = structural_choice_sensitivity(parameters)
        print("[stage 6/6] structural_choice_sensitivity complete", file=sys.stderr, flush=True)
    else:
        identifiability = prior_report.get("multiscale_identifiability", {})
        conditional_identifiability = prior_report.get(
            "conditional_coefficient_identifiability",
            {},
        )
        recovery = prior_report.get("noisy_parameter_recovery", {})
        replicate_correlations = prior_report.get(
            "strongest_replicate_correlations",
            prior_report.get("strongest_bootstrap_correlations", []),
        )
        recovery_rows = []
        structural_rows = []
    ablation = _write_single_threshold_ablation(fits)

    _write_csv(
        ARTIFACTS / "electrochemical_controller_comparison.csv",
        comparison,
    )
    _write_csv(
        ARTIFACTS / "electrochemical_heldout_protocol_scores.csv",
        heldout_rows,
    )
    _write_csv(
        ARTIFACTS / "electrochemical_controller_fit_diagnostics.csv",
        _fit_diagnostic_rows(fits),
    )
    _write_csv(
        ARTIFACTS / "electrochemical_comparison_solver_convergence.csv",
        convergence_rows,
    )
    _write_csv(
        ARTIFACTS / "electrochemical_unknown_q0_heldout.csv",
        unknown_q0_rows,
    )
    _write_csv(
        ARTIFACTS / "electrochemical_cross_recovery_matrix.csv",
        cross_recovery_rows,
    )
    _write_heldout_trajectories(traces)
    if refresh_extended:
        _write_csv(
            ARTIFACTS / "electrochemical_parameter_recovery.csv",
            recovery_rows,
        )
        _write_csv(
            ARTIFACTS / "electrochemical_parameter_correlations.csv",
            replicate_correlations,
        )
        _write_csv(
            ARTIFACTS / "electrochemical_structural_sensitivity.csv",
            structural_rows,
        )
        (
            ARTIFACTS / "electrochemical_multiscale_identifiability.json"
        ).write_text(
            json.dumps(
                {
                    "multiscale_local_sensitivity": identifiability,
                    "conditional_coefficient_identifiability": (
                        conditional_identifiability
                    ),
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )

    winner = comparison[0]
    best_competitor = min(
        (
            row
            for row in comparison
            if row["controller_kind"] != "two_threshold_relay"
        ),
        key=lambda row: float(row["total_heldout_gaussian_nll"]),
    )
    delta_nll = float(
        best_competitor["total_heldout_gaussian_nll"]
        - winner["total_heldout_gaussian_nll"]
    )
    report = {
        "analysis": "electrochemical-model-discrimination-v2",
        "status": "synthetic-mechanism-discrimination-not-biological-validation",
        "extended_identifiability_outputs_refreshed_in_this_run": (
            refresh_extended
        ),
        "synthetic_truth": "two_threshold_relay",
        "fixed_structural_scenario": {
            "basal_pump_fraction": parameters.basal_pump_fraction,
            "basal_fraction_fitted": False,
            "normalized_source_law": (
                "b0 + (1-b0) q (1 + k_c s_c)"
            ),
        },
        "calibration_protocols": [
            "comparison_leak_pulse",
            "comparison_source_pulse",
        ],
        "calibration_design": {
            "duration_cycles_per_protocol": 1,
            "sample_times_per_observable_per_protocol": 32,
            "conditioned_on_observed_initial_states": True,
            "conditioned_on_observed_initial_controller_state": True,
            "oracle_starts_used": False,
            "optimizer_pipeline": "two_stage_de_nelder_mead_powell_trf_exact_dop853",
            "global_lhs_samples_per_family": COMPARISON_GLOBAL_SAMPLES,
            "deterministic_starts_per_family": COMPARISON_DETERMINISTIC_STARTS,
            "maximum_function_evaluations_per_start": COMPARISON_MAX_NFEV,
            "parameter_bounds": "broad phenomenological ranges; stored per family",
        },
        "heldout_protocols": list(HELDOUT_PROTOCOLS),
        "observation_noise_model": {
            "delta_psi_sd_v": 0.002,
            "delta_pH_sd": 0.020,
            "independent_gaussian": True,
        },
        "ranked_controller_families": list(RANKED_CONTROLLER_KINDS),
        "controller_fits": fits,
        "controller_comparison": comparison,
        "primary_ranking_metric": (
            "total held-out observation-level Gaussian negative log likelihood"
        ),
        "secondary_metric": "mean held-out trajectory NRMSE",
        "event_metrics_role": "diagnostic only; excluded from ranking",
        "heldout_protocol_scores": heldout_rows,
        "comparison_solver_convergence": convergence,
        "unknown_initial_mode_heldout": unknown_q0_report,
        "symmetric_cross_recovery": cross_recovery_report,
        "single_threshold_ablation": ablation,
        "multiscale_identifiability": identifiability,
        "conditional_coefficient_identifiability": conditional_identifiability,
        "noisy_parameter_recovery": recovery,
        "strongest_replicate_correlations": replicate_correlations[:8],
        "structural_choice_sensitivity": (
            {
                "scenario_count": len(
                    {row["structural_choice"] for row in structural_rows}
                ),
                "protocol_count": len(
                    {row["protocol"] for row in structural_rows}
                ),
                "maximum_trajectory_nrmse": float(
                    max(row["trajectory_nrmse"] for row in structural_rows)
                ),
            }
            if structural_rows
            else prior_report.get("structural_choice_sensitivity", {})
        ),
        "synthetic_discrimination_result": {
            "heldout_winner": winner["controller_kind"],
            "best_nonrelay_competitor": best_competitor["controller_kind"],
            "best_nonrelay_minus_relay_total_nll": delta_nll,
            "best_nonrelay_minus_relay_nll_per_observation": float(
                delta_nll / winner["heldout_observation_count"]
            ),
            "relay_recovered_under_correctly_specified_synthetic_truth": bool(
                winner["controller_kind"] == "two_threshold_relay"
            ),
        },
        "claim_boundary": (
            "Recovery of the generating relay from synthetic data shows only "
            "that the compact, observed-initial-state-conditional protocol "
            "panel is computationally discriminating under the assumed plant, "
            "fixed b0=0.05, and Gaussian noise model. The full-rank conditional "
            "regressions give coefficient uniqueness only when q(t), "
            "the programs, fPsi, V0, and pump-reversal PMF are known and both "
            "crossings occur. This is not evidence that the relay exists "
            "biologically; experimental data and a formal structural-"
            "identifiability analysis under partial observation remain necessary."
        ),
    }
    (ARTIFACTS / "electrochemical_model_discrimination.json").write_text(
        json.dumps(report, indent=2) + "\n",
        encoding="utf-8",
    )
    print(
        json.dumps(
            {
                "winner": winner,
                "best_competitor": best_competitor,
                "best_nonrelay_minus_relay_total_nll": delta_nll,
                "comparison_solver_convergence": convergence,
                "unknown_initial_mode_heldout": {
                    "known_q0_winner": unknown_q0_report["known_q0_winner"],
                    "misspecified_q0_winner": unknown_q0_report["misspecified_q0_winner"],
                    "marginalized_q0_winner": unknown_q0_report["marginalized_q0_winner"],
                    "prefix_selected_q0_winner": unknown_q0_report["prefix_selected_q0_winner"],
                },
                "symmetric_cross_recovery": {
                    "winners_by_truth": cross_recovery_report.get("winners_by_truth", {}),
                    "diagonal_recovery_count": cross_recovery_report.get("diagonal_recovery_count", 0),
                    "relay_false_positive_count": cross_recovery_report.get("relay_false_positive_count", 0),
                },
                "recovery": recovery,
                "single_threshold_ablation": ablation,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=(
            "Regenerate controller discrimination, identifiability, recovery, "
            "and structural-sensitivity artifacts."
        )
    )
    parser.add_argument(
        "--reuse-extended",
        action="store_true",
        help=(
            "Reuse the existing extended identifiability/recovery blocks while "
            "rerunning controller fits. The default is a complete refresh."
        ),
    )
    args = parser.parse_args()
    main(refresh_extended=not args.reuse_extended)
