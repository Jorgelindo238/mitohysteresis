import csv
import json
from pathlib import Path

import numpy as np

from analysis.electrochemical_model_discrimination import (
    CONTROLLER_KINDS,
    DIAGNOSTIC_CONTROLLER_KINDS,
    PLANT_FIT_PARAMETER_NAMES,
    RANKED_CONTROLLER_KINDS,
    ControllerSettings,
    conditional_coefficient_identifiability,
    cross_recovery_confusion_matrix,
    evaluate_heldout_discrimination,
    evaluate_unknown_initial_mode_heldout,
    event_table,
    fit_controller_competitors,
    multiscale_identifiability,
    noisy_parameter_recovery,
    protocol_scales,
    simulate_competitor,
)
from src.electrochemical_hysteresis import ElectrochemicalParameters


ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "artifacts" / "electrochemical_model_discrimination.json"


def test_all_competitor_models_share_a_finite_electrochemical_plant():
    parameters = ElectrochemicalParameters()
    for kind in CONTROLLER_KINDS:
        result = simulate_competitor(
            parameters,
            controller_kind=kind,
            cycles=2,
            steps_per_cycle=180,
        )
        reconstructed = (
            result["delta_psi"]
            + parameters.z_t_v_per_ph * result["delta_pH"]
        )
        assert np.all(np.isfinite(result["delta_p"]))
        assert np.allclose(result["delta_p"], reconstructed)
        assert np.all((0.0 <= result["command"]) & (result["command"] <= 1.0))
        assert result["solver_method"][0] == "DOP853"
        assert result["solver_relative_tolerance"][0] <= 1e-9


def test_small_basal_source_is_a_structural_alternative_not_a_new_controller():
    parameters = ElectrochemicalParameters()
    without_basal = simulate_competitor(
        parameters,
        controller_kind="two_threshold_relay",
        controller_settings=ControllerSettings(center_v=0.01, width_v=0.005),
        flux_law="basal_source_zero",
        cycles=1,
        steps_per_cycle=80,
        initial_command=0.0,
    )
    with_basal = simulate_competitor(
        parameters,
        controller_kind="two_threshold_relay",
        controller_settings=ControllerSettings(center_v=0.01, width_v=0.005),
        flux_law="linear",
        cycles=1,
        steps_per_cycle=80,
        initial_command=0.0,
    )
    assert without_basal["command"][0] == with_basal["command"][0] == 0.0
    assert with_basal["pump_flux_equivalent"][0] > 0.0
    assert without_basal["pump_flux_equivalent"][0] == 0.0

    larger_residual_terms = []
    for flux_law in ("basal_source_010", "basal_source_025", "basal_source_050"):
        result = simulate_competitor(
            parameters,
            controller_kind="two_threshold_relay",
            controller_settings=ControllerSettings(center_v=0.01, width_v=0.005),
            flux_law=flux_law,
            cycles=1,
            steps_per_cycle=80,
            initial_command=0.0,
        )
        larger_residual_terms.append(result["pump_flux_equivalent"][0])
    assert np.all(np.diff(larger_residual_terms) > 0.0)


def test_single_threshold_ablation_is_regularized_and_not_ranked():
    settings = ControllerSettings(center_v=0.1725)
    result = simulate_competitor(
        controller_kind="single_threshold_ablation",
        controller_settings=settings,
        cycles=2,
        steps_per_cycle=240,
    )
    assert "single_threshold_ablation" in DIAGNOSTIC_CONTROLLER_KINDS
    assert "single_threshold_ablation" not in RANKED_CONTROLLER_KINDS
    assert np.any((result["command"] > 0.0) & (result["command"] < 1.0))
    assert len(event_table(result)) > 0


def test_protocol_panel_contains_true_withdrawal_and_unseen_triangular_forcing():
    assert protocol_scales("comparison_source_pulse", 0.5)[0] < 1.0
    assert protocol_scales("comparison_source_pulse", 0.9) == (1.0, 1.0, 1.0)
    descending = protocol_scales("heldout_source_triangle", 3.0)[0]
    ascending = protocol_scales("heldout_source_triangle", 4.0)[0]
    assert np.isclose(descending, ascending)
    assert descending < 1.0


def test_multiscale_sensitivity_reports_all_seven_parameters_and_scales():
    report = multiscale_identifiability(
        fractions=(0.010,),
        steps_per_cycle=48,
        cycles=2,
        sample_count=6,
    )
    assert len(report["parameter_names"]) == 7
    assert len(report["scales"]) == 1
    assert all(item["numerical_rank"] <= 7 for item in report["scales"])
    assert "not a proof of structural identifiability" in report["interpretation"]


def test_conditional_design_is_full_rank_and_lists_failure_conditions():
    report = conditional_coefficient_identifiability(
        steps_per_cycle=72,
        cycles=4,
    )
    assert report["electrical_design"]["rank"] == 4
    assert report["chemical_design"]["rank"] == 4
    assert "b0 + (1-b0) q" in report["electrical_design"]["design_columns"][0]
    assert report["electrical_design"]["root_mean_squared_residual"] < 1e-12
    assert report["chemical_design"]["root_mean_squared_residual"] < 1e-12
    assert np.isclose(
        report["electrical_design"]["inferred_parameters"]["storage_time"],
        ElectrochemicalParameters().electrical_storage_time,
    )
    assert np.isclose(
        report["chemical_design"]["inferred_parameters"]["storage_time"],
        ElectrochemicalParameters().chemical_storage_time,
    )
    assert report["threshold_event_values"]["both_thresholds_observed"]
    assert len(report["failure_cases"]) >= 5
    assert "not a structural-identifiability proof" in report["interpretation"]


def test_generated_discrimination_artifact_preserves_claim_boundary():
    report = json.loads(REPORT.read_text(encoding="utf-8"))
    assert report["status"] == (
        "synthetic-mechanism-discrimination-not-biological-validation"
    )
    assert len(report["controller_comparison"]) == 3
    assert {
        row["controller_kind"] for row in report["controller_comparison"]
    } == set(RANKED_CONTROLLER_KINDS)
    assert report["primary_ranking_metric"].startswith(
        "total held-out observation-level Gaussian"
    )
    assert report["event_metrics_role"].startswith("diagnostic only")
    assert all(
        "combined_heldout_score" not in row
        for row in report["heldout_protocol_scores"]
    )
    assert all(
        set(fit["fitted_plant_parameters"]) == set(PLANT_FIT_PARAMETER_NAMES)
        for fit in report["controller_fits"].values()
    )
    assert all(
        len(fit["deterministic_multistart"]) == 5
        for fit in report["controller_fits"].values()
    )
    assert report["calibration_design"]["deterministic_starts_per_family"] == 5
    assert report["calibration_design"]["oracle_starts_used"] is False
    assert all(
        fit["optimizer_success"] for fit in report["controller_fits"].values()
    )
    assert all(
        all(not start["oracle_initialized"] for start in fit["deterministic_multistart"])
        for fit in report["controller_fits"].values()
    )
    assert report["comparison_solver_convergence"][
        "ranking_stable_across_all_configurations"
    ]
    assert report["single_threshold_ablation"][
        "single_threshold_is_memoryless"
    ]
    assert not report["single_threshold_ablation"]["ranked_candidate"]
    recovery = report["noisy_parameter_recovery"]
    assert recovery["replicates"] == 10
    assert recovery["noise_floor_converged_count"] == recovery["replicates"]
    assert recovery["max_weighted_mean_squared_residual"] < 2.0
    assert recovery["median_weighted_mean_squared_residual"] < 1.5
    recovery_csv_rows = list(
        csv.DictReader(
            (ROOT / "artifacts" / "electrochemical_parameter_recovery.csv").open(
                encoding="utf-8", newline=""
            )
        )
    )
    assert len(recovery_csv_rows) == 70
    assert all(
        float(row["weighted_mean_squared_residual"]) < 2.0
        and row["noise_floor_converged"] == "True"
        for row in recovery_csv_rows
    )
    confusion = report["symmetric_cross_recovery"]
    assert confusion["diagonal_recovery_count"] == 3
    assert confusion["relay_false_positive_count"] == 0
    unknown_q0 = report["unknown_initial_mode_heldout"]
    assert unknown_q0["marginalized_q0_winner"] == "two_threshold_relay"
    assert unknown_q0["prefix_selected_q0_winner"] == "two_threshold_relay"
    conditional = report["conditional_coefficient_identifiability"]
    assert conditional["electrical_design"]["rank"] == 4
    assert conditional["chemical_design"]["rank"] == 4
    assert report["fixed_structural_scenario"]["basal_pump_fraction"] == 0.05
    structural_rows = {
        row["structural_choice"]
        for row in csv.DictReader(
            (ROOT / "artifacts" / "electrochemical_structural_sensitivity.csv").open(
                encoding="utf-8", newline=""
            )
        )
    }
    assert {"basal_source_025", "basal_source_050"} <= structural_rows
    assert "not evidence" in report["claim_boundary"]


def test_relay_events_are_root_localized_on_the_two_thresholds():
    parameters = ElectrochemicalParameters()
    result = simulate_competitor(
        parameters,
        controller_kind="two_threshold_relay",
        cycles=2,
        steps_per_cycle=80,
    )
    directions = result["event_direction"]
    pmf = result["event_delta_p_v"]
    assert np.any(directions == "rising_off")
    assert np.any(directions == "falling_on")
    assert np.allclose(
        pmf[directions == "rising_off"],
        parameters.hysteresis_off_v,
        atol=2e-10,
    )
    assert np.allclose(
        pmf[directions == "falling_on"],
        parameters.hysteresis_on_v,
        atol=2e-10,
    )


def test_blind_broad_start_fit_recovers_relay_on_calibration_and_heldout():
    parameters = ElectrochemicalParameters()
    report = json.loads(REPORT.read_text(encoding="utf-8"))
    fits = report["controller_fits"]
    for kind in RANKED_CONTROLLER_KINDS:
        assert fits[kind]["optimizer_success"]
        assert fits[kind]["oracle_starts_used"] is False
        assert all(
            not item["oracle_initialized"]
            for item in fits[kind]["deterministic_multistart"]
        )
    relay_cal = float(fits["two_threshold_relay"]["calibration_weighted_rss"])
    assert relay_cal < 200.0
    assert relay_cal < float(
        fits["single_threshold_relaxation"]["calibration_weighted_rss"]
    )
    assert relay_cal < float(
        fits["memoryless_sigmoid"]["calibration_weighted_rss"]
    )

    # Live re-evaluation of the blind-fitted models on held-out protocols.
    heldout_rows, _ = evaluate_heldout_discrimination(
        fits,
        parameters,
        steps_per_cycle=128,
    )
    totals = {
        kind: sum(
            float(row["gaussian_nll"])
            for row in heldout_rows
            if row["controller_kind"] == kind
        )
        for kind in RANKED_CONTROLLER_KINDS
    }
    assert totals["two_threshold_relay"] < totals["single_threshold_relaxation"]
    assert totals["two_threshold_relay"] < totals["memoryless_sigmoid"]


def test_noisy_parameter_recovery_reaches_noise_floor_across_replicates():
    parameters = ElectrochemicalParameters()
    # Live end-to-end blind two-stage recovery check (compact cycles for <30s pytest)
    report, rows, _ = noisy_parameter_recovery(
        parameters,
        replicates=1,
        seed=20260731,
        cycles=3,
        steps_per_cycle=96,
        sample_count=16,
        global_samples=80,
        multistarts=1,
        max_nfev=8,
    )
    assert report["oracle_starts_used"] is False
    assert report["replicates"] == 1
    assert report["optimizer_successes"] == 1
    assert report["noise_floor_converged_count"] == 1
    assert report["max_weighted_mean_squared_residual"] < 2.0
    assert len(rows) == 7
    assert all(row["noise_floor_converged"] for row in rows)


def test_symmetric_cross_recovery_shows_diagonal_dominance_without_relay_bias():
    report = json.loads(REPORT.read_text(encoding="utf-8"))
    confusion = report["symmetric_cross_recovery"]
    assert confusion["oracle_starts_used"] is False
    assert confusion["diagonal_recovery_count"] == 3
    assert confusion["relay_false_positive_count"] == 0
    for truth_kind in RANKED_CONTROLLER_KINDS:
        assert confusion["winners_by_truth"][truth_kind] == truth_kind
    matrix_rows = list(
        csv.DictReader(
            (ROOT / "artifacts" / "electrochemical_cross_recovery_matrix.csv").open(
                encoding="utf-8", newline=""
            )
        )
    )
    assert len(matrix_rows) == 9
    for row in matrix_rows:
        if row["truth_controller_kind"] == row["fitted_controller_kind"]:
            assert int(row["heldout_rank"]) == 1
            assert row["is_winner"] == "True"
        elif row["fitted_controller_kind"] == "two_threshold_relay":
            assert int(row["heldout_rank"]) > 1
            assert row["is_winner"] == "False"


def test_unknown_initial_mode_heldout_rescues_relay_via_marginalization_and_prefix():
    parameters = ElectrochemicalParameters()
    report_json = json.loads(REPORT.read_text(encoding="utf-8"))
    fits = report_json["controller_fits"]
    report, rows = evaluate_unknown_initial_mode_heldout(
        fits,
        parameters,
        steps_per_cycle=128,
    )
    assert len(rows) > 0
    summary = report["summary_by_controller"]
    relay = summary["two_threshold_relay"]
    # Mis-specified q(0) inside the hysteresis band severely hurts the relay,
    # whereas exact marginalization over q(0) in {0, 1} stays within ln(2) per case
    # of knowing q(0) and preserves relay victory over both competitors.
    assert relay["misspecified_q0_total_nll"] > relay["known_q0_total_nll"] + 100.0
    max_marg_overhead = report["inband_case_count"] * np.log(2.0) + 1e-6
    assert (
        relay["marginalized_q0_total_nll"]
        <= relay["known_q0_total_nll"] + max_marg_overhead
    )
    assert report["marginalized_q0_winner"] == "two_threshold_relay"
    assert report["prefix_selected_q0_winner"] == "two_threshold_relay"
