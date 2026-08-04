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
    event_table,
    multiscale_identifiability,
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
    assert report["calibration_design"]["maximum_function_evaluations_per_start"] == 120
    assert all(
        fit["optimizer_success"] for fit in report["controller_fits"].values()
    )
    assert report["comparison_solver_convergence"][
        "ranking_stable_across_all_configurations"
    ]
    assert report["single_threshold_ablation"][
        "single_threshold_is_memoryless"
    ]
    assert not report["single_threshold_ablation"]["ranked_candidate"]
    assert report["noisy_parameter_recovery"]["replicates"] >= 8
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
