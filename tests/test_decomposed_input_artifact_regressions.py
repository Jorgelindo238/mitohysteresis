import csv
import json
from pathlib import Path

import pytest


REPO_ROOT = Path(__file__).resolve().parents[1]
ARTIFACTS = REPO_ROOT / "artifacts"


def _json(name: str):
    return json.loads((ARTIFACTS / name).read_text(encoding="utf-8"))


def _csv(name: str):
    with (ARTIFACTS / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def test_u_d_artifact_reports_retention_without_closed_ascending_loop():
    report = _json("decomposed_input_analysis.json")
    u_d = report["axes"]["u_D"]
    assert u_d["intervention_facing"]
    assert u_d["calibration_status"] == "uncalibrated_normalized_coordinate"
    assert not u_d["experimentally_operational"]
    assert not u_d["ascending_switch_observed"]
    assert u_d["descending_switch_observed"]
    assert not u_d["closed_loop_observed"]
    assert u_d["upper_boundary_censored"]
    assert u_d["final_transition_brackets"] == [
        {
            "lower": 1.6,
            "upper": 1.625,
            "reasons": [
                "descending_W_crossing",
                "operational_two_response_indicator_change",
            ],
        }
    ]
    saturation = u_d["qualified_high_branch_saturation"]
    assert saturation["fully_saturated_at_every_qualified_value"]
    assert saturation["minimum_pump_saturation_any_fraction"] == 1.0


def test_u_d_same_input_pair_is_operational_and_locally_stable():
    check = _json("decomposed_input_analysis.json")["axes"]["u_D"][
        "same_input_seed_and_floquet_check"
    ]
    assert check["axis_value"] == pytest.approx(1.9)
    assert check["operational_two_response_criterion_met"]
    assert check["W_gap"] > 0.5
    assert check["P_gap_mV"] > 20.0
    for branch in ("low_seed_response", "high_seed_response"):
        floquet = check["floquet"][branch]
        assert floquet["stable"]
        assert floquet["spectral_radius"] < 1.0
        assert floquet["scaled_map_residual_max"] < 1e-7


def test_decomposed_json_csv_and_boundary_censoring_are_consistent():
    report = _json("decomposed_input_analysis.json")
    u_d = report["axes"]["u_D"]
    matched = [
        row
        for row in _csv("decomposed_input_matched_comparisons.csv")
        if row["axis"] == "u_D"
    ]
    qualified = [
        float(row["axis_value"])
        for row in matched
        if row["operational_two_response_criterion_met"] == "True"
    ]
    assert qualified == u_d["qualified_axis_values"]
    assert max(qualified) == pytest.approx(u_d["axis_range"][1])
    assert u_d["upper_boundary_censored"] == (
        max(qualified) == u_d["axis_range"][1]
    )

    paths = [
        row
        for row in _csv("decomposed_input_paths.csv")
        if row["axis"] == "u_D"
    ]
    assert paths
    for row in paths:
        vector = [
            float(row["input_u_R"]),
            float(row["input_u_L"]),
            float(row["input_u_D"]),
            float(row["input_u_S"]),
            float(row["input_u_K"]),
        ]
        assert vector[0] == vector[1] == vector[3] == vector[4] == 0.0
        assert vector[2] == pytest.approx(float(row["axis_value"]))
        assert float(row["endpoint_closure_normalized_to_tolerance"]) < 1.0
        assert float(row["trajectory_closure_normalized_to_tolerance"]) < 1.0


def test_actuator_followup_distinguishes_smoothing_from_added_capacity():
    report = _json("decomposed_input_actuator_sensitivity.json")
    configurations = {
        row["configuration"]: row for row in report["configurations"]
    }
    for width in ("0p025", "0p050", "0p100"):
        row = configurations[f"smooth_clip_1p00_width_{width}"]
        assert row["operational_two_response_criterion_met"]
        assert row["both_floquet_stable"]
    assert configurations["base_hard_clip_1p00"][
        "operational_two_response_criterion_met"
    ]
    assert not configurations["hard_clip_1p50_unscaled_capacity"][
        "operational_two_response_criterion_met"
    ]

    branches = _csv("decomposed_input_actuator_sensitivity.csv")
    base_high = next(
        row
        for row in branches
        if row["configuration"] == "base_hard_clip_1p00"
        and row["branch_seed"] == "high_override"
    )
    assert float(base_high["actual_hard_upper_saturation_fraction"]) == 1.0
    expanded_high = next(
        row
        for row in branches
        if row["configuration"] == "hard_clip_1p50_unscaled_capacity"
        and row["branch_seed"] == "high_override"
    )
    assert float(expanded_high["normalized_maximum_pump_flux_authority"]) == 1.5
    assert float(expanded_high["configured_upper_margin_min"]) > 0.0


def test_accessibility_and_two_solver_artifacts_support_scoped_claim():
    accessibility = _json("decomposed_input_accessibility.json")
    rows = _csv("decomposed_input_accessibility.csv")
    assert accessibility["n_protocols"] == 48 == len(rows)
    assert accessibility["n_high_response_reached"] == 0
    assert accessibility["n_transient_W_above_0p5"] == 0
    assert not accessibility["high_response_reached_by_any_tested_protocol"]
    assert all(row["high_response_reached"] == "False" for row in rows)
    assert accessibility["maximum_transient_W"] == pytest.approx(
        max(float(row["transient_W_max"]) for row in rows)
    )

    solvers = _json("decomposed_input_solver_crosscheck.json")
    assert solvers["agreement_within_tolerances"]
    assert solvers["both_solvers_retain_operational_pair"]
    assert solvers["solvers"]["RK45"]["responses"]["pair"][
        "operational_two_response_criterion_met"
    ]
    assert solvers["solvers"]["DOP853"]["responses"]["pair"][
        "operational_two_response_criterion_met"
    ]
