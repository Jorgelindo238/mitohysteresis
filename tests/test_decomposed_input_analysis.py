from pathlib import Path

import pytest

from analysis.decomposed_input_analysis import (
    AXIS_SPECIFICATIONS,
    detect_transition_brackets,
    disturbance_for_axis,
    match_paths,
    refined_grid,
    run_analysis,
)


@pytest.mark.parametrize(
    ("axis", "field"),
    [
        ("u_R", "respiratory_loss"),
        ("u_L", "proton_leak"),
        ("u_D", "impairment"),
        ("u_S", "selector_bias"),
        ("u_K", "gain_schedule"),
    ],
)
def test_disturbance_axis_activates_exactly_one_coordinate(axis, field):
    inputs = disturbance_for_axis(axis, 0.4).to_dict()
    assert inputs[field] == pytest.approx(0.4)
    assert sum(value != 0.0 for value in inputs.values()) == 1


def test_matched_path_criterion_requires_both_strict_gaps():
    common = {
        "axis": "u_R",
        "axis_label": "respiratory loss",
        "intervention_facing": True,
        "calibration_status": "uncalibrated_normalized_coordinate",
        "experimentally_operational": False,
        "axis_value": 0.5,
        "grid_resolution": "coarse",
        "G_mean": 0.8,
        "pump_saturation_any_fraction": 0.0,
        "cycles_to_close": 5,
        "periodic": True,
    }
    ascending = [{**common, "W_mean": 0.1, "P_mean_mV": 180.0}]
    descending = [{**common, "W_mean": 0.7, "P_mean_mV": 150.0}]
    row = match_paths(ascending, descending)[0]
    assert row["W_gap"] == pytest.approx(0.6)
    assert row["P_gap_mV"] == pytest.approx(30.0)
    assert row["operational_two_response_criterion_met"]

    descending[0]["P_mean_mV"] = 160.0
    strict_boundary = match_paths(ascending, descending)[0]
    assert strict_boundary["P_gap_mV"] == pytest.approx(20.0)
    assert not strict_boundary["operational_two_response_criterion_met"]


def test_transition_detection_and_refinement_are_prespecified():
    base = {
        "axis": "u_R",
        "axis_label": "respiratory loss",
        "intervention_facing": True,
        "calibration_status": "uncalibrated_normalized_coordinate",
        "experimentally_operational": False,
        "grid_resolution": "coarse",
        "G_mean": 0.8,
        "pump_saturation_any_fraction": 0.0,
        "cycles_to_close": 5,
        "periodic": True,
    }
    ascending = [
        {**base, "axis_value": 0.0, "W_mean": 0.1, "P_mean_mV": 180.0},
        {**base, "axis_value": 0.1, "W_mean": 0.9, "P_mean_mV": 120.0},
    ]
    descending = [
        {**base, "axis_value": 0.1, "W_mean": 0.9, "P_mean_mV": 120.0},
        {**base, "axis_value": 0.0, "W_mean": 0.8, "P_mean_mV": 130.0},
    ]
    matched = match_paths(ascending, descending)
    brackets = detect_transition_brackets(ascending, descending, matched)
    assert brackets == [
        {
            "lower": 0.0,
            "upper": 0.1,
            "reasons": [
                "ascending_W_crossing",
                "operational_two_response_indicator_change",
            ],
        }
    ]
    assert refined_grid([0.0, 0.1], brackets) == [
        0.0,
        0.025,
        0.05,
        0.075,
        0.1,
    ]


def test_small_phase_closed_analysis_writes_machine_readable_artifacts(tmp_path: Path):
    payload = run_analysis(
        axes=("u_K",),
        artifact_dir=tmp_path,
        axis_min=0.0,
        axis_max=0.1,
        coarse_step=0.1,
        refinement_step=0.025,
        perform_floquet=False,
    )
    summary = payload["axes"]["u_K"]
    assert summary["all_path_points_phase_closed"]
    assert summary["n_phase_closed_path_points"] >= 4
    assert set(AXIS_SPECIFICATIONS) == {"u_R", "u_L", "u_D", "u_S", "u_K"}
    assert (tmp_path / "decomposed_input_paths.csv").is_file()
    assert (tmp_path / "decomposed_input_matched_comparisons.csv").is_file()
    assert (tmp_path / "decomposed_input_analysis.json").is_file()
