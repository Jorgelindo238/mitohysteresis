from types import SimpleNamespace

import numpy as np
import pytest

from analysis.remediation_analyses import (
    ActuatorSensitivityModel,
    OPERATIONAL_P_GAP_MV,
    OPERATIONAL_W_GAP,
    _parameters_with_zeros,
    actuator_sensitivity_specifications,
    loop_intervention_specifications,
    multistart_seed_library,
    phase_closed_dynamics,
    smooth_clip,
    summarize_multistart_group,
)
from src.model_circuit import MitochondrialCircuitModel


def test_smooth_clip_is_bounded_monotone_and_has_unit_interior_gain():
    values = np.linspace(-2.0, 3.0, 1001)
    mapped = np.array([smooth_clip(value, 0.0, 1.0, 0.05) for value in values])
    assert np.all(np.diff(mapped) >= -1e-14)
    assert mapped[0] >= -1e-14
    assert mapped[-1] <= 1.0 + 1e-14
    step = 1e-5
    slope = (
        smooth_clip(0.5 + step, 0.0, 1.0, 0.05)
        - smooth_clip(0.5 - step, 0.0, 1.0, 0.05)
    ) / (2.0 * step)
    assert slope == pytest.approx(1.0, rel=2e-3)


def test_nominal_analysis_actuator_reproduces_base_control_layer():
    state = np.array([150.0, 0.32, 0.75, 0.20, 0.40])
    base = MitochondrialCircuitModel(sigma=0.2)
    sensitivity = ActuatorSensitivityModel(
        sigma=0.2,
        actuator_kind="hard_clip",
        actuator_upper_bound=1.0,
    )
    keys = (
        "pump_raw",
        "pump_command",
        "pump_flux",
        "net_proton_flux",
        "delta_psi_rate",
        "delta_pH_rate",
        "h_rate",
    )
    for time_h in (0.0, 7.0, 18.0):
        expected = base.compute_control_layer(time_h, state)
        observed = sensitivity.compute_control_layer(time_h, state)
        for key in keys:
            assert observed[key] == pytest.approx(expected[key], rel=1e-13, abs=1e-13)


def test_prespecified_loop_decomposition_covers_all_required_paths():
    specifications = loop_intervention_specifications()
    assert {
        "geometry_to_physics_removed",
        "geometry_to_controller_removed",
        "geometry_to_selector_and_morphology_removed",
        "all_geometry_mediated_paths_removed",
        "proton_deficit_to_W_removed",
        "impairment_to_W_removed",
        "selector_self_feedback_removed",
    }.issubset(specifications)
    for specification in specifications.values():
        params = _parameters_with_zeros(tuple(specification["zero_parameters"]))
        for parameter in specification["zero_parameters"]:
            assert getattr(params, parameter) == 0.0


def test_multistart_seed_library_is_deterministic_and_five_dimensional():
    low = SimpleNamespace(y=np.array([[170.0], [0.35], [0.82], [0.08], [0.01]]))
    high = SimpleNamespace(y=np.array([[110.0], [0.20], [0.56], [0.30], [0.95]]))
    references = {"low_W_high_P": low, "high_W_low_P": high}
    first = multistart_seed_library(
        references, n_latin_hypercube=5, random_seed=17
    )
    second = multistart_seed_library(
        references, n_latin_hypercube=5, random_seed=17
    )
    assert [seed["seed_label"] for seed in first] == [
        seed["seed_label"] for seed in second
    ]
    for left, right in zip(first, second):
        np.testing.assert_array_equal(left["state"], right["state"])
        assert np.asarray(left["state"]).shape == (5,)


def test_multistart_summary_uses_declared_operational_gaps_without_necessity_claim():
    common = {
        "periodic": True,
        "pump_saturation_high_fraction": 0.0,
        "geometry_mean": 0.8,
        "phase0_delta_pH_pH_units": 0.3,
        "phase0_G_dimensionless": 0.8,
        "phase0_rho_dimensionless": 0.1,
    }
    rows = [
        {
            **common,
            "seed_label": "coexistence_low_phase0",
            "branch_outcome": "low_W_high_P_like",
            "override_mean": 0.01,
            "delta_p_mean": 180.0,
            "phase0_V_mV": 160.0,
            "phase0_W_dimensionless": 0.01,
        },
        {
            **common,
            "seed_label": "coexistence_high_phase0",
            "branch_outcome": "high_W_low_P_like",
            "override_mean": 0.95,
            "delta_p_mean": 120.0,
            "phase0_V_mV": 105.0,
            "phase0_W_dimensionless": 0.95,
        },
    ]
    report = summarize_multistart_group(rows)
    assert report["override_mean_gap"] >= OPERATIONAL_W_GAP
    assert report["delta_p_mean_gap_mV"] >= OPERATIONAL_P_GAP_MV
    assert report[
        "standard_branch_seed_operational_two_response_criterion_met"
    ]
    assert "does not establish global necessity" in report["interpretation_guard"]


def test_smooth_actuator_preserves_two_tested_recurring_responses_at_sigma_0p2():
    summaries = []
    for regime in ("low_override", "high_override"):
        model = ActuatorSensitivityModel(
            sigma=0.2,
            actuator_kind="smooth_clip",
            actuator_upper_bound=1.0,
            smooth_width=0.05,
        )
        result = phase_closed_dynamics(
            model,
            y0=model.get_initial_conditions(regime),
        )
        assert result.check_periodicity()["passed"]
        summaries.append(result.cycle_summary())
    assert (
        abs(summaries[0]["override_mean"] - summaries[1]["override_mean"])
        >= OPERATIONAL_W_GAP
    )
    assert (
        abs(summaries[0]["delta_p_mean"] - summaries[1]["delta_p_mean"])
        >= OPERATIONAL_P_GAP_MV
    )


def test_actuator_sensitivity_includes_smooth_and_capacity_preserving_cases():
    specifications = actuator_sensitivity_specifications()
    assert any(
        specification["actuator_kind"] == "smooth_clip"
        for specification in specifications.values()
    )
    assert any(
        specification["preserve_capacity"]
        and specification["upper_bound"] > 1.0
        for specification in specifications.values()
    )
