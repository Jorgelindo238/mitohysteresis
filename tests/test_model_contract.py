from dataclasses import replace

import numpy as np

from src.model_circuit import CircuitParameters, MitochondrialCircuitModel
from src.simulation_circuit import _build_result, simulate_to_periodic_cycle


def periodic_result(sigma: float = 0.0, regime: str = "healthy", **model_kwargs):
    model = MitochondrialCircuitModel(sigma=sigma, **model_kwargs)
    return simulate_to_periodic_cycle(model, y0=model.get_initial_conditions(regime))


def test_model_has_exactly_five_integrated_states():
    model = MitochondrialCircuitModel()
    y0 = model.get_initial_conditions("healthy")
    assert y0.shape == (5,)
    assert model.STATE_NAMES == ("delta_psi", "delta_pH", "geometry", "rho", "override")


def test_geometry_reference_is_independent_of_stress():
    model = MitochondrialCircuitModel()
    for time in np.linspace(0.0, 24.0, 9):
        assert model.compute_geometry_objective(time, 0.0) == model.compute_geometry_objective(time, 2.0)


def test_delta_p_and_h_definitions_are_preserved():
    model = MitochondrialCircuitModel(CircuitParameters(beta_pH=1.25))
    delta_p = model.compute_proton_motive_force(150.0, 20.0)
    assert delta_p == 175.0
    np.testing.assert_allclose(model.compute_horsepower(delta_p, 150.0), 175.0 / (150.0 + model.params.epsilon))


def test_result_builder_preserves_raw_solver_states():
    model = MitochondrialCircuitModel()
    t = np.array([0.0, 1.0])
    y = np.array(
        [
            [158.0, 157.0],
            [22.0, 21.5],
            [0.88, 0.84],
            [0.07, 0.08],
            [0.01, 0.02],
        ]
    )
    result = _build_result(model, t, y)
    np.testing.assert_array_equal(result.y, y)


def test_healthy_reference_is_bounded_and_phase_closed():
    result = periodic_result()
    report = result.check_periodicity()
    assert report["passed"]
    assert report["evaluated_vars"] == list(result.model.STATE_NAMES)
    assert 150.0 < result.delta_psi.mean() < 175.0
    assert 18.0 < result.delta_pH.mean() < 26.0
    assert 175.0 < result.delta_p.mean() < 195.0
    assert result.override.mean() < 0.02


def test_override_branch_is_impaired_but_not_depolarized_to_zero():
    result = periodic_result(sigma=1.0, regime="high_override")
    assert result.override.mean() > 0.9
    assert 90.0 < result.delta_p.mean() < 150.0
    assert result.geometry.mean() > result.model.params.geometry_min + 0.20
    assert result.oxidative_fraction.mean() < 0.20


def test_same_stress_supports_two_phase_closed_branches():
    low = periodic_result(sigma=0.2, regime="healthy")
    high = periodic_result(sigma=0.2, regime="high_override")
    assert low.override.mean() < 0.05
    assert high.override.mean() > 0.80
    assert low.delta_p.mean() - high.delta_p.mean() > 40.0
    assert low.check_periodicity()["passed"] and high.check_periodicity()["passed"]


def test_self_feedback_is_required_for_branch_coexistence():
    params = replace(CircuitParameters(), override_self_feedback=0.0)
    model_low = MitochondrialCircuitModel(params, sigma=0.2)
    model_high = MitochondrialCircuitModel(params, sigma=0.2)
    low = simulate_to_periodic_cycle(model_low, y0=model_low.get_initial_conditions("healthy"))
    high = simulate_to_periodic_cycle(model_high, y0=model_high.get_initial_conditions("high_override"))
    assert abs(low.override.mean() - high.override.mean()) < 0.02


def test_outer_loop_reduces_geometry_tracking_error_before_switching():
    closed = periodic_result(sigma=0.6, outer_loop_enabled=True)
    open_outer = periodic_result(sigma=0.6, outer_loop_enabled=False)
    assert np.sqrt(np.mean(closed.geometry_error**2)) < np.sqrt(np.mean(open_outer.geometry_error**2))
