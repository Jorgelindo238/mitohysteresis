from dataclasses import replace

import numpy as np
import pytest

from src.model_circuit import (
    CircuitParameters,
    DisturbanceInputs,
    MitochondrialCircuitModel,
)
from src.simulation_circuit import (
    _build_result,
    simulate,
    simulate_to_periodic_cycle,
)


@pytest.fixture(scope="module")
def healthy_cycle():
    model = MitochondrialCircuitModel(sigma=0.0)
    return simulate_to_periodic_cycle(model, y0=model.get_initial_conditions("reference"))


@pytest.fixture(scope="module")
def low_branch():
    model = MitochondrialCircuitModel(sigma=0.2)
    return simulate_to_periodic_cycle(model, y0=model.get_initial_conditions("low_override"))


@pytest.fixture(scope="module")
def high_branch():
    model = MitochondrialCircuitModel(sigma=0.2)
    return simulate_to_periodic_cycle(model, y0=model.get_initial_conditions("high_override"))


def test_model_has_exactly_five_integrated_states():
    model = MitochondrialCircuitModel()
    initial = model.get_initial_conditions("reference")
    assert initial.shape == (5,)
    assert model.STATE_NAMES == (
        "delta_psi",
        "delta_pH",
        "geometry",
        "rho",
        "override",
    )
    assert model.CANONICAL_STATE_NAMES == (
        "V",
        "delta_pH",
        "geometry",
        "rho",
        "override",
    )


def test_explicit_disturbance_diagonal_recovers_composite_coordinate():
    state = MitochondrialCircuitModel(sigma=0.2).get_initial_conditions("reference")
    legacy = MitochondrialCircuitModel(sigma=0.2)
    explicit = MitochondrialCircuitModel(
        disturbance_inputs=DisturbanceInputs.from_composite(0.2),
    )
    np.testing.assert_allclose(
        legacy.derivatives(3.5, state),
        explicit.derivatives(3.5, state),
        rtol=0.0,
        atol=1e-12,
    )


def test_input_mode_rejects_conflicting_composite_and_decomposed_inputs():
    with pytest.raises(ValueError, match="either a nonzero composite sigma"):
        MitochondrialCircuitModel(
            sigma=0.2,
            disturbance_inputs=DisturbanceInputs(respiratory_loss=0.1),
        )

    model = MitochondrialCircuitModel(
        disturbance_inputs=DisturbanceInputs(proton_leak=0.3)
    )
    assert model.input_mode == "decomposed"
    model.set_composite_input(0.4)
    assert model.input_mode == "composite_diagonal"
    assert model.disturbance_inputs.to_dict() == pytest.approx(
        DisturbanceInputs.from_composite(0.4).to_dict()
    )


def test_disturbance_axes_enter_only_the_declared_direct_pathways():
    state = MitochondrialCircuitModel().get_initial_conditions("reference")
    base = MitochondrialCircuitModel(
        disturbance_inputs=DisturbanceInputs()
    ).compute_control_layer(3.5, state)

    axis_cases = {
        "respiratory_loss": ("redox_availability",),
        "proton_leak": ("leak_flux",),
        "impairment": ("damage_target",),
        "selector_bias": ("override_target",),
        "gain_schedule": ("scheduled_gain",),
    }
    for field, expected_direct_outputs in axis_cases.items():
        inputs = DisturbanceInputs(**{field: 0.4})
        observed = MitochondrialCircuitModel(
            disturbance_inputs=inputs
        ).compute_control_layer(3.5, state)
        for output in expected_direct_outputs:
            assert observed[output] != pytest.approx(base[output])

    exported = MitochondrialCircuitModel(
        disturbance_inputs=DisturbanceInputs(0.1, 0.2, 0.3, 0.4, 0.5)
    ).compute_control_layer(3.5, state)
    assert [exported[f"input_u_{axis}"] for axis in "RLDSK"] == pytest.approx(
        [0.1, 0.2, 0.3, 0.4, 0.5]
    )


def test_geometry_reference_is_independent_of_stress():
    model = MitochondrialCircuitModel()
    for time in np.linspace(0.0, 24.0, 9):
        assert model.compute_geometry_objective(time, 0.0) == pytest.approx(
            model.compute_geometry_objective(time, 2.0)
        )


def test_nernst_conversion_and_signed_pmf_are_consistent():
    model = MitochondrialCircuitModel()
    assert model.params.gamma_pH_mV == pytest.approx(61.5515, abs=1e-3)

    physical_delta_pH = 22.0 / model.params.gamma_pH_mV
    chemical_mV = model.compute_delta_pH_equivalent(physical_delta_pH)
    delta_p = model.compute_proton_motive_force(160.0, physical_delta_pH)
    assert chemical_mV == pytest.approx(22.0)
    assert model.compute_physical_delta_pH(chemical_mV) == pytest.approx(
        physical_delta_pH
    )
    assert delta_p == pytest.approx(182.0)
    assert model.compute_signed_proton_motive_force(
        160.0, physical_delta_pH
    ) == pytest.approx(-182.0)


def test_pmf_to_voltage_magnitude_ratio_and_protonic_head_are_distinct_readouts():
    model = MitochondrialCircuitModel()
    state = model.get_initial_conditions("reference")
    control = model.compute_control_layer(0.0, state)

    expected_ratio = control["delta_p"] / (
        state[model.IDX_PSI] + model.params.epsilon_mV
    )
    expected_head = control["delta_p"] / (
        control["delta_p_setpoint"] + model.params.epsilon_mV
    )
    assert control["h"] == pytest.approx(expected_ratio)
    assert control["pmf_to_voltage_ratio"] == pytest.approx(expected_ratio)
    assert control["protonic_head"] == pytest.approx(expected_head)
    assert control["protonic_head"] != pytest.approx(control["h"])
    assert 0.0 <= control["chemical_fraction"] <= 1.0


def test_regularized_pmf_to_voltage_ratio_is_not_used_as_geometry_feedback():
    """The P/(V+epsilon) readout may be large, but plant dynamics stay bounded."""
    model = MitochondrialCircuitModel()
    state = model.get_initial_conditions("reference")
    state[model.IDX_PSI] = 0.0
    state[model.IDX_DPH] = 0.30
    control = model.compute_control_layer(0.0, state)

    assert control["h"] > 1e6
    assert 0.0 <= control["chemical_fraction"] <= 1.0
    assert model.params.geometry_min <= control["geometry_target"] <= model.params.geometry_max
    assert np.all(np.isfinite(model.derivatives(0.0, state)))


def test_result_builder_preserves_raw_states_and_exports_new_observables():
    model = MitochondrialCircuitModel()
    times = np.array([0.0, 1.0])
    states = np.array(
        [
            [160.0, 159.0],
            [0.3574, 0.3500],
            [0.82, 0.81],
            [0.0677, 0.0700],
            [0.005, 0.006],
        ]
    )
    result = _build_result(model, times, states)
    np.testing.assert_array_equal(result.y, states)
    np.testing.assert_allclose(
        result.delta_pH_eq, result.delta_pH * model.params.gamma_pH_mV
    )
    np.testing.assert_allclose(result.delta_p_signed, -result.delta_p)
    assert result.pump_flux.shape == times.shape
    assert result.net_proton_flux.shape == times.shape
    assert result.area_factor.shape == times.shape
    assert result.protonic_head.shape == times.shape


def test_cycle_average_uses_quadrature_not_sample_mean():
    model = MitochondrialCircuitModel()
    times = np.array([0.0, 0.5, 1.0])
    state = model.get_initial_conditions("reference")
    states = np.repeat(state[:, None], times.size, axis=1)
    result = _build_result(model, times, states)
    periodic_signal = np.array([0.0, 1.0, 0.0])
    assert np.mean(periodic_signal) == pytest.approx(1.0 / 3.0)
    assert result.time_average(periodic_signal) == pytest.approx(0.5)


def test_shared_proton_flux_drives_both_protonic_state_equations():
    model = MitochondrialCircuitModel()
    state = model.get_initial_conditions("reference")
    control = model.compute_control_layer(3.0, state)
    derivative = model.derivatives(3.0, state)

    assert derivative[model.IDX_PSI] == pytest.approx(control["delta_psi_rate"])
    assert (
        derivative[model.IDX_DPH] * model.params.gamma_pH_mV
    ) == pytest.approx(control["delta_pH_eq_rate"])
    assert control["net_proton_flux"] == pytest.approx(
        control["pump_flux"]
        - control["atp_return_flux"]
        - control["leak_flux"]
    )
    assert control["delta_psi_rate"] == pytest.approx(
        control["net_proton_flux"] - control["counterion_flux"]
    )


def test_area_scales_chemical_accumulation_but_cancels_from_voltage_capacitance():
    params = replace(
        CircuitParameters(),
        geometry_area_gain=1.0,
        geometry_volume_gain=0.0,
        geometry_cristae_gain=0.0,
        geometry_leak_gain=0.0,
    )
    model = MitochondrialCircuitModel(
        params,
        outer_loop_enabled=False,
        inner_loop_enabled=False,
        gain_scheduling_enabled=False,
    )
    low_geometry = model.get_initial_conditions("reference")
    high_geometry = low_geometry.copy()
    low_geometry[model.IDX_G] = 0.62
    high_geometry[model.IDX_G] = 1.02

    low = model.compute_control_layer(2.0, low_geometry)
    high = model.compute_control_layer(2.0, high_geometry)
    assert low["area_factor"] < high["area_factor"]
    assert low["delta_psi_rate"] == pytest.approx(high["delta_psi_rate"])
    assert low["delta_pH_eq_rate"] != pytest.approx(high["delta_pH_eq_rate"])


def test_unpowered_system_has_no_hidden_voltage_or_coupling_floor():
    params = replace(
        CircuitParameters(),
        pump_rate_max=0.0,
        atp_return_rate_max=0.0,
        damage_stress_gain=0.0,
        override_stress_gain=0.0,
    )
    assert not hasattr(params, "psi_floor")
    assert not hasattr(params, "pH_floor")
    assert not hasattr(params, "coupling_floor")

    model = MitochondrialCircuitModel(params)
    result = simulate(
        model,
        (0.0, 48.0),
        y0=model.get_initial_conditions("reference"),
        t_eval=np.linspace(0.0, 48.0, 49),
        method="Radau",
        max_step=0.5,
    )
    assert result.delta_p[-1] < 1e-3
    assert np.min(result.y[model.IDX_PSI]) > -1e-7
    assert np.min(result.y[model.IDX_DPH]) > -1e-7


def test_healthy_reference_is_physical_and_closes_as_a_trajectory(healthy_cycle):
    result = healthy_cycle
    report = result.check_periodicity()
    summary = result.cycle_summary()

    assert report["passed"]
    assert report["trajectory_closure_available"]
    assert report["trajectory_closure_error"] < 1.0
    assert set(report["trajectory_closure_per_state"]) == set(result.model.STATE_NAMES)
    assert result.V is result.delta_psi
    assert summary["V_mean"] == pytest.approx(summary["delta_psi_mean"])
    assert 150.0 < summary["delta_psi_mean"] < 175.0
    assert 0.2 < summary["delta_pH_mean"] < 0.6
    assert 12.0 < summary["delta_pH_eq_mean"] < 35.0
    assert 170.0 < summary["delta_p_mean"] < 195.0
    assert summary["override_mean"] < 0.02
    assert summary["pump_saturation_any_fraction"] == pytest.approx(0.0)


def test_same_stress_supports_two_closed_branches(low_branch, high_branch):
    low_summary = low_branch.cycle_summary()
    high_summary = high_branch.cycle_summary()
    assert low_summary["override_mean"] < 0.05
    assert high_summary["override_mean"] > 0.80
    assert low_summary["delta_p_mean"] - high_summary["delta_p_mean"] > 40.0
    assert low_branch.check_periodicity()["passed"]
    assert high_branch.check_periodicity()["passed"]


def test_saturation_diagnostic_detects_high_branch_controller_limit(high_branch):
    diagnostics = high_branch.saturation_diagnostics()
    assert diagnostics["pump_saturation_high_fraction"] > 0.95
    assert diagnostics["pump_saturation_any_fraction"] >= diagnostics[
        "pump_saturation_high_fraction"
    ]
    assert diagnostics["backpressure_zero_fraction"] == pytest.approx(0.0)


def test_selector_self_feedback_is_required_for_tested_coexistence(low_branch):
    params = replace(CircuitParameters(), override_self_feedback=0.0)
    model_high = MitochondrialCircuitModel(params, sigma=0.2)
    high = simulate_to_periodic_cycle(
        model_high,
        y0=model_high.get_initial_conditions("high_override"),
        rtol=1e-6,
        atol=1e-8,
        max_step=0.5,
    )
    assert high.cycle_summary()["override_mean"] < 0.02
    assert abs(
        low_branch.cycle_summary()["override_mean"]
        - high.cycle_summary()["override_mean"]
    ) < 0.02


def test_solver_choice_is_explicit_and_numerically_consistent():
    model_rk = MitochondrialCircuitModel()
    model_radau = MitochondrialCircuitModel()
    times = np.linspace(0.0, 2.0, 41)
    rk = simulate(model_rk, (0.0, 2.0), t_eval=times, method="RK45")
    radau = simulate(model_radau, (0.0, 2.0), t_eval=times, method="Radau")
    assert rk.solver_method == "RK45"
    assert radau.solver_method == "Radau"
    np.testing.assert_allclose(rk.final_state, radau.final_state, rtol=2e-5, atol=2e-7)

    with pytest.raises(ValueError, match="Unsupported solver"):
        simulate(MitochondrialCircuitModel(), (0.0, 1.0), method="not-a-solver")
