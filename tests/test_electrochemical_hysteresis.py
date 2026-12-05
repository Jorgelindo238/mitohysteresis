import numpy as np

from src import electrochemical_hysteresis as fast_model
from src.electrochemical_hysteresis import (
    ElectrochemicalParameters,
    flux_equivalents,
    proton_motive_force,
    relay_update,
    simulate_cycle,
    sweep_hysteresis,
)


def test_nernst_conversion_and_pmf_sign_convention():
    parameters = ElectrochemicalParameters()
    assert 0.060 < parameters.z_t_v_per_ph < 0.063
    assert len(parameters.free_parameter_names) == 7
    value = proton_motive_force(0.150, 0.50, parameters)
    assert np.isclose(value, 0.150 + parameters.z_t_v_per_ph * 0.50)


def test_relay_has_distinct_engagement_and_disengagement_thresholds():
    parameters = ElectrochemicalParameters()
    assert relay_update(0, parameters.hysteresis_on_v - 0.001, parameters) == 1
    assert relay_update(1, parameters.hysteresis_off_v + 0.001, parameters) == 0
    middle = 0.5 * (
        parameters.hysteresis_on_v + parameters.hysteresis_off_v
    )
    assert relay_update(0, middle, parameters) == 0
    assert relay_update(1, middle, parameters) == 1


def test_return_equivalents_use_dimensionless_pmf_normalization():
    parameters = ElectrochemicalParameters(reference_voltage_v=2.0)
    delta_psi = 0.140
    delta_ph = 0.60
    atp_return_load = 0.70
    delta_p = proton_motive_force(delta_psi, delta_ph, parameters)
    _, atp, leak, _ = flux_equivalents(
        delta_psi,
        delta_ph,
        1,
        0.50,
        atp_return_load,
        parameters,
    )
    normalized_pmf = delta_p / parameters.reference_voltage_v
    assert np.isclose(
        atp,
        parameters.atp_load_conductance * atp_return_load * normalized_pmf,
    )
    assert np.isclose(leak, parameters.proton_leak_conductance * normalized_pmf)


def test_cycle_simulation_is_finite_and_electrochemically_consistent():
    parameters = ElectrochemicalParameters()
    result = simulate_cycle(parameters, cycles=2, steps_per_cycle=1200)
    for field in (
        "delta_psi",
        "delta_pH",
        "delta_p",
        "pump_flux_equivalent",
        "atp_return_flux_equivalent",
        "leak_flux_equivalent",
        "net_flux_equivalent",
    ):
        assert np.all(np.isfinite(result[field]))
    reconstructed = result["delta_psi"] + parameters.z_t_v_per_ph * result["delta_pH"]
    assert np.allclose(result["delta_p"], reconstructed)
    assert np.all(result["delta_psi"] >= 0)
    assert np.all(result["delta_pH"] >= 0)
    assert set(np.unique(result["phase"])) == {0, 1, 2, 3}
    assert 0.10 < np.min(result["delta_psi"]) < 0.18
    assert 0.3 < np.min(result["delta_pH"]) < 1.0
    assert 0.14 < np.min(result["delta_p"]) < np.max(result["delta_p"]) < 0.21


def test_fast_model_output_uses_source_and_flux_names_not_removed_aliases():
    result = simulate_cycle(cycles=1, steps_per_cycle=32)
    assert not hasattr(fast_model, "currents")
    assert "etc_source_gain" in result
    assert "atp_return_load" in result
    assert "pump_flux_equivalent" in result
    for removed_alias in (
        "fusion_program",
        "demand",
        "pump_current",
        "atp_current",
        "leak_current",
        "net_current",
    ):
        assert removed_alias not in result


def test_quasistatic_sweep_closes_a_nonzero_hysteresis_window():
    parameters = ElectrochemicalParameters()
    sweep = sweep_hysteresis(parameters)
    up = sweep["direction"] == 1
    down = sweep["direction"] == -1
    off_transition = sweep["delta_p"][up][np.where(np.diff(sweep["relay"][up]) < 0)[0][0] + 1]
    on_transition = sweep["delta_p"][down][np.where(np.diff(sweep["relay"][down]) > 0)[0][0] + 1]
    assert np.isclose(off_transition, parameters.hysteresis_off_v, atol=3e-4)
    assert np.isclose(on_transition, parameters.hysteresis_on_v, atol=3e-4)
    assert off_transition > on_transition


def test_controller_compensates_moderate_leak_with_more_pump_engagement():
    parameters = ElectrochemicalParameters()
    baseline = simulate_cycle(parameters, cycles=8, steps_per_cycle=1200)
    increased_leak = simulate_cycle(
        parameters,
        cycles=8,
        steps_per_cycle=1200,
        leak_scale=1.8,
    )
    tail = slice(-1200, None)
    assert np.mean(increased_leak["relay"][tail]) > np.mean(baseline["relay"][tail])
    assert np.mean(increased_leak["pump_flux_equivalent"][tail]) > np.mean(
        baseline["pump_flux_equivalent"][tail]
    )
    assert abs(
        np.mean(increased_leak["delta_p"][tail])
        - np.mean(baseline["delta_p"][tail])
    ) < 0.01


def test_severe_etc_source_reduction_exhausts_threshold_reachability():
    parameters = ElectrochemicalParameters()
    failed = simulate_cycle(
        parameters,
        cycles=12,
        steps_per_cycle=1200,
        pump_scale=0.30,
    )
    tail = slice(-1200, None)
    assert np.all(failed["relay"][tail] == 1)
    assert np.max(failed["delta_p"][tail]) < parameters.hysteresis_off_v


def test_perturbation_scenarios_close_periodic_orbits_and_conserve_flux():
    from analysis.run_electrochemical_perturbation_scenarios import build_report

    report = build_report(write_artifacts=False)
    rows = {row["scenario"]: row for row in report["scenarios"]}
    assert set(rows) == {
        "nominal",
        "proton_leak_1.8x",
        "atp_linked_return_1.3x",
        "etc_source_0.6x",
        "etc_source_0.3x",
    }

    for name, row in rows.items():
        assert row["periodic_orbit_closed"] is True, f"{name} did not close"
        assert row["closure_delta_p_mV"] < 0.05, f"{name} closure_delta_p_mV too large"
        assert abs(row["flux_balance_residual"]) < 1e-3, (
            f"{name} violated periodic flux balance: {row['flux_balance_residual']}"
        )
        assert np.isclose(
            row["flux_balance_residual"],
            row["mean_pump_flux_equivalent"] - row["mean_return_flux_equivalent"],
            atol=1e-12,
        )
        assert np.isclose(row["duty_fraction"], row["relay_on_fraction"], atol=1e-12)
        assert np.isclose(
            row["switches_per_cycle"],
            row["switches_per_period"] / row["detected_period_cycles"],
            atol=1e-12,
        )

    for period1_name, expected_switches in (
        ("nominal", 2),
        ("proton_leak_1.8x", 2),
        ("atp_linked_return_1.3x", 2),
        ("etc_source_0.3x", 0),
    ):
        row = rows[period1_name]
        assert row["detected_period_cycles"] == 1
        assert row["switches_per_period"] == expected_switches
        assert row["switches_per_cycle"] == expected_switches

    subharmonic = rows["etc_source_0.6x"]
    assert subharmonic["detected_period_cycles"] == 2
    assert subharmonic["switches_per_period"] == 2
    assert np.isclose(subharmonic["switches_per_cycle"], 1.0)
    assert 0.675 < subharmonic["duty_fraction"] < 0.685
    assert 176.0 < subharmonic["mean_delta_p_mV"] < 176.6
    assert 0.133 < subharmonic["mean_pump_flux_equivalent"] < 0.136
    assert 0.133 < subharmonic["mean_return_flux_equivalent"] < 0.136
    assert abs(subharmonic["flux_balance_residual"]) < 1e-3
