import json
from pathlib import Path

import numpy as np
import pytest

import src.energetic_state_reversal as reversal_module
from src.electrochemical_hysteresis import (
    ElectrochemicalParameters,
    flux_equivalents,
)
from src.energetic_state_reversal import (
    EnergeticStateReversalParameters,
    slow_state_derivative,
    rectangular_pulses,
    simulate_slow_state_only,
    simulate_state_reversal,
    window_metrics,
)


ROOT = Path(__file__).resolve().parents[1]


def test_public_api_uses_bioenergetic_state_terms() -> None:
    assert hasattr(reversal_module, "slow_state_derivative")
    assert hasattr(reversal_module, "simulate_slow_state_only")
    assert not hasattr(reversal_module, "lock_derivative")
    assert not hasattr(reversal_module, "simulate_lock_only")


def test_extension_adds_only_one_free_parameter():
    parameters = EnergeticStateReversalParameters()
    assert len(parameters.electrochemical.free_parameter_names) == 7
    assert len(parameters.free_parameter_names) == 8
    assert parameters.free_parameter_names[-1] == "commitment_time"
    assert parameters.pmf_setpoint_v == pytest.approx(0.1725)
    assert 0 < parameters.steady_engagement < 1
    pump, atp, leak, net = flux_equivalents(
        parameters.pmf_setpoint_v,
        0.0,
        parameters.steady_engagement,
        0.562,
        0.663,
        parameters.electrochemical,
    )
    assert pump == pytest.approx(atp + leak, abs=1e-12)
    assert net == pytest.approx(0.0, abs=1e-12)


@pytest.mark.parametrize("reference_voltage_v", [0.5, 1.0, 2.0, 3.7])
def test_steady_engagement_balances_flux_for_arbitrary_reference_voltage(
    reference_voltage_v: float,
) -> None:
    fast = ElectrochemicalParameters(reference_voltage_v=reference_voltage_v)
    parameters = EnergeticStateReversalParameters(electrochemical=fast)
    assert 0.0 < parameters.steady_engagement < 1.0
    pump, atp, leak, net = flux_equivalents(
        parameters.pmf_setpoint_v,
        0.0,
        parameters.steady_engagement,
        0.562,
        0.663,
        fast,
    )
    assert pump == pytest.approx(atp + leak, abs=1e-12)
    assert net == pytest.approx(0.0, abs=1e-12)


def test_v0_gauge_rescaling_invariance() -> None:
    scale = 2.0
    base_fast = ElectrochemicalParameters()
    scaled_fast = ElectrochemicalParameters(
        reference_voltage_v=scale * base_fast.reference_voltage_v,
        electrical_storage_time=scale * base_fast.electrical_storage_time,
        chemical_storage_time=scale * base_fast.chemical_storage_time,
        proton_leak_conductance=scale * base_fast.proton_leak_conductance,
        atp_load_conductance=scale * base_fast.atp_load_conductance,
    )
    base = EnergeticStateReversalParameters(electrochemical=base_fast)
    scaled = EnergeticStateReversalParameters(electrochemical=scaled_fast)
    assert scaled.steady_engagement == pytest.approx(base.steady_engagement, abs=1e-14)
    res_base = simulate_state_reversal(
        base,
        cycles=4.0,
        steps_per_cycle=200,
        restriction_input=rectangular_pulses((1.0, 2.5, 0.8)),
    )
    res_scaled = simulate_state_reversal(
        scaled,
        cycles=4.0,
        steps_per_cycle=200,
        restriction_input=rectangular_pulses((1.0, 2.5, 0.8)),
    )
    assert np.max(np.abs(res_base["delta_psi"] - res_scaled["delta_psi"])) < 1e-10
    assert np.max(np.abs(res_base["delta_pH"] - res_scaled["delta_pH"])) < 1e-10
    assert np.max(np.abs(res_base["slow_state"] - res_scaled["slow_state"])) < 1e-10


def test_unforced_landscape_has_two_stable_states_and_one_separatrix():
    parameters = EnergeticStateReversalParameters()
    epsilon = 1e-3
    assert slow_state_derivative(epsilon, 0, 0, parameters) < 0
    assert slow_state_derivative(1 - epsilon, 0, 0, parameters) > 0
    assert slow_state_derivative(0.5 - epsilon, 0, 0, parameters) < 0
    assert slow_state_derivative(0.5 + epsilon, 0, 0, parameters) > 0
    assert slow_state_derivative(0.5, 0, 0, parameters) == pytest.approx(0)


def test_recovery_input_has_a_persistent_dose_duration_threshold():
    parameters = EnergeticStateReversalParameters()
    subthreshold = simulate_slow_state_only(
        initial_slow_state=1,
        pulse_amplitude=0.5,
        pulse_duration=0.6,
        direction="recovery",
        parameters=parameters,
    )
    suprathreshold = simulate_slow_state_only(
        initial_slow_state=1,
        pulse_amplitude=1.0,
        pulse_duration=3.0,
        direction="recovery",
        parameters=parameters,
    )
    assert subthreshold > 0.95
    assert suprathreshold < 0.05


@pytest.fixture(scope="module")
def reversal_protocol():
    parameters = EnergeticStateReversalParameters()
    return simulate_state_reversal(
        parameters,
        cycles=30,
        steps_per_cycle=600,
        restriction_input=rectangular_pulses((4, 7, 0.8)),
        recovery_input=rectangular_pulses(
            (15, 15.6, 0.5),
            (20, 23, 1.0),
        ),
    )


def test_phase_restriction_suppresses_motion_and_recovery_restores_it(
    reversal_protocol,
):
    baseline = window_metrics(reversal_protocol, 1, 3)
    locked = window_metrics(reversal_protocol, 12, 14)
    post_subthreshold = window_metrics(reversal_protocol, 18, 20)
    reversed_state = window_metrics(reversal_protocol, 27, 29)

    assert locked["state_space_path_per_cycle"] < 0.1 * baseline[
        "state_space_path_per_cycle"
    ]
    assert locked["relay_switches_per_cycle"] == 0
    assert post_subthreshold["mean_slow_state"] > 0.95
    assert reversed_state["state_space_path_per_cycle"] > 0.9 * baseline[
        "state_space_path_per_cycle"
    ]
    assert reversed_state["relay_switches_per_cycle"] == pytest.approx(2.0, abs=0.01)


def test_event_resolved_dop853_eliminates_guard_overshoot(
    reversal_protocol,
) -> None:
    assert "event_time" in reversal_protocol
    assert "event_guard_residual_v" in reversal_protocol
    assert len(reversal_protocol["event_time"]) >= 10
    assert float(np.max(reversal_protocol["event_guard_residual_v"])) < 1e-10
    baseline = window_metrics(reversal_protocol, 1.0, 3.0)
    assert baseline["delta_p_span_mV"] <= 35.0 + 1e-6
    assert baseline["delta_p_span_mV"] > 34.5


def test_output_grid_sampling_is_independent_of_adaptive_ode_solution() -> None:
    parameters = EnergeticStateReversalParameters()
    restriction = rectangular_pulses((1.15, 2.35, 0.8))
    recovery = rectangular_pulses((3.10, 3.70, 0.9))
    assert getattr(restriction, "breakpoints", ()) == (1.15, 2.35)
    assert getattr(recovery, "breakpoints", ()) == (3.10, 3.70)
    coarse = simulate_state_reversal(
        parameters,
        cycles=4.0,
        steps_per_cycle=200,
        restriction_input=restriction,
        recovery_input=recovery,
    )
    fine = simulate_state_reversal(
        parameters,
        cycles=4.0,
        steps_per_cycle=800,
        restriction_input=restriction,
        recovery_input=recovery,
    )
    stride = 4
    assert np.max(np.abs(coarse["delta_psi"] - fine["delta_psi"][::stride])) < 1e-10
    assert np.max(np.abs(coarse["delta_pH"] - fine["delta_pH"][::stride])) < 1e-10
    assert np.max(np.abs(coarse["slow_state"] - fine["slow_state"][::stride])) < 1e-10
    assert np.max(np.abs(coarse["event_time"] - fine["event_time"])) < 1e-10


def test_slow_state_domain_invariance_and_saddle_node_threshold() -> None:
    parameters = EnergeticStateReversalParameters()
    # Analytical saddle-node for 4*z*(1-z)*(z-0.5) + u_res*(1-z) = 0 is u_crit = 0.25.
    below_crit = simulate_slow_state_only(
        initial_slow_state=0.0,
        pulse_amplitude=0.24,
        pulse_duration=40.0,
        direction="restriction",
        washout_duration=0.0,
        parameters=parameters,
    )
    above_crit = simulate_slow_state_only(
        initial_slow_state=0.0,
        pulse_amplitude=0.26,
        pulse_duration=60.0,
        direction="restriction",
        washout_duration=0.0,
        parameters=parameters,
    )
    assert 0.0 <= below_crit < 0.25
    assert 0.99 < above_crit <= 1.0

    # Strong pulses preserve z in [0, 1] without unphysical excursions.
    pushed_high = simulate_slow_state_only(
        initial_slow_state=0.95,
        pulse_amplitude=5.0,
        pulse_duration=5.0,
        direction="restriction",
        washout_duration=0.0,
        parameters=parameters,
    )
    pushed_low = simulate_slow_state_only(
        initial_slow_state=0.05,
        pulse_amplitude=5.0,
        pulse_duration=5.0,
        direction="recovery",
        washout_duration=0.0,
        parameters=parameters,
    )
    assert 0.0 <= pushed_high <= 1.0
    assert 0.0 <= pushed_low <= 1.0


def test_forward_euler_converges_to_dop853_slow_state_solution() -> None:
    parameters = EnergeticStateReversalParameters()
    dop853_val = simulate_slow_state_only(
        initial_slow_state=1.0,
        pulse_amplitude=0.70,
        pulse_duration=1.75,
        direction="recovery",
        washout_duration=3.0,
        parameters=parameters,
    )
    # Independent Forward Euler convergence sequence as dt -> 0.
    errors = []
    for steps_per_cycle in (100, 400, 1600):
        z = 1.0
        dt = 1.0 / steps_per_cycle
        pulse_steps = int(round(1.75 * steps_per_cycle))
        wash_steps = int(round(3.0 * steps_per_cycle))
        for _ in range(pulse_steps):
            z += dt * slow_state_derivative(z, 0.0, 0.70, parameters)
        for _ in range(wash_steps):
            z += dt * slow_state_derivative(z, 0.0, 0.0, parameters)
        errors.append(abs(z - dop853_val))
    # First-order convergence: 4x smaller dt reduces error by ~4x.
    assert errors[1] < errors[0] / 3.5
    assert errors[2] < errors[1] / 3.5
    assert errors[2] < 2e-4
    # Calling simulate_slow_state_only with different steps_per_cycle is invariant (adaptive DOP853).
    val_coarse = simulate_slow_state_only(
        initial_slow_state=1.0,
        pulse_amplitude=0.70,
        pulse_duration=1.75,
        direction="recovery",
        washout_duration=3.0,
        parameters=parameters,
        steps_per_cycle=100,
    )
    val_fine = simulate_slow_state_only(
        initial_slow_state=1.0,
        pulse_amplitude=0.70,
        pulse_duration=1.75,
        direction="recovery",
        washout_duration=3.0,
        parameters=parameters,
        steps_per_cycle=2000,
    )
    assert abs(val_coarse - val_fine) < 1e-12


def test_forward_euler_converges_to_dop853_coupled_simulation() -> None:
    from src.electrochemical_hysteresis import (
        cell_cycle_program,
        derivatives,
        proton_motive_force,
        relay_update,
    )
    from src.energetic_state_reversal import (
        effective_program,
        simulate_slow_state_batch,
    )

    parameters = EnergeticStateReversalParameters()
    fast = parameters.electrochemical
    # 1. Exact O(dt) convergence on a switch-free segment with an internal pulse breakpoint.
    smooth_pulse = rectangular_pulses((0.02, 0.08, 0.8))
    dop_smooth = simulate_state_reversal(
        parameters,
        cycles=0.10,
        steps_per_cycle=400,
        restriction_input=smooth_pulse,
    )
    assert len(dop_smooth["event_time"]) == 0
    target_smooth = np.array(
        (
            float(dop_smooth["delta_psi"][-1]),
            float(dop_smooth["delta_pH"][-1]),
            float(dop_smooth["slow_state"][-1]),
        )
    )

    def run_euler(cycles: float, steps_per_cycle: int, pulse) -> np.ndarray:
        psi, ph, z, q = 0.135, 0.61, 0.02, 1
        total = int(round(cycles * steps_per_cycle))
        dt = 1.0 / steps_per_cycle
        for i in range(total):
            t = i * dt
            _, sg, rl = cell_cycle_program(t)
            dp = float(proton_motive_force(psi, ph, fast))
            q = relay_update(q, dp, fast)
            cm, sge, rle = effective_program(z, sg, rl)
            eng = cm * q + z * parameters.steady_engagement
            dpsi, dph, _ = derivatives(psi, ph, eng, sge, rle, fast)
            dz = slow_state_derivative(z, pulse(t), 0.0, parameters)
            psi = max(psi + dt * dpsi, 0.0)
            ph = max(ph + dt * dph, 0.0)
            z = min(max(z + dt * dz, 0.0), 1.0)
        return np.array((psi, ph, z))

    err_400 = float(np.max(np.abs(run_euler(0.10, 400, smooth_pulse) - target_smooth)))
    err_1600 = float(np.max(np.abs(run_euler(0.10, 1600, smooth_pulse) - target_smooth)))
    err_6400 = float(np.max(np.abs(run_euler(0.10, 6400, smooth_pulse) - target_smooth)))
    assert err_1600 < err_400 / 3.5
    assert err_6400 < err_1600 / 3.5
    assert err_6400 < 5e-6

    # 2. Full 1-cycle coupled hybrid trajectory (with switches) matches refined Euler.
    full_pulse = rectangular_pulses((0.3, 0.9, 0.8))
    dop_full = simulate_state_reversal(
        parameters,
        cycles=1.0,
        steps_per_cycle=400,
        restriction_input=full_pulse,
    )
    target_full = np.array(
        (
            float(dop_full["delta_psi"][-1]),
            float(dop_full["delta_pH"][-1]),
            float(dop_full["slow_state"][-1]),
        )
    )
    err_hybrid_fine = float(
        np.max(np.abs(run_euler(1.0, 3200, full_pulse) - target_full))
    )
    assert err_hybrid_fine < 1e-4

    # 3. Vectorized batch DOP853 matches scalar simulate_slow_state_only.
    amps = np.array([0.2, 0.6, 1.0])
    batch = simulate_slow_state_batch(
        initial_slow_state=1.0,
        pulse_amplitudes=amps,
        pulse_duration=1.5,
        direction="recovery",
        washout_duration=8.0,
        parameters=parameters,
    )
    scalar = np.array(
        [
            simulate_slow_state_only(
                initial_slow_state=1.0,
                pulse_amplitude=float(a),
                pulse_duration=1.5,
                direction="recovery",
                washout_duration=8.0,
                parameters=parameters,
            )
            for a in amps
        ]
    )
    assert np.max(np.abs(batch - scalar)) < 1e-9


def test_validation_artifact_preserves_claim_boundaries():
    report = json.loads(
        (ROOT / "artifacts" / "energetic_state_reversal_validation.json").read_text(
            encoding="utf-8"
        )
    )
    assert report["model"] == "mitochondrial-energetic-state-reversal-v0.1"
    assert report["new_free_parameter_count"] == 1
    assert report["quasistatic_hysteresis"]["forward_jump_bias"] > 0
    assert report["quasistatic_hysteresis"]["reverse_jump_bias"] < 0
    assert report["status"] == "prospective-bioenergetic-persistence-hypothesis"
    boundary = report["state_definition"]["claim_boundary"]
    assert "neither a measured biomarker" in boundary
    assert "cell-identity variable" in boundary
    spec = report["equation_specification"]
    assert spec["slow_state_parameters"]["tau_z_cycles"] == pytest.approx(2.5)
    assert spec["slow_state_parameters"]["theta"] == pytest.approx(0.5)
    assert spec["slow_state_parameters"]["landscape_strength_lambda_z"] == pytest.approx(4.0)
    assert spec["quasistatic_saddle_node"]["u_crit"] == pytest.approx(0.25)
    assert "DOP853" in spec["numerical_solver"]["method"]
    assert spec["numerical_solver"]["max_guard_residual_v"] < 1e-10
