import json
from pathlib import Path

import pytest

import src.energetic_state_reversal as reversal_module
from src.electrochemical_hysteresis import flux_equivalents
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
