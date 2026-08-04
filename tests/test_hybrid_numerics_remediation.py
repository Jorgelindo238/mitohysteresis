from __future__ import annotations

import numpy as np

from analysis.run_hybrid_numerics_validation import build_report
from src.electrochemical_hysteresis import (
    ElectrochemicalParameters,
    cell_cycle_program,
    cycle_slice,
    derivatives,
    simulate_cycle,
)


def test_repeated_program_boundaries_have_identical_phase_labels():
    for cycle in range(5):
        assert cell_cycle_program(cycle + 0.25)[0] == 1
        assert cell_cycle_program(cycle + 0.40)[0] == 2
        assert cell_cycle_program(cycle + 0.80)[0] == 3
        assert cell_cycle_program(cycle + 1.00)[0] == 0


def test_cycle_slice_pairs_equal_phase_coordinates_without_one_step_shift():
    result = simulate_cycle(cycles=3, steps_per_cycle=37)
    previous = cycle_slice(result, -2)
    latest = cycle_slice(result, -1)
    assert len(result["time"][previous]) == 38
    assert len(result["time"][latest]) == 38
    np.testing.assert_allclose(
        result["time"][previous] - result["time"][previous][0],
        result["time"][latest] - result["time"][latest][0],
        atol=2e-15,
    )
    np.testing.assert_array_equal(
        result["phase"][previous],
        result["phase"][latest],
    )


def test_nominal_relay_events_are_root_localized_and_ordered():
    parameters = ElectrochemicalParameters()
    result = simulate_cycle(
        parameters,
        cycles=24,
        steps_per_cycle=200,
    )
    start = 23.0
    mask = (
        (result["event_time"] >= start)
        & (result["event_time"] < start + 1.0)
    )
    assert list(result["event_direction"][mask]) == [
        "rising_off",
        "falling_on",
    ]
    np.testing.assert_array_equal(
        result["event_from_relay"][mask],
        np.array([1, 0]),
    )
    np.testing.assert_array_equal(
        result["event_to_relay"][mask],
        np.array([0, 1]),
    )
    np.testing.assert_allclose(
        result["event_delta_p_v"][mask],
        result["event_threshold_v"][mask],
        atol=2e-11,
        rtol=0.0,
    )


def test_weighted_two_reservoir_balance_equals_net_proton_flux():
    parameters = ElectrochemicalParameters()
    _, source_gain, return_load = cell_cycle_program(0.53)
    dpsi, dph, (pump, atp, leak, _) = derivatives(
        0.132,
        0.61,
        1,
        source_gain,
        return_load,
        parameters,
    )
    weighted_storage_rate = (
        parameters.electrical_storage_time
        / parameters.reference_voltage_v
        * dpsi
        + parameters.chemical_storage_time
        / parameters.reference_voltage_v
        * parameters.z_t_v_per_ph
        * dph
    )
    np.testing.assert_allclose(
        weighted_storage_rate,
        pump - atp - leak,
        rtol=2e-15,
        atol=2e-15,
    )


def test_saltation_and_event_resolved_poincare_derivatives_agree_locally():
    report, events, timestep_rows, output_rows = build_report()
    assert report["periodic_point"]["root_success"]
    assert report["periodic_point"]["relay_returns_to_initial"]
    assert report["event_itinerary"]["order_matches"]
    assert len(events) == 2
    assert report["event_itinerary"]["maximum_guard_residual_v"] < 2e-11
    assert report["weighted_flux_conservation"][
        "maximum_absolute_residual"
    ] < 2e-15
    assert report["analytic_state_jacobian_audit"]["passes_tolerance"]
    assert report["analytic_state_jacobian_audit"][
        "q_zero_pump_gradient_is_nonzero"
    ]
    assert report["timestep_convergence"]["all_itineraries_match"]
    assert all(row["itinerary_matches_reference"] for row in timestep_rows)
    assert report["cross_method_agreement"][
        "relative_matrix_infinity_norm_difference"
    ] < 2e-4
    assert report["cross_method_agreement"][
        "fixed_phase_return_map_locally_asymptotically_stable"
    ]
    assert [row["samples_per_cycle"] for row in output_rows] == [
        1000,
        2000,
        4000,
        8000,
    ]
    assert all(
        row["maximum_event_time_error_to_8000_cycles"] < 2e-11
        for row in output_rows
    )
