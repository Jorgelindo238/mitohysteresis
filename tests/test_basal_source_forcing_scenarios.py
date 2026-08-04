from dataclasses import replace

import numpy as np

from analysis.run_biological_forcing_scenarios import (
    build_report,
    forcing_scenarios,
)
from src.electrochemical_hysteresis import (
    CellCycleForcingProgram,
    ElectrochemicalParameters,
    cell_cycle_program,
    flux_equivalents,
    simulate_cycle,
)


def test_basal_source_is_fixed_structural_constant_not_eighth_free_parameter():
    parameters = ElectrochemicalParameters()
    assert parameters.basal_pump_fraction == 0.05
    assert "basal_pump_fraction" not in parameters.free_parameter_names
    assert len(parameters.free_parameter_names) == 7

    state = (0.120, 0.50)
    pump_default = flux_equivalents(
        *state, 0, 1.0, 0.7, parameters
    )[0]
    pump_zero = flux_equivalents(
        *state,
        0,
        1.0,
        0.7,
        replace(parameters, basal_pump_fraction=0.0),
    )[0]
    pump_ten_percent = flux_equivalents(
        *state,
        0,
        1.0,
        0.7,
        replace(parameters, basal_pump_fraction=0.10),
    )[0]
    assert pump_zero == 0.0
    assert 0.0 < pump_default < pump_ten_percent


def test_normalized_basal_law_preserves_unit_engaged_source_at_zero_gain():
    parameters = ElectrochemicalParameters()
    pump, *_ = flux_equivalents(
        0.0,
        0.0,
        1,
        0.0,
        0.0,
        parameters,
    )
    assert np.isclose(pump, 1.0)


def test_custom_forcing_breakpoints_are_exact_and_repeat_across_cycles():
    program = CellCycleForcingProgram(
        name="test_late_phase_split",
        boundaries=(0.0, 0.25, 0.40, 0.80, 0.92, 1.0),
        phase_indices=(0, 1, 2, 3, 3),
        source_start=(0.7, 1.0, 0.7, 0.1, 0.02),
        source_end=(0.7, 1.0, 0.3, 0.1, 0.02),
        demand_start=(0.5, 0.7, 0.6, 0.8, 1.1),
        demand_end=(0.5, 0.7, 0.75, 0.8, 1.1),
    )
    assert cell_cycle_program(0.919999, program)[1:] == (0.1, 0.8)
    assert cell_cycle_program(0.92, program)[1:] == (0.02, 1.1)
    assert cell_cycle_program(1.92, program) == cell_cycle_program(0.92, program)

    result = simulate_cycle(
        forcing_program=program,
        cycles=2,
        steps_per_cycle=100,
    )
    at_boundary = np.flatnonzero(np.isclose(result["time"], 1.92))[0]
    assert result["phase"][at_boundary] == 3
    assert np.isclose(result["etc_source_gain"][at_boundary], 0.02)


def test_forcing_scenario_report_separates_invariants_from_schedule_dependence():
    report, scenario_rows, event_rows, basal_rows = build_report(
        cycles=32,
        steps_per_cycle=240,
    )
    assert len(forcing_scenarios()) >= 7
    assert report["scenario_count"] == len(scenario_rows)
    assert all(row["synthetic_input"] for row in scenario_rows)
    assert "validated against biological data" in report["empirical_status"]
    assert report["model_constants"]["free_parameter_count"] == 7
    assert report["model_constants"]["basal_pump_fraction"] == 0.05
    assert report["invariant_findings"]["event_guards_satisfied_when_crossed"]
    nominal = next(
        row
        for row in scenario_rows
        if row["scenario"] == "nominal_synthetic_reference"
    )
    assert nominal["two_event_off_on_itinerary"]
    assert max(abs(row["guard_residual_v"]) for row in event_rows) < 2e-10
    assert [row["basal_pump_fraction"] for row in basal_rows] == [
        0.0,
        0.025,
        0.05,
        0.075,
        0.10,
    ]
    assert report["schedule_contingent_findings"]["relay_duty_varies"]
    constant = next(
        row for row in scenario_rows if row["scenario"] == "constant_forcing"
    )
    assert constant["response_type"] == "autonomous_guard_cycle"
    assert constant["recurrent_response_resolved"]
    assert not constant["phase_locked_to_cell_cycle"]
    assert not np.isclose(constant["response_period_cycles"], 1.0)
    for row in basal_rows:
        if not row["recurrent_response_resolved"]:
            assert row["event_count"] is None
            assert row["cycle_recurrence_max_abs_state_error"] is None
