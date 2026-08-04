import numpy as np
import pytest

from analysis.decomposed_input_followup import (
    ACCESSIBILITY_MAX_UD,
    FINAL_UD,
    PULSE_AMPLITUDES,
    PULSE_DURATIONS_CYCLES,
    RAMP_SPECIFICATIONS,
    _staircase_schedule,
    actuator_contact_diagnostics,
    actuator_model,
)
from analysis.remediation_analyses import actuator_sensitivity_specifications


def test_all_actuator_variants_activate_only_u_d():
    for specification in actuator_sensitivity_specifications().values():
        model = actuator_model(specification)
        inputs = model.disturbance_inputs.to_dict()
        assert inputs["impairment"] == pytest.approx(FINAL_UD)
        assert all(
            value == 0.0
            for field, value in inputs.items()
            if field != "impairment"
        )


def test_requested_smooth_widths_and_unscaled_1p5_case_are_present():
    specifications = actuator_sensitivity_specifications()
    smooth_widths = {
        float(specification["smooth_width"])
        for specification in specifications.values()
        if specification["actuator_kind"] == "smooth_clip"
    }
    assert {0.025, 0.05, 0.10}.issubset(smooth_widths)
    assert any(
        specification["actuator_kind"] == "hard_clip"
        and specification["upper_bound"] == 1.5
        and not specification["preserve_capacity"]
        for specification in specifications.values()
    )


def test_accessibility_protocol_library_stays_inside_declared_bounds():
    assert PULSE_AMPLITUDES[0] > 0.0
    assert PULSE_AMPLITUDES[-1] == ACCESSIBILITY_MAX_UD
    assert PULSE_DURATIONS_CYCLES == (1, 2, 4, 8, 16)
    for _, step, dwell in RAMP_SPECIFICATIONS:
        schedule = _staircase_schedule(step, dwell)
        assert min(schedule) > 0.0
        assert max(schedule) == ACCESSIBILITY_MAX_UD
        assert len(schedule) == round(ACCESSIBILITY_MAX_UD / step) * dwell


def test_configuration_aware_contact_diagnostic_distinguishes_upper_bound():
    specification = {
        "actuator_kind": "hard_clip",
        "upper_bound": 1.5,
        "smooth_width": 0.05,
        "preserve_capacity": False,
    }
    model = actuator_model(specification)
    result = type(
        "SyntheticResult",
        (),
        {
            "pump_raw_unclipped": np.array([1.1, 1.2, 1.4]),
            "pump_raw": np.array([1.1, 1.2, 1.4]),
            "time_fraction": lambda self, condition: float(np.mean(condition)),
            "cycle_summary": lambda self: {
                "pump_saturation_any_fraction": 1.0,
                "delta_psi_lower_bound_fraction": 0.0,
                "delta_psi_upper_bound_fraction": 0.0,
                "delta_pH_lower_bound_fraction": 0.0,
                "delta_pH_upper_bound_fraction": 0.0,
                "geometry_lower_bound_fraction": 0.0,
                "geometry_upper_bound_fraction": 0.0,
                "rho_lower_bound_fraction": 0.0,
                "rho_upper_bound_fraction": 0.0,
                "override_lower_bound_fraction": 0.0,
                "override_upper_bound_fraction": 0.0,
            },
        },
    )()
    diagnostics = actuator_contact_diagnostics(result, model)
    assert diagnostics["nominal_raw_above_one_fraction"] == 1.0
    assert diagnostics["actual_hard_upper_saturation_fraction"] == 0.0
    assert diagnostics["state_bound_contact_any_fraction"] == 0.0
