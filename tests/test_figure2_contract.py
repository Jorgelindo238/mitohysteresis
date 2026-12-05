"""Regression checks for the minimal electrochemical Figure 2 contract."""

from __future__ import annotations

import hashlib
from pathlib import Path

import pytest

from src.electrochemical_hysteresis import (
    ElectrochemicalParameters,
    cell_cycle_program,
    flux_equivalents,
    proton_motive_force,
    relay_update,
)


ROOT = Path(__file__).resolve().parents[1]


def test_figure2_uses_the_two_observable_electrochemical_state_definition():
    parameters = ElectrochemicalParameters()
    assert proton_motive_force(0.135, 0.61, parameters) == pytest.approx(
        0.135 + parameters.z_t_v_per_ph * 0.61
    )


def test_figure2_preserves_the_seven_parameter_and_two_threshold_contract():
    parameters = ElectrochemicalParameters()
    assert len(parameters.free_parameter_names) == 7
    assert parameters.reference_voltage_v == pytest.approx(1.0)
    assert "reference_voltage_v" not in parameters.free_parameter_names
    assert parameters.hysteresis_on_v == pytest.approx(0.155)
    assert parameters.hysteresis_off_v == pytest.approx(0.190)
    assert relay_update(0, parameters.hysteresis_on_v, parameters) == 1
    assert relay_update(1, parameters.hysteresis_off_v, parameters) == 0
    assert relay_update(1, 0.1725, parameters) == 1
    assert relay_update(0, 0.1725, parameters) == 0


def test_figure2_plant_has_etc_source_atp_return_and_proton_leak_only():
    parameters = ElectrochemicalParameters()
    _, source_gain, atp_return_load = cell_cycle_program(0.1)
    pump, atp, leak, net = flux_equivalents(
        0.135,
        0.61,
        1,
        source_gain,
        atp_return_load,
        parameters,
    )
    assert pump > 0
    assert atp > 0
    assert leak > 0
    assert net == pytest.approx(pump - atp - leak)


def test_figure2_declares_the_fixed_five_percent_basal_source_law():
    parameters = ElectrochemicalParameters()
    assert parameters.basal_pump_fraction == pytest.approx(0.05)
    _, source_gain, atp_return_load = cell_cycle_program(0.1)
    pump, _, _, _ = flux_equivalents(
        0.135,
        0.61,
        0,
        source_gain,
        atp_return_load,
        parameters,
    )
    delta_p = proton_motive_force(0.135, 0.61, parameters)
    expected = parameters.basal_pump_fraction * max(
        1.0 - delta_p / parameters.pump_reversal_v,
        0.0,
    )
    assert pump == pytest.approx(expected)
    assert pump > 0.0


def test_title_free_figure2_derivative_is_used_for_the_manuscript():
    supplied = ROOT / "figures" / "source" / "Fig2_reworked_user_2026-07-28.png"
    canonical_outputs = (
        ROOT
        / "figures"
        / "electrochemical_replan"
        / "Fig2_minimal_electrochemical_control_proposal.png",
        ROOT / "figures" / "reference" / "Fig2_reference.png",
        ROOT / "figures" / "reference" / "Fig2_reference_minimal.png",
        ROOT / "figures" / "fig02_control_architecture_revised.png",
        ROOT
        / "manuscript"
        / "figures"
        / "fig02_control_architecture_revised.png",
        ROOT / "manuscript" / "plos_figures" / "Fig2.png",
        ROOT / "figures" / "scientific_reports" / "Fig2.png",
    )
    def digest(path: Path) -> str:
        return hashlib.sha256(path.read_bytes()).hexdigest()

    assert all(path.is_file() for path in canonical_outputs)
    assert supplied.is_file()
    assert (ROOT / "manuscript" / "plos_figures" / "Fig2.tif").is_file()
    assert (ROOT / "figures" / "scientific_reports" / "Fig2.tiff").is_file()
    assert len({digest(path) for path in canonical_outputs}) == 1
    # The canonical derivative preserves the supplied visual language but fixes
    # the implemented causal arrows, relay hold rule, and dimensional scale.
    assert digest(canonical_outputs[0]) != digest(supplied)


def test_figure2_source_script_enforces_dimensional_leak_law():
    script_text = (
        ROOT / "figures" / "generate_electrochemical_replan.py"
    ).read_text(encoding="utf-8")
    assert r"j_{\mathrm{leak}} = g_L \Delta p / V_0" in script_text
    assert "j_{leak}=g_L\\Delta p$" not in script_text
