import json
from pathlib import Path

import numpy as np
import pytest

from analysis.run_experimental_observation_contract import build_contract
from src.experimental_observation import (
    OxygenObservationCalibration,
    RatiometricPHCalibration,
    corrected_ocr_observation,
    dye_redistribution_derivative,
    ph_from_reporter_ratio,
    ph_reporter_ratio,
    proton_motive_force_variance,
    tmrm_equilibrium_ratio,
)


ROOT = Path(__file__).resolve().parents[1]


def test_reduced_tmrm_equilibrium_obeys_nernst_direction():
    reference = 0.140
    assert tmrm_equilibrium_ratio(reference, reference) == pytest.approx(1.0)
    assert tmrm_equilibrium_ratio(0.160, reference) > 1.0
    assert tmrm_equilibrium_ratio(0.120, reference) < 1.0


def test_probe_redistribution_time_is_separate_and_first_order():
    assert dye_redistribution_derivative(1.0, 2.0, 0.5) == pytest.approx(2.0)
    assert dye_redistribution_derivative(2.0, 1.0, 0.5) == pytest.approx(-2.0)


def test_ratiometric_ph_observation_is_invertible_on_calibrated_range():
    calibration = RatiometricPHCalibration(0.4, 2.1, pka=7.1, hill_coefficient=0.9)
    ph = np.array([6.8, 7.2, 7.7])
    ratio = ph_reporter_ratio(ph, calibration)
    np.testing.assert_allclose(ph_from_reporter_ratio(ratio, calibration), ph)


def test_ocr_equation_retains_nonmitochondrial_baseline_and_mass_scale():
    calibration = OxygenObservationCalibration(
        nonmitochondrial_ocr=4.0,
        proton_flux_reference=100.0,
        protons_per_o2=20.0,
        mitochondrial_mass_scale=1.5,
    )
    observed = corrected_ocr_observation(np.array([0.0, 0.4]), calibration)
    np.testing.assert_allclose(observed, [4.0, 7.0])


def test_pmf_uncertainty_includes_cross_covariance():
    variance = proton_motive_force_variance(
        variance_delta_psi_v2=4e-6,
        variance_delta_ph2=4e-4,
        covariance_delta_psi_ph=1e-5,
        z_t_v_per_ph=0.0615,
    )
    expected = 4e-6 + 0.0615**2 * 4e-4 + 2 * 0.0615 * 1e-5
    assert variance == pytest.approx(expected)


def test_observation_contract_is_reduced_model_specific_and_geometry_free():
    contract = build_contract()
    stored = json.loads(
        (ROOT / "artifacts" / "experimental_observation_operator.json").read_text(
            encoding="utf-8"
        )
    )
    assert stored == contract
    assert contract["schema_version"] == (
        "reduced-electrochemical-observation-contract-v1"
    )
    assert contract["model"] == "minimal-electrochemical-hysteresis-v0.2"
    assert set(contract["model_coordinates"]) == {
        "delta_psi_m",
        "delta_pH",
        "delta_p",
        "q",
        "j_pump",
    }
    basal = contract["fixed_model_constants"]["basal_pump_fraction"]
    assert basal["symbol"] == "b0"
    assert basal["value"] == pytest.approx(0.05)
    ocr_scope = contract["observation_equations"]["corrected_ocr"]["scope"]
    assert "basal mitochondrial source fraction is already inside j_pump" in ocr_scope
    assert "adds no second basal mitochondrial term" in ocr_scope
    serialized = json.dumps(contract).lower()
    for stale_name in (
        '"geometry"',
        '"rho"',
        '"w"',
        '"sigma"',
        '"horsepower"',
    ):
        assert stale_name not in serialized
