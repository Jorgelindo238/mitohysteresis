import csv
import json
from pathlib import Path

import numpy as np

from analysis.run_electrochemical_validation import (
    sample_latin_hypercube_parameters,
)
from src.electrochemical_hysteresis import ElectrochemicalParameters


ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "artifacts" / "electrochemical_boundedness_screen.json"
CSV_REPORT = ROOT / "artifacts" / "electrochemical_boundedness_screen.csv"


def test_latin_hypercube_sampler_is_stratified_and_bounded():
    parameters = ElectrochemicalParameters()
    draws = 128
    unit_samples, candidates = sample_latin_hypercube_parameters(
        parameters, draws=draws, seed=20260727
    )
    assert unit_samples.shape == (draws, 7)
    assert len(candidates) == draws
    assert np.all((unit_samples >= 0.0) & (unit_samples < 1.0))

    # Strict Latin-hypercube 1D marginal stratification invariant:
    # every stratum [k/n, (k+1)/n) contains exactly one sample in every dimension.
    expected_strata = np.arange(draws)
    for dim in range(7):
        strata = np.floor(unit_samples[:, dim] * draws).astype(int)
        assert np.array_equal(np.sort(strata), expected_strata)

    base_centre = 0.5 * (parameters.hysteresis_on_v + parameters.hysteresis_off_v)
    base_width = parameters.hysteresis_off_v - parameters.hysteresis_on_v
    for candidate in candidates:
        for attr in (
            "electrical_storage_time",
            "chemical_storage_time",
            "proton_leak_conductance",
            "atp_load_conductance",
            "cell_cycle_pump_gain",
        ):
            ratio = getattr(candidate, attr) / getattr(parameters, attr)
            assert 0.8 <= ratio <= 1.2
        width_ratio = (candidate.hysteresis_off_v - candidate.hysteresis_on_v) / base_width
        shift = 0.5 * (candidate.hysteresis_on_v + candidate.hysteresis_off_v) - base_centre
        assert 0.8 <= width_ratio <= 1.2
        assert -0.005 - 1e-12 <= shift <= 0.005 + 1e-12


def test_boundedness_screen_uses_lhs_and_reports_closure_classification():
    report = json.loads(REPORT.read_text(encoding="utf-8"))
    screen = report["screen"]
    assert report["fixed_basal_source_fraction"] == 0.05
    assert report["model_parameters"]["basal_pump_fraction"] == 0.05
    assert screen["draws"] == 128
    assert screen["sampling_method"] == "scipy.stats.qmc.LatinHypercube"
    assert screen["integration_cycles"] >= 18
    assert screen["accepted"] == 128
    assert screen["accepted_fraction"] == 1.0

    # Closure classification must partition all 128 draws explicitly and show
    # that numerical boundedness does not imply period-1 two-switch closure.
    regime_counts = screen["regime_counts"]
    assert sum(regime_counts.values()) == screen["draws"]
    assert screen["period1_two_switch_draws"] == regime_counts["period1_two_switch"]
    assert screen["unswitched_draws"] == regime_counts.get("unswitched", 0)
    assert (
        screen["subharmonic_or_unlocked_draws"]
        == regime_counts["subharmonic_or_unlocked"]
    )
    assert 0 < screen["period1_two_switch_draws"] < screen["draws"]
    assert screen["subharmonic_or_unlocked_draws"] > 0
    assert "finite-horizon" in report["claim_boundary"]
    assert "not a" in report["claim_boundary"]

    with CSV_REPORT.open("r", encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 128
    p1_two_switch_csv = sum(
        row["dynamical_regime"] == "period1_two_switch" for row in rows
    )
    assert p1_two_switch_csv == screen["period1_two_switch_draws"]
    for row in rows:
        if row["period1_closed"] == "True":
            assert row["final_cycle_even_switches"] == "True"
            assert int(row["switches_per_cycle"]) % 2 == 0
