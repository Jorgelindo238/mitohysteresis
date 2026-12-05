import json
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
REPORT = REPO_ROOT / "artifacts" / "electrochemical_minimal_validation.json"
HYBRID_REPORT = (
    REPO_ROOT / "artifacts" / "electrochemical_hybrid_numerics_validation.json"
)


def _report():
    return json.loads(REPORT.read_text(encoding="utf-8"))


def test_validation_artifact_preserves_the_minimal_model_contract():
    report = _report()
    assert report["model"] == "minimal-electrochemical-hysteresis-v0.3"
    assert report["status"] == "developmental-not-yet-fitted-to-phase-resolved-data"
    assert report["free_parameter_count"] == 7
    assert len(report["free_parameter_names"]) == 7
    assert report["fixed_structural_constants"]["basal_pump_fraction"] == 0.05
    assert report["state_definition"]["delta_psi"].startswith("abs(")
    assert "delta_psi" in report["state_definition"]["delta_p"]


def test_baseline_is_periodic_and_crosses_each_relay_threshold_once_per_cycle():
    report = _report()
    assert report["cycle_convergence"]["periodic"]
    assert report["baseline"]["switches_per_cycle"] == 2
    assert report["baseline"]["min_delta_p_mV"] < 155.1
    assert report["baseline"]["max_delta_p_mV"] > 189.9


def test_robustness_and_multi_protocol_local_identifiability_are_reported():
    report = _report()
    robustness = report["robustness"]
    identifiability = report["local_identifiability"]
    assert robustness["draws"] == 128
    assert robustness["sampling_method"] == "scipy.stats.qmc.LatinHypercube"
    assert robustness["accepted_fraction"] >= 0.95
    assert sum(robustness["regime_counts"].values()) == 128
    assert 0 < robustness["period1_two_switch_draws"] < 128
    assert identifiability["numerical_rank"] == identifiability["parameter_count"] == 7
    assert identifiability["condition_number"] < 500
    assert "ATP-linked-proton-return" in identifiability[
        "observable"
    ]


def test_hybrid_stability_is_delegated_to_event_localized_analysis():
    stability = json.loads(HYBRID_REPORT.read_text(encoding="utf-8"))
    assert stability["periodic_point"]["scaled_fixed_point_residual_max"] < 1e-7
    assert stability["event_itinerary"]["order_matches"]
    assert stability["cross_method_agreement"][
        "fixed_phase_return_map_locally_asymptotically_stable"
    ]
    assert stability["saltation_monodromy"]["spectral_radius"] < 1
    assert all(
        item["itinerary_retained_for_all_stencil_points"]
        for item in stability["finite_difference_poincare"]["calculations"]
    )
    assert "does not establish global stability" in stability["claim_boundary"]
    assert "does not include a neutral time-shift multiplier" in stability[
        "claim_boundary"
    ]


def test_switching_regime_map_is_complete_and_explicitly_hybrid():
    report = _report()
    regime_map = report["switching_regime_map"]
    assert regime_map["grid_shape"] == [25, 25]
    assert sum(regime_map["regime_counts"].values()) == 625
    assert regime_map["regime_counts"]["two_switch_cycle"] > 0
    assert regime_map["regime_counts"]["continuously_engaged"] > 0
    assert "classifies final-cycle switching events" in regime_map["interpretation"]


def test_severe_etc_source_reduction_exhausts_threshold_reachability():
    report = _report()
    severe = report["scenarios"]["severe_etc_source_reduction"]
    assert severe["pump_duty"] == 1.0
    assert severe["switches_per_cycle"] == 0
    assert severe["max_delta_p_mV"] < 190.0
