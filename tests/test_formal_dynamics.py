from types import SimpleNamespace

import numpy as np

from analysis.formal_dynamics import (
    STATE_SCALES,
    _information_content_summary,
    _equal_budget_mean_sensitivity,
    _whiten_phase_blocks,
    annotate_pseudo_arclength_stability,
    basin_map,
    classify_phase_state,
    default_robustness_bounds,
    experimental_observation_operator,
    finite_difference_monodromy,
    information_from_sensitivity,
    latin_hypercube_parameters,
    phase_map,
    pseudo_arclength_shooting,
    robustness_data_dictionary,
    robustness_threshold_sensitivity,
    spearman_global_sensitivity,
)
from src.model_circuit import CircuitParameters


class LinearPeriodicModel:
    """Five independent stable linear states with a one-hour phase map."""

    def __init__(self, rates):
        self.rates = np.asarray(rates, dtype=float)
        self.params = SimpleNamespace(
            cell_cycle_period=1.0,
            geometry_min=-100.0,
            geometry_max=100.0,
            damage_max=100.0,
            psi_max=100.0,
            pH_max=100.0,
        )

    def derivatives(self, _t, state):
        return -self.rates * np.asarray(state)


class SyntheticFoldModel:
    """Autonomous test system whose periodic-orbit curve has a known fold.

    The first equilibrium satisfies sigma=(x0-1)^2. The x0>1 branch is stable,
    the x0<1 branch is unstable, and the time-one multiplier crosses +1 at the
    fold (x0,sigma)=(1,0). Four auxiliary states relax to 0.5.
    """

    def __init__(self, sigma):
        self.sigma = float(sigma)
        self.params = SimpleNamespace(
            cell_cycle_period=1.0,
            geometry_min=-2.0,
            geometry_max=2.0,
            damage_max=2.0,
            psi_max=3.0,
            pH_max=2.0,
        )

    def derivatives(self, _t, state):
        state = np.asarray(state)
        output = np.empty(5, dtype=float)
        output[0] = self.sigma - (state[0] - 1.0) ** 2
        output[1:] = -np.array([0.4, 0.6, 0.8, 1.0]) * (state[1:] - 0.5)
        return output


def test_phase_map_and_monodromy_match_linear_solution():
    rates = np.array([0.2, 0.4, 0.6, 0.8, 1.0])
    model = LinearPeriodicModel(rates)
    state = np.array([2.0, 3.0, 0.5, 0.4, 0.3])
    mapped = phase_map(model, state)
    np.testing.assert_allclose(mapped, state * np.exp(-rates), rtol=2e-8, atol=2e-10)
    matrix = finite_difference_monodromy(model, state)
    np.testing.assert_allclose(matrix, np.diag(np.exp(-rates)), rtol=2e-6, atol=2e-8)


def test_state_scale_uses_physical_ph_units():
    assert STATE_SCALES[1] == 0.40
    assert CircuitParameters().pH_0 < 1.0


def test_phase_aligned_nearest_reference_classification():
    references = {
        "low": np.array([160.0, 0.36, 0.82, 0.08, 0.0]),
        "high": np.array([110.0, 0.20, 0.58, 0.45, 1.0]),
    }
    label, distances = classify_phase_state(
        np.array([158.0, 0.35, 0.80, 0.09, 0.02]), references
    )
    assert label == "low"
    assert distances["low"] < distances["high"]


def test_basin_ambiguity_ratio_must_exceed_one():
    with np.testing.assert_raises(ValueError):
        basin_map(0.2, ambiguity_ratio=1.0)


def test_information_diagnostic_detects_rank_deficiency():
    # The third column duplicates the first, so only two directions are informed.
    sensitivity = np.array([[1.0, 0.0, 1.0], [0.0, 2.0, 0.0], [1.0, 1.0, 1.0]])
    report = information_from_sensitivity(
        sensitivity, column_names=("first", "second", "duplicate")
    )
    assert report["rank"] == 2
    assert report["n_parameters"] == 3
    assert report["condition_number"] == float("inf")
    assert report["pseudoinverse_used"] is False
    assert report["parameter_covariance_estimated"] is False
    assert report["correlation_schema_status"] == "deprecated alias"
    np.testing.assert_allclose(
        report["sensitivity_column_correlation"],
        report["correlation"],
    )
    assert np.isclose(report["sensitivity_column_correlation"][0][2], 1.0)
    assert len(report["unresolved_directions"]) == 1
    assert set(report["least_informed_direction"]["coefficients"]) == {
        "first",
        "second",
        "duplicate",
    }


def test_observation_operator_separates_observed_derived_and_latent_quantities():
    operator = experimental_observation_operator()
    assert operator["synthetic_scalar_proxy_design"] == ["V", "delta_pH", "G"]
    assert "not supplied" in operator["primary_realizable_design_schema_status"]
    assert set(operator["direct_observables"]) == {"V", "delta_pH", "G"}
    assert operator["derived_readouts"]["P"]["independent_information_channel"] is False
    assert "rho" in operator["latent_states"]
    assert "W" in operator["latent_states"]
    assert "not an experimental dose" in operator["imposed_input"]["sigma"]["status"]


def test_equal_budget_and_temporal_whitening_have_declared_shapes():
    # Two observables, three phases, and two parameters.
    phase_raw = np.arange(12, dtype=float).reshape(6, 2) + 1.0
    names = ("V", "G")
    noise = {"V": 5.0, "G": 0.05}
    independent = _whiten_phase_blocks(phase_raw, names, 3, noise, 0.0)
    correlated = _whiten_phase_blocks(phase_raw, names, 3, noise, 0.6)
    assert independent.shape == phase_raw.shape
    assert correlated.shape == phase_raw.shape
    assert not np.allclose(independent, correlated)

    mean_raw = np.array([[2.0, 1.0], [0.2, 0.3]])
    equal_budget, effective_noise = _equal_budget_mean_sensitivity(
        mean_raw, names, 3, noise, 0.0
    )
    np.testing.assert_allclose(effective_noise["V"], 5.0 / np.sqrt(3.0))
    np.testing.assert_allclose(effective_noise["G"], 0.05 / np.sqrt(3.0))
    np.testing.assert_allclose(
        equal_budget,
        mean_raw / np.array([effective_noise["V"], effective_noise["G"]])[:, None],
    )


def test_robustness_thresholds_keep_failures_in_total_denominator():
    rows = [
        {"success": True, "override_gap": 0.7, "delta_p_gap": 25.0},
        {"success": True, "override_gap": 0.4, "delta_p_gap": 30.0},
        {"success": False, "coexistence": False},
    ]
    output = robustness_threshold_sensitivity(
        rows, override_thresholds=(0.5,), delta_p_thresholds=(20.0,)
    )
    assert output == [
        {
            "override_gap_threshold": 0.5,
            "delta_p_gap_threshold_mV": 20.0,
            "coexistence_count": 1,
            "total_sample_count": 3,
            "successful_sample_count": 2,
            "conditional_design_fraction": 1 / 3,
        }
    ]


def test_spearman_outputs_raw_and_multiplicity_adjusted_values():
    rows = [
        {"p1": float(index), "p2": float(index % 3), "metric": float(index)}
        for index in range(12)
    ]
    report = spearman_global_sensitivity(rows, ("p1", "p2"), ("metric",))
    assert report["metric"]["p1"]["rho"] == 1.0
    for parameter in ("p1", "p2"):
        entry = report["metric"][parameter]
        assert entry["pvalue"] == entry["pvalue_raw"]
        assert 0.0 <= entry["qvalue_bh"] <= 1.0
        assert "exploratory" in entry["inference_scope"]


def test_latin_hypercube_is_reproducible_and_bounded():
    base = CircuitParameters()
    bounds = {
        "override_self_feedback": (0.7, 1.0),
        "override_width": (0.08, 0.16),
    }
    first = latin_hypercube_parameters(base, bounds, 8, seed=42)
    second = latin_hypercube_parameters(base, bounds, 8, seed=42)
    assert first == second
    assert all(0.7 <= sample.override_self_feedback <= 1.0 for sample in first)
    assert all(0.08 <= sample.override_width <= 0.16 for sample in first)


def test_default_robustness_bounds_match_physical_model_parameters():
    bounds = default_robustness_bounds()
    assert "coupling_override" not in bounds
    for required in (
        "override_authority_loss",
        "geometry_area_gain",
        "geometry_volume_gain",
        "geometry_cristae_gain",
        "geometry_leak_gain",
    ):
        assert required in bounds
        assert hasattr(CircuitParameters(), required)
    assert bounds["geometry_area_gain"][0] < 0.0 < bounds["geometry_area_gain"][1]
    dictionary = robustness_data_dictionary()
    assert dictionary["denominator_rule"].startswith("All sampled rows")
    assert set(dictionary["parameter_columns"]) == set(bounds)


def test_phase_resolved_design_can_add_information_rank():
    cycle_mean_sensitivity = np.array([[1.0, 0.0, 1.0], [0.0, 1.0, 0.0]])
    phase_sensitivity = np.vstack([cycle_mean_sensitivity, [0.0, 0.0, 1.0]])
    cycle_report = information_from_sensitivity(cycle_mean_sensitivity)
    phase_report = information_from_sensitivity(phase_sensitivity)
    cycle_content = _information_content_summary(cycle_report)
    phase_content = _information_content_summary(phase_report)
    assert cycle_content["rank"] == 2
    assert phase_content["rank"] == 3
    assert phase_content["trace"] > cycle_content["trace"]


def test_pseudo_arclength_crosses_fold_and_follows_unstable_cycles():
    auxiliary = np.full(4, 0.5)
    first_sigma = 0.25
    second_sigma = 0.16
    first_state = np.concatenate([[1.0 + np.sqrt(first_sigma)], auxiliary])
    second_state = np.concatenate([[1.0 + np.sqrt(second_sigma)], auxiliary])
    report = pseudo_arclength_shooting(
        SyntheticFoldModel,
        first_sigma,
        first_state,
        second_sigma,
        second_state,
        n_steps=18,
        arclength_step=0.06,
        min_arclength_step=0.005,
        max_arclength_step=0.08,
        sigma_scale=0.25,
        sigma_bounds=(-0.02, 0.6),
        bounds=(
            np.array([0.25, -2.0, -2.0, 0.0, 0.0]),
            np.array([2.5, 2.0, 2.0, 2.0, 1.0]),
        ),
        state_scales=np.ones(5),
        refine_initial_points=False,
        corrector_tolerance=2e-7,
        fold_multiplier_tolerance=0.12,
    )
    points = report["points"]
    assert report["termination"] == "requested_steps_completed"
    assert report["fold_candidates"]
    assert any(fold["floquet_consistent"] for fold in report["fold_candidates"])
    assert any(point["phase_state"][0] < 1.0 for point in points)
    assert any(not point["stable"] for point in points)
    # Every accepted point remains on sigma=(x0-1)^2 to shooting accuracy.
    for point in points:
        expected_sigma = (point["phase_state"][0] - 1.0) ** 2
        assert abs(point["sigma"] - expected_sigma) < 2e-5


def test_pseudo_arclength_can_defer_and_selectively_annotate_stability():
    auxiliary = np.full(4, 0.5)
    bounds = (
        np.array([0.25, -2.0, -2.0, 0.0, 0.0]),
        np.array([2.5, 2.0, 2.0, 2.0, 1.0]),
    )
    report = pseudo_arclength_shooting(
        SyntheticFoldModel,
        0.25,
        np.concatenate([[1.5], auxiliary]),
        0.16,
        np.concatenate([[1.4], auxiliary]),
        n_steps=3,
        arclength_step=0.05,
        sigma_scale=0.25,
        sigma_bounds=(-0.02, 0.6),
        bounds=bounds,
        state_scales=np.ones(5),
        refine_initial_points=False,
        compute_stability=False,
    )
    assert all(point["spectral_radius"] is None for point in report["points"])
    assert report["instrumentation"]["phase_map_evaluations"] > 0
    last_index = len(report["points"]) - 1
    annotated = annotate_pseudo_arclength_stability(
        report,
        SyntheticFoldModel,
        indices=(0, last_index),
        bounds=bounds,
    )
    assert annotated["points"][0]["spectral_radius"] is not None
    assert annotated["points"][last_index]["spectral_radius"] is not None
    assert all(
        annotated["points"][index]["spectral_radius"] is None
        for index in range(1, last_index)
    )
    assert annotated["stability_annotation"]["selected_indices"] == [0, last_index]
