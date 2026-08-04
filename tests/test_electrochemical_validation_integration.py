from __future__ import annotations

import numpy as np

from analysis.run_electrochemical_validation import (
    REFERENCE_SAMPLES_PER_CYCLE,
    _cycle_convergence,
    _hybrid_stability_reference,
)
from src.electrochemical_hysteresis import cycle_slice, simulate_cycle


def test_broad_validation_uses_the_manuscript_reference_sampling_contract():
    assert REFERENCE_SAMPLES_PER_CYCLE == 4000


def test_broad_cycle_recurrence_uses_phase_aligned_complete_cycles():
    result = simulate_cycle(cycles=4, steps_per_cycle=73)
    report = _cycle_convergence(result)
    latest = cycle_slice(result, -1, include_endpoint=True)
    previous = cycle_slice(result, -2, include_endpoint=True)
    assert len(result["time"][latest]) == len(result["time"][previous]) == 74
    np.testing.assert_allclose(
        result["time"][latest] - result["time"][latest][0],
        result["time"][previous] - result["time"][previous][0],
        atol=2e-15,
    )
    assert report["stability_inference"] == "none; recurrence diagnostic only"


def test_broad_validation_delegates_hybrid_stability_to_authoritative_artifact():
    reference = _hybrid_stability_reference()
    assert reference["analysis"] == "event-resolved-hybrid-numerics-v1"
    assert reference["event_itinerary"]["order_matches"]
    assert reference["cross_method_agreement"][
        "fixed_phase_return_map_locally_asymptotically_stable"
    ]
