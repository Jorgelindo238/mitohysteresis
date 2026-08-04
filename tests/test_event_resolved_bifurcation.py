from __future__ import annotations

import csv
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "artifacts" / "electrochemical_event_bifurcation.json"
CONTINUATION = (
    ROOT / "artifacts" / "electrochemical_event_bifurcation_continuation.csv"
)


def test_exploratory_scan_records_nominal_return_map_stability_and_itinerary():
    report = json.loads(REPORT.read_text(encoding="utf-8"))
    rows = list(csv.DictReader(CONTINUATION.open(encoding="utf-8")))
    nominal = [
        row
        for row in rows
        if abs(float(row["hysteresis_width_v"]) - 0.035) < 1e-12
    ]
    assert report["analysis"] == (
        "exploratory-event-resolved-threshold-width-response-scan-v2"
    )
    assert report["scan_parameter"]["bounded_interval_v"] == [
        0.005,
        0.13,
    ]
    assert len(nominal) == 2
    assert all(
        row["classification"] == "two_switch_periodic_orbit"
        for row in nominal
    )
    assert all(int(row["event_count"]) == 2 for row in nominal)
    assert all(
        float(row["dominant_saltation_multiplier_modulus"]) < 1.0
        for row in nominal
    )
    assert report["nominal_directional_consistency"]["same_classification"]


def test_switching_boundaries_are_bounded_and_do_not_overclaim_type():
    report = json.loads(REPORT.read_text(encoding="utf-8"))
    boundaries = report["itinerary_change_candidate_brackets"]
    assert boundaries
    assert any(
        "candidate" in boundary["candidate_mechanism"]
        for boundary in boundaries
    )
    assert all(
        boundary["bracket_width_v"] > 0
        and "not bifurcation evidence" in boundary["status"]
        for boundary in boundaries
    )
    assert report["unresolved_root_count"] > 0
    assert report["phase_zero_relay_states_observed"]
    assert "not bifurcation" in report["claim_boundary"]
    assert "phase-zero relay state" in report["claim_boundary"]
