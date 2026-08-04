import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "manuscript" / "manuscript_plos_source.md"
ARTIFACTS = ROOT / "artifacts"


def _text() -> str:
    return SOURCE.read_text(encoding="utf-8")


def _section(text: str, start: str, end: str) -> str:
    return text.split(start, 1)[1].split(end, 1)[0]


def test_title_and_primary_claim_are_evidence_bounded() -> None:
    text = _text()
    assert text.startswith(
        "# Mitochondrial energetic hysteresis as a candidate organizing principle "
        "for cell-cycle-conditioned bioenergetic control"
    )
    assert "cell-cycle-programmed bioenergetic control" not in text
    assert "computational sufficiency" in text
    assert "No primary experimental dataset was generated or analyzed" in text


def test_current_basal_source_equation_and_observation_contract_are_consistent() -> None:
    text = _text()
    assert "b_0" in text
    assert "b0=0.05" in text or "b0 = 0.05" in text
    assert "1-b_0" in text or "1 - b_0" in text
    assert "J_{\\mathrm{basal}}" not in text
    methods = _section(text, "# Materials and methods", "# Data Availability")
    compact = methods.replace(" ", "")
    assert "b_0+(1-b_0)q" in compact
    assert "The states are not raw fluorescence signals" in methods
    assert "is not a third independent measurement" in methods
    assert len(methods.split()) <= 1000


def test_nominal_hybrid_numbers_match_current_basal_model() -> None:
    text = _text()
    for current in ("126.075", "0.599957", "0.262706", "0.913852", "0.561680", "0.849609"):
        assert current in text
    for stale in ("133.418", "0.611707", "0.196936", "0.805822", "0.352227", "0.848625"):
        assert stale not in text


def test_hybrid_and_discrimination_wording_matches_evidence() -> None:
    text = _text()
    assert "fixed-phase return map" in text
    assert "neutral time-shift direction" in text
    assert "local orbital contraction" not in text
    assert "Bounded event-resolved continuation" not in text
    assert "threshold-width response scan" in text
    assert "global branch continuation" not in text
    for value in ("\u2212460.34", "1212.61", "1835.62", "0.0272", "0.328", "0.409"):
        assert value in text
    for stale in ("\u2212447.15", "1100.44", "1566.15", "1836.47", "0.0460", "0.314", "0.369"):
        assert stale not in text
    assert "65.4" not in text


def test_reported_perturbation_values_match_active_artifact() -> None:
    text = _text()
    report = json.loads(
        (ARTIFACTS / "electrochemical_perturbation_scenarios.json").read_text(
            encoding="utf-8"
        )
    )
    rows = {row["scenario"]: row for row in report["scenarios"]}
    assert len(rows) == 5
    leak = rows["proton_leak_1.8x"]
    atp = rows["atp_linked_return_1.3x"]
    moderate_source = rows["etc_source_0.6x"]
    severe_source = rows["etc_source_0.3x"]
    for expected in (
        f"{leak['relay_on_fraction']:.3f}",
        f"{leak['mean_delta_p_mV']:.2f}",
        f"{atp['relay_on_fraction']:.3f}",
        f"{atp['mean_delta_p_mV']:.2f}",
        f"{moderate_source['mean_delta_p_mV']:.2f}",
        f"{severe_source['min_delta_p_mV']:.2f}",
        f"{severe_source['max_delta_p_mV']:.2f}",
        f"{severe_source['mean_delta_p_mV']:.2f}",
        f"\u2212{abs(severe_source['upper_threshold_margin_mV']):.2f}",
    ):
        assert expected in text
    assert leak["switches_per_cycle"] == atp["switches_per_cycle"] == 2
    assert severe_source["switches_per_cycle"] == 0


def test_main_figures_and_prospective_slow_extension_are_separated() -> None:
    text = _text()
    results = _section(text, "# Results", "# Discussion")
    assert "![Fig 6]" in results
    assert "## An imposed slow-state extension" in results
    assert "S1 Fig" not in text
    supporting = text.split("# Supporting information", 1)[1].strip()
    assert supporting.startswith("S1 Code and Data.")
    assert "![" not in supporting
    assert "## Supporting" not in supporting
    assert "(A\u2013E)" not in text


def test_differentiation_and_reprogramming_are_confined_to_author_summary() -> None:
    text = _text()
    author_summary = _section(text, "# Author Summary", "# Introduction")
    outside = text.replace(author_summary, "")
    assert "differenti" in author_summary.lower()
    assert "reprogram" in author_summary.lower()
    outside_lower = outside.lower()
    assert "cellular differentiation" not in outside_lower
    assert "cell differentiation" not in outside_lower
    assert "reprogram" not in outside_lower


def test_no_conversation_or_revision_meta_language() -> None:
    lowered = _text().lower()
    for phrase in (
        "the revised model",
        "the earlier model",
        "our discussions",
        "three domain-focused",
        "reviewer requested",
    ):
        assert phrase not in lowered


def test_conclusion_preserves_the_requested_evidence_boundary() -> None:
    text = _text()
    conclusion = _section(text, "# Conclusion", "# Materials and methods").strip()
    assert conclusion.endswith(
        "The current evidence is computational. Formal hybrid stability and "
        "structural identifiability require further mathematical analysis and "
        "biological robustness."
    )


def test_author_contributions_preserve_author_instructions() -> None:
    text = _text()
    assert "JdVM designed the study, ran the simulations, and wrote the manuscript." in text
    assert "LS reviewed the study and wrote parts of the manuscript." in text
    assert (
        "MJ reviewed the study and implemented the mathematical descriptions "
        "and control-theory aspects."
    ) in text
