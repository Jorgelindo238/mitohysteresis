"""Scientific, editorial, and packaging consistency checks for Scientific Reports."""

from __future__ import annotations

import csv
import hashlib
import json
import re
from pathlib import Path
from zipfile import ZipFile

from docx import Document
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
ARTIFACTS = ROOT / "artifacts"
SREP_FIGURES = ROOT / "figures" / "scientific_reports"
PACKAGE = ROOT / "manuscript" / "submission_package_scientific_reports"
MANUSCRIPT_DOCX = PACKAGE / "02_Manuscript_Scientific_Reports.docx"
COVER_DOCX = PACKAGE / "01_Cover_Letter_Scientific_Reports.docx"
SUPP_ZIP = PACKAGE / "Supplementary_Code_and_Data.zip"
CHECKSUMS_TXT = PACKAGE / "SHA256SUMS.txt"


def _require_package() -> None:
    if not MANUSCRIPT_DOCX.is_file():
        pytest.skip(
            "Scientific Reports DOCX is distributed separately from Supplementary_Code_and_Data.zip"
        )


def _docx() -> Document:
    _require_package()
    return Document(MANUSCRIPT_DOCX)


def _full_text(doc: Document) -> str:
    return "\n".join(p.text for p in doc.paragraphs)


def _section_text(doc: Document, heading: str) -> str:
    collecting = False
    chunks: list[str] = []
    for para in doc.paragraphs:
        if para.style.name == "Heading 1":
            if collecting:
                break
            if para.text.strip() == heading:
                collecting = True
            continue
        if collecting and para.text.strip():
            chunks.append(para.text.strip())
    assert chunks, f"Section not found: {heading}"
    return "\n".join(chunks)


def test_scientific_reports_frontmatter_word_limits_and_size() -> None:
    doc = _docx()
    assert doc.paragraphs[0].text.strip() == (
        "A two-threshold model of mitochondrial energetic hysteresis "
        "under cell-cycle forcing"
    )
    abstract = _section_text(doc, "Abstract")
    abstract_body = "\n".join(
        line for line in abstract.splitlines() if not line.startswith("Keywords:")
    )
    assert len(abstract_body.split()) <= 200
    assert not re.search(r"\[\d+(?:[,\-–]\d+)*\]", abstract_body)

    main_words = 0
    legend_counts: list[int] = []
    for section_name in ("Introduction", "Results", "Discussion"):
        for line in _section_text(doc, section_name).splitlines():
            if re.match(r"^Figure [1-6]\.", line):
                legend_counts.append(len(line.split()))
            else:
                main_words += len(line.split())
    assert main_words <= 4500
    assert len(legend_counts) == 6
    assert max(legend_counts) <= 350
    assert MANUSCRIPT_DOCX.stat().st_size <= 3_000_000


def test_embedded_figures_match_publication_pngs_and_lowercase_panels() -> None:
    doc = _docx()
    full = _full_text(doc)
    assert not re.search(r"\bFig [1-6]\b", full)
    assert not re.search(r"Fig\.\s*[1-6][A-F]\b", full)
    assert not re.search(r"\([A-F](?:[–,-][A-F])?\)", full)

    with ZipFile(MANUSCRIPT_DOCX) as zf:
        media = sorted(n for n in zf.namelist() if n.startswith("word/media/"))
        assert len(media) == 6
        embedded_hashes = {
            hashlib.sha256(zf.read(name)).hexdigest() for name in media
        }
    expected_hashes = {
        hashlib.sha256((SREP_FIGURES / f"Fig{i}.png").read_bytes()).hexdigest()
        for i in range(1, 7)
    }
    assert embedded_hashes == expected_hashes


def test_editorial_compliance_methods_code_url_and_references() -> None:
    doc = _docx()
    full = _full_text(doc)
    methods = _section_text(doc, "Methods")

    assert "Materials and methods" not in full
    assert "pandas" not in full.lower()
    assert "Threshold-width continuation" not in full
    assert "PLOS Computational Biology" not in full
    assert "Dzbęk" not in full
    assert "—" not in full
    assert all(p.alignment != 3 for p in doc.paragraphs)

    assert "Table 1" in methods
    assert len(doc.tables) == 1
    assert "https://github.com/Jorgelindo238/mitohysteresis" in _section_text(
        doc, "Code Availability"
    )
    assert "Matplotlib" in _section_text(doc, "Acknowledgements")

    for token in (
        "Python 3.14.10",
        "NumPy 2.4.3",
        "SciPy 1.17.1",
        "Matplotlib 3.10.7",
        "Pillow 11.3.0",
        "python-docx 1.2.0",
        "pytest 9.0.2",
        "https://scipy.org",
    ):
        assert token in methods

    # Verify Eq. 8 OMML matches the exact implemented slow-state ODE
    omml_paras = [
        p for p in doc.paragraphs if p._p.xpath('.//*[local-name()="oMathPara"]')
    ]
    assert len(omml_paras) == 8
    eq8_text = "".join(
        omml_paras[-1]._p.xpath('.//*[local-name()="t"]/text()')
    )
    assert "4z(1−z)(z−θ)" in eq8_text
    assert "res" in eq8_text and "rec" in eq8_text

    # Verify all 39 references follow Scientific Reports style (italic journal, bold volume+comma, DOI)
    ref_idx = next(
        i for i, p in enumerate(doc.paragraphs) if p.text.strip() == "References"
    )
    ack_idx = next(
        i for i, p in enumerate(doc.paragraphs) if p.text.strip() == "Acknowledgements"
    )
    refs = doc.paragraphs[ref_idx + 1 : ack_idx]
    assert len(refs) == 39
    refs_text = "\n".join(r.text for r in refs)
    assert "Desmaison, P.-J. & Bertolin, G." in refs_text
    assert "10.1038/s42003-026-11029-7" in refs_text
    assert "Dzbek, J. & Korzeniewski, B." in refs_text
    for ref in refs:
        bold_runs = [run.text for run in ref.runs if run.bold]
        italic_runs = [run.text for run in ref.runs if run.italic]
        assert bold_runs and bold_runs[0].endswith(","), ref.text
        assert italic_runs, ref.text


def test_nominal_hybrid_and_perturbation_numbers_match_phase2_artifacts() -> None:
    doc = _docx()
    full = _full_text(doc)

    hybrid = json.loads(
        (ARTIFACTS / "electrochemical_hybrid_numerics_validation.json").read_text(
            encoding="utf-8"
        )
    )
    pp = hybrid["periodic_point"]
    events = hybrid["event_itinerary"]["events"]
    eigs = hybrid["saltation_monodromy"]["eigenvalues"]
    for token in (
        f"{pp['delta_psi_v'] * 1000:.3f}",
        f"{pp['delta_pH']:.6f}",
        f"{events[0]['time_cycles']:.6f}",
        f"{events[1]['time_cycles']:.6f}",
        f"{eigs[0]['modulus']:.6f}",
        f"{eigs[1]['modulus']:.6f}",
    ):
        assert token in full

    pert = json.loads(
        (ARTIFACTS / "electrochemical_perturbation_scenarios.json").read_text(
            encoding="utf-8"
        )
    )
    rows = {row["scenario"]: row for row in pert["scenarios"]}
    leak = rows["proton_leak_1.8x"]
    atp = rows["atp_linked_return_1.3x"]
    mod = rows["etc_source_0.6x"]
    sev = rows["etc_source_0.3x"]
    assert mod["detected_period_cycles"] == 2
    assert mod["switches_per_cycle"] == pytest.approx(1.0)
    for token in (
        f"{leak['duty_fraction']:.3f}",
        f"{leak['mean_delta_p_mV']:.2f}",
        f"{atp['duty_fraction']:.3f}",
        f"{atp['mean_delta_p_mV']:.2f}",
        "period-2",
        f"{mod['duty_fraction']:.3f}",
        f"{mod['mean_delta_p_mV']:.2f}",
        f"{mod['mean_pump_flux_equivalent']:.4f}",
        f"{mod['mean_return_flux_equivalent']:.4f}",
        f"{sev['min_delta_p_mV']:.2f}",
        f"{sev['max_delta_p_mV']:.2f}",
        f"{sev['mean_delta_p_mV']:.2f}",
        f"\u2212{abs(sev['upper_threshold_margin_mV']):.2f}",
    ):
        assert token in full, token


def test_lhs_screen_blind_discrimination_recovery_and_slow_state_match_artifacts() -> None:
    doc = _docx()
    full = _full_text(doc)

    # 7D LHS boundedness & closure screen
    lhs = json.loads(
        (ARTIFACTS / "electrochemical_boundedness_screen.json").read_text(
            encoding="utf-8"
        )
    )["screen"]
    assert lhs["sampling_method"] == "scipy.stats.qmc.LatinHypercube"
    for token in (
        f"{lhs['accepted']}/{lhs['draws']}",
        f"{lhs['period1_two_switch_draws']}/{lhs['draws']}",
        f"{lhs['period1_two_switch_fraction'] * 100:.1f}%",
        f"{lhs['subharmonic_or_unlocked_draws']}/{lhs['draws']}",
        "scipy.stats.qmc.LatinHypercube",
        "b0=0.075",
    ):
        assert token in full, token

    # Blind broad-start model discrimination
    disc = json.loads(
        (ARTIFACTS / "electrochemical_model_discrimination.json").read_text(
            encoding="utf-8"
        )
    )
    assert disc["calibration_design"]["oracle_starts_used"] is False
    comp = {row["controller_kind"]: row for row in disc["controller_comparison"]}
    relay = comp["two_threshold_relay"]
    relax = comp["single_threshold_relaxation"]
    sig = comp["memoryless_sigmoid"]
    for token in (
        f"{relay['calibration_weighted_rss']:.2f}",
        f"\u2212{abs(relay['total_heldout_gaussian_nll']):.2f}",
        f"{relay['mean_heldout_trajectory_nrmse']:.4f}",
        f"{relay['mean_heldout_event_time_mae_cycles']:.4f}",
        f"{relax['delta_heldout_gaussian_nll']:.2f}",
        f"{relax['delta_heldout_nll_per_observation']:.2f}",
        f"{sig['delta_heldout_gaussian_nll']:.2f}",
        f"{sig['delta_heldout_nll_per_observation']:.2f}",
        "3/3",
        "2222.04",
        "2.77",
    ):
        assert token in full, token

    # 10/10 blind parameter recovery medians & 5th-95th percentile ranges
    with (ARTIFACTS / "electrochemical_parameter_recovery.csv").open(
        encoding="utf-8"
    ) as f:
        rec_rows = list(csv.DictReader(f))
    by_param: dict[str, list[float]] = {}
    for row in rec_rows:
        by_param.setdefault(row["parameter"], []).append(
            abs(float(row["relative_error"])) * 100.0
        )
    for values in by_param.values():
        arr = np.asarray(values, dtype=float)
        assert f"{np.median(arr):.2f}%" in full
        assert f"{np.percentile(arr, 5):.2f}–{np.percentile(arr, 95):.2f}%" in full

    # Slow-state DOP853 reversal validation
    slow = json.loads(
        (ARTIFACTS / "energetic_state_reversal_validation.json").read_text(
            encoding="utf-8"
        )
    )
    assert str(slow["dose_duration"]["persistent_reversal_points"]) in full
    assert str(slow["dose_duration"]["grid_points"]) in full
    assert "1.11×10⁻¹⁶" in full


def test_package_checksums_and_supplementary_zip_integrity() -> None:
    _require_package()
    assert COVER_DOCX.is_file()
    assert SUPP_ZIP.is_file()
    assert CHECKSUMS_TXT.is_file()

    # Verify SHA256SUMS.txt matches every file in submission_package_scientific_reports/
    lines = [
        line.strip()
        for line in CHECKSUMS_TXT.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    recorded = {rel: digest for digest, rel in (line.split("  ", 1) for line in lines)}
    actual_files = {
        path.relative_to(PACKAGE).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(PACKAGE.rglob("*"))
        if path.is_file()
        and path.name != "SHA256SUMS.txt"
        and not path.name.startswith("~$")
    }
    assert recorded == actual_files

    # Verify Supplementary_Code_and_Data.zip: <= 50 MB, zero PLOS files/strings, exact internal manifest & disk manifest parity
    assert SUPP_ZIP.stat().st_size <= 50_000_000
    with ZipFile(SUPP_ZIP) as zf:
        names = set(zf.namelist())
        assert "SUPPLEMENTARY_README.txt" in names
        assert "MANIFEST_SHA256.txt" in names
        assert not any("plos" in name.lower() for name in names)

        manifest_lines = [
            line.strip()
            for line in zf.read("MANIFEST_SHA256.txt").decode("utf-8").splitlines()
            if line.strip()
        ]
        expected_hashes = {
            rel: digest for digest, rel in (line.split("  ", 1) for line in manifest_lines)
        }
        payload_names = names - {"MANIFEST_SHA256.txt"}
        assert set(expected_hashes) == payload_names
        for rel in payload_names:
            assert hashlib.sha256(zf.read(rel)).hexdigest() == expected_hashes[rel], rel

        for doc_key in (
            "SUPPLEMENTARY_README.txt",
            "README.md",
            "artifacts/model_manifest.json",
        ):
            content = zf.read(doc_key).decode("utf-8")
            assert "PLOS Computational Biology" not in content
            assert (
                "Mitochondrial energetic hysteresis as a candidate organizing principle"
                not in content
            )

        assert (
            zf.read("artifacts/model_manifest.json")
            == (ARTIFACTS / "model_manifest.json").read_bytes()
        )
