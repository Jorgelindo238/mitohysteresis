"""Audit the manuscript-aligned PLOS submission artifacts.

Run this after all analyses, figures, the Word manuscript, and the submission
package have been rebuilt. Missing author-supplied metadata is reported but is
not fabricated by this audit.
"""

from __future__ import annotations

import hashlib
import json
import re
import zipfile
import csv
from pathlib import Path
from xml.etree import ElementTree

from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
MANUSCRIPT_DIR = ROOT / "manuscript"
SOURCE = MANUSCRIPT_DIR / "manuscript_plos_source.md"
DOCX = MANUSCRIPT_DIR / "manuscript_plos_computational_biology.docx"
STEP9 = MANUSCRIPT_DIR / "manuscript_plos_computational_biology_step9_current.docx"
FIGURE_DIR = MANUSCRIPT_DIR / "plos_figures"
PACKAGE_DIR = MANUSCRIPT_DIR / "submission_package"
S1_ARCHIVE = PACKAGE_DIR / "S1_Code_and_Data.zip"
EXPECTED_TITLE = (
    "Mitochondrial energetic hysteresis as a candidate organizing principle for "
    "cell-cycle-conditioned bioenergetic control"
)
MAIN_FIGURES = tuple(f"Fig{number}" for number in range(1, 7))
SUPPORTING_FIGURES: tuple[str, ...] = ()


def sha256_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


def sha256(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def section(text: str, name: str) -> str:
    match = re.search(
        rf"^# {re.escape(name)}\s*$\n+(.*?)(?=^# |\Z)",
        text,
        flags=re.MULTILINE | re.DOTALL,
    )
    if match is None:
        raise AssertionError(f"Missing manuscript section: {name}")
    return match.group(1).strip()


def word_count(text: str) -> int:
    return len(re.findall(r"\b[\w]+(?:[–—'-][\w]+)*\b", text, re.UNICODE))


def audit_source() -> dict[str, object]:
    text = SOURCE.read_text(encoding="utf-8")
    if text.splitlines()[0] != f"# {EXPECTED_TITLE}":
        raise AssertionError("Manuscript title does not match the active model title")

    abstract_words = word_count(section(text, "Abstract"))
    summary_words = word_count(section(text, "Author Summary"))
    if abstract_words > 300:
        raise AssertionError(f"Abstract exceeds 300 words: {abstract_words}")
    if not 150 <= summary_words <= 200:
        raise AssertionError(f"Author Summary must contain 150-200 words: {summary_words}")

    calls = re.findall(r"!\[Fig\s*(\d+)\]", text)
    captions = re.findall(r"^\*\*Fig\s+(\d+)\.", text, flags=re.MULTILINE)
    expected = [str(number) for number in range(1, 7)]
    if calls != expected or captions != expected:
        raise AssertionError(
            f"Expected ordered Figs 1-6 once each; calls={calls}, captions={captions}"
        )
    if "![S1 Fig]" in text or "**S1 Fig." in text:
        raise AssertionError("A standalone S1 figure remains in the manuscript")
    if re.search(r"(?:Fig|Figure)\s+(?:7|8|9)\b", text):
        raise AssertionError("Removed main-figure numbers 7-9 remain in the manuscript")

    forbidden = (
        "The revised model",
        "the earlier model",
        "our discussions",
        "three domain-focused",
        "reviewer requested",
        "cell-cycle-programmed bioenergetic control",
        "J_{\\mathrm{basal}}",
    )
    found = [phrase for phrase in forbidden if phrase.lower() in text.lower()]
    if found:
        raise AssertionError(f"Stale or editorial language remains: {found}")

    if text.count("**Table 1.") != 1:
        raise AssertionError("Table 1 must occur once")
    methods = section(text, "Materials and methods")
    if "**Table 1. Experimental status and operationalization" not in methods:
        raise AssertionError("Table 1 is not located in Materials and methods")
    if "b_0" not in methods or "1-b_0" not in methods:
        raise AssertionError("The fixed basal-source law is absent from Methods")
    if "b_0+(1-b_0)q" not in methods.replace(" ", ""):
        raise AssertionError("The residual-source law is not declared in Methods")
    if word_count(methods) > 1100:
        raise AssertionError("Materials and methods exceeds the verified compact page budget")

    author_summary = section(text, "Author Summary")
    outside_summary = text.replace(author_summary, "").lower()
    if "reprogram" in outside_summary or "cellular differentiation" in outside_summary:
        raise AssertionError(
            "Cell-state extension language must remain confined to Author Summary"
        )

    return {
        "title": EXPECTED_TITLE,
        "abstract_words": abstract_words,
        "author_summary_words": summary_words,
        "corresponding_author_email_present": bool(
            re.search(r"Corresponding author:.*\bemail\b.*@", text, re.IGNORECASE)
        ),
        "main_figure_count": len(expected),
        "supporting_figure_count": 0,
    }


def audit_numeric_artifacts() -> dict[str, object]:
    hybrid = json.loads(
        (ROOT / "artifacts" / "electrochemical_hybrid_numerics_validation.json").read_text(
            encoding="utf-8"
        )
    )
    forcing = json.loads(
        (ROOT / "artifacts" / "electrochemical_forcing_scenarios.json").read_text(
            encoding="utf-8"
        )
    )
    discrimination = json.loads(
        (ROOT / "artifacts" / "electrochemical_model_discrimination.json").read_text(
            encoding="utf-8"
        )
    )
    perturbations = json.loads(
        (ROOT / "artifacts" / "electrochemical_perturbation_scenarios.json").read_text(
            encoding="utf-8"
        )
    )
    slow = json.loads(
        (ROOT / "artifacts" / "energetic_state_reversal_validation.json").read_text(
            encoding="utf-8"
        )
    )
    manifest = json.loads(
        (ROOT / "artifacts" / "model_manifest.json").read_text(encoding="utf-8")
    )
    basal = hybrid["model_parameters"]["basal_pump_fraction"]
    if basal != 0.05:
        raise AssertionError(f"Unexpected basal-source fraction: {basal}")
    if not hybrid["cross_method_agreement"][
        "fixed_phase_return_map_locally_asymptotically_stable"
    ]:
        raise AssertionError("Hybrid local-stability cross-check is not satisfied")
    invariant = forcing["invariant_findings"]
    if invariant["unresolved_scenarios"] or not invariant["all_responses_reach_recurrent_cycle"]:
        raise AssertionError("Forcing-scenario recurrence audit is incomplete")
    if discrimination.get("extended_identifiability_outputs_refreshed_in_this_run") is not True:
        raise AssertionError("Extended identifiability/recovery artifacts are stale")
    perturbation_rows = {
        row["scenario"]: row for row in perturbations.get("scenarios", [])
    }
    if set(perturbation_rows) != {
        "nominal",
        "proton_leak_1.8x",
        "atp_linked_return_1.3x",
        "etc_source_0.6x",
        "etc_source_0.3x",
    }:
        raise AssertionError("Perturbation scenario artifact is incomplete")
    if perturbation_rows["etc_source_0.3x"]["switches_per_cycle"] != 0:
        raise AssertionError("Severe source-loss result no longer matches the manuscript")
    if slow["dose_duration"]["grid_points"] != 806 or slow["dose_duration"][
        "persistent_reversal_points"
    ] != 194:
        raise AssertionError("Fig 6 dose-duration counts no longer match the manuscript")
    if manifest["model_revision"] != "minimal-electrochemical-hysteresis-v0.2":
        raise AssertionError("Hash manifest describes a retired model")
    return {
        "basal_pump_fraction": basal,
        "fixed_phase_locally_stable": True,
        "forcing_scenarios": forcing["scenario_count"],
        "perturbation_scenarios": len(perturbation_rows),
        "slow_protocol_grid_points": slow["dose_duration"]["grid_points"],
        "extended_outputs_current": True,
    }


def audit_docx() -> dict[str, int]:
    if not DOCX.is_file() or not STEP9.is_file() or sha256(DOCX) != sha256(STEP9):
        raise AssertionError("Canonical Word manuscript and Step 9 current copy differ")
    with zipfile.ZipFile(DOCX) as archive:
        document_xml = archive.read("word/document.xml")
        footer_xml = b"".join(
            archive.read(name)
            for name in archive.namelist()
            if name.startswith("word/footer") and name.endswith(".xml")
        )
        media_hashes = {
            sha256_bytes(archive.read(name))
            for name in archive.namelist()
            if name.startswith("word/media/")
        }
    root = ElementTree.fromstring(document_xml)
    math_ns = "http://schemas.openxmlformats.org/officeDocument/2006/math"
    word_ns = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
    math_tag = lambda name: f"{{{math_ns}}}{name}"
    source_text = SOURCE.read_text(encoding="utf-8")
    expected_equations = len(re.findall(r"(?m)^\$\$\s*$", source_text)) // 2
    native_equations = sum(1 for _ in root.iter(math_tag("oMath")))
    empty_arguments = sum(
        1
        for node in root.iter(math_tag("e"))
        if len(node) == 0 and not "".join(node.itertext()).strip()
    )
    drawings = sum(1 for _ in root.iter(f"{{{word_ns}}}drawing"))
    if native_equations != expected_equations or empty_arguments:
        raise AssertionError(
            "Native Word equation audit failed: "
            f"source={expected_equations}, Word={native_equations}, empty={empty_arguments}"
        )
    if drawings != len(MAIN_FIGURES) + len(SUPPORTING_FIGURES):
        raise AssertionError(f"Unexpected embedded drawing count: {drawings}")
    if b"w:lnNumType" not in document_xml or b" PAGE " not in footer_xml:
        raise AssertionError("Continuous line or page numbering is absent")
    for label in (*MAIN_FIGURES, *SUPPORTING_FIGURES):
        if sha256(FIGURE_DIR / f"{label}.png") not in media_hashes:
            raise AssertionError(f"Word manuscript does not embed {label}")
    return {
        "native_equations": native_equations,
        "empty_math_arguments": empty_arguments,
        "embedded_figures": drawings,
        "native_fractions": sum(1 for _ in root.iter(math_tag("f"))),
        "native_superscripts": sum(1 for _ in root.iter(math_tag("sSup"))),
        "native_subscripts": sum(1 for _ in root.iter(math_tag("sSub"))),
    }


def audit_figures() -> dict[str, object]:
    labels = (*MAIN_FIGURES, *SUPPORTING_FIGURES)
    expected_files = {
        f"{label}.{extension}" for label in labels for extension in ("png", "tif")
    }
    actual_files = {
        path.name
        for pattern in ("Fig*", "S1_Fig*")
        for path in FIGURE_DIR.glob(pattern)
        if path.is_file()
    }
    if actual_files != expected_files:
        raise AssertionError(f"Unexpected prepared figure set: {sorted(actual_files)}")

    sizes: dict[str, list[int]] = {}
    for label in labels:
        png = FIGURE_DIR / f"{label}.png"
        tif = FIGURE_DIR / f"{label}.tif"
        with Image.open(png) as image:
            if image.width < 789:
                raise AssertionError(f"{label} is narrower than the PLOS minimum")
        with Image.open(tif) as image:
            dpi = image.info.get("dpi", (0.0, 0.0))
            if image.width > 2250 or image.height > 2625:
                raise AssertionError(f"{label} exceeds PLOS pixel dimensions")
            if not all(abs(float(value) - 300.0) < 0.1 for value in dpi):
                raise AssertionError(f"{label} is not tagged at 300 dpi: {dpi}")
            sizes[label] = [image.width, image.height]
        if tif.stat().st_size >= 10 * 1024 * 1024:
            raise AssertionError(f"{label} exceeds the 10 MB figure limit")
        packaged = PACKAGE_DIR / f"{label}.tif"
        if not packaged.is_file() or sha256(packaged) != sha256(tif):
            raise AssertionError(f"Packaged {label} differs from prepared TIFF")

    source_contract = {
        "Fig3_source_data.csv": 1000,
        "Fig3_event_source_data.csv": 2,
        "Fig4_source_data.csv": 4,
        "Fig5A_source_data.csv": 1000,
        "Fig5B_source_data.csv": 4002,
        "Fig5C_source_data.csv": 32,
        "Fig5D_source_data.csv": 32,
    }
    source_rows: dict[str, int] = {}
    for name, minimum in source_contract.items():
        path = ROOT / "artifacts" / name
        with path.open(newline="", encoding="utf-8") as stream:
            count = sum(1 for _ in csv.DictReader(stream))
        if count < minimum:
            raise AssertionError(f"Insufficient source data for {name}: {count}")
        source_rows[name] = count
    for name in (
        "Fig6_slow_state_source_data.csv",
        "Fig6_cycle_span_source_data.csv",
    ):
        path = ROOT / "artifacts" / name
        with path.open(newline="", encoding="utf-8") as stream:
            count = sum(1 for _ in csv.DictReader(stream))
        if count == 0:
            raise AssertionError(f"Missing source data for {name}")
        source_rows[name] = count
    return {"figure_dimensions_pixels": sizes, "source_data_rows": source_rows}


def audit_s1_archive() -> dict[str, object]:
    if not S1_ARCHIVE.is_file() or S1_ARCHIVE.stat().st_size >= 20 * 1024 * 1024:
        raise AssertionError("S1 archive is missing or exceeds 20 MB")
    with zipfile.ZipFile(S1_ARCHIVE) as archive:
        names = set(archive.namelist())
        manifest_text = archive.read("S1_MANIFEST_SHA256.txt").decode("utf-8")
        declared: dict[str, str] = {}
        for line in manifest_text.splitlines():
            digest, name = line.split("  ", 1)
            declared[name] = digest
        expected_declared = names - {"S1_MANIFEST_SHA256.txt"}
        if set(declared) != expected_declared:
            raise AssertionError("S1 internal manifest does not cover every payload file")
        for name, expected in declared.items():
            actual = sha256_bytes(archive.read(name))
            if actual != expected:
                raise AssertionError(f"S1 internal hash mismatch: {name}")
        forbidden = (
            "src/model_circuit.py",
            "src/simulation_circuit.py",
            "figures/generate_all_paper_figures.py",
            "analysis/formal_dynamics.py",
            "analysis/run_electrochemical_validation.py",
            "analysis/remove_deprecated_horsepower_aliases.py",
            "tests/test_deprecated_alias_removal.py",
            "tests/test_electrochemical_validation_artifact.py",
            "tests/test_electrochemical_validation_integration.py",
            "artifacts/electrochemical_minimal_validation.json",
        )
        if any(name in names for name in forbidden):
            raise AssertionError("Retired five-state model entered S1")
        required_fig6_data = {
            "artifacts/Fig6_slow_state_source_data.csv",
            "artifacts/Fig6_cycle_span_source_data.csv",
        }
        if not required_fig6_data.issubset(names):
            raise AssertionError("Main-text Fig 6 source data are absent from S1 Code and Data")
        if any("S1_Fig" in name for name in names):
            raise AssertionError("Retired standalone S1 Fig payload entered S1 Code and Data")
    return {
        "files": len(names),
        "size_bytes": S1_ARCHIVE.stat().st_size,
        "internal_manifest_entries": len(declared),
    }


def main() -> None:
    report = {
        "status": "pass",
        "source": audit_source(),
        "numerics": audit_numeric_artifacts(),
        "word": audit_docx(),
        "figures": audit_figures(),
        "s1_archive": audit_s1_archive(),
        "remaining_author_actions": [
            "add corresponding-author email and ORCID",
            "confirm author metadata, funding, competing interests, and code license",
            "provide at least four conflict-free reviewer suggestions",
            "deposit the exact release in a permanent public archive and add its DOI",
            "inspect the Editorial Manager compiled PDF",
        ],
    }
    report_path = ROOT / "artifacts" / "plos_submission_audit.json"
    report_path.write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
