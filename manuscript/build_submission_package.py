"""Build the PLOS Computational Biology upload and author-check package."""

from __future__ import annotations

import hashlib
import shutil
import zipfile
from datetime import date
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_COLOR_INDEX
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt


ROOT = Path(__file__).resolve().parents[1]
MANUSCRIPT_DIR = ROOT / "manuscript"
PACKAGE_DIR = MANUSCRIPT_DIR / "submission_package"
MANUSCRIPT_SOURCE = (
    MANUSCRIPT_DIR / "manuscript_plos_computational_biology_step9_current.docx"
)
FIGURE_DIR = MANUSCRIPT_DIR / "plos_figures"

FULL_TITLE = (
    "Mitochondrial energetic hysteresis as a candidate organizing principle for "
    "cell-cycle-conditioned bioenergetic control"
)
SHORT_TITLE = "Candidate mitochondrial energetic hysteresis"
FIGURE_COUNT = 6
SUPPORTING_FIGURES: tuple[str, ...] = ()


def configure(document: Document) -> None:
    section = document.sections[0]
    section.top_margin = Inches(0.8)
    section.bottom_margin = Inches(0.8)
    section.left_margin = Inches(0.9)
    section.right_margin = Inches(0.9)
    normal = document.styles["Normal"]
    normal.font.name = "Arial"
    normal.font.size = Pt(11)
    normal.paragraph_format.space_after = Pt(7)
    normal.paragraph_format.line_spacing = 1.15
    document.styles["Title"].font.name = "Arial"
    document.styles["Title"].font.size = Pt(16)
    for name, size in (("Heading 1", 14), ("Heading 2", 12)):
        document.styles[name].font.name = "Arial"
        document.styles[name].font.size = Pt(size)


def add_placeholder(paragraph, text: str) -> None:
    run = paragraph.add_run(text)
    run.font.highlight_color = WD_COLOR_INDEX.YELLOW
    run.bold = True


def shade(cell, fill: str = "D9EAF7") -> None:
    element = OxmlElement("w:shd")
    element.set(qn("w:fill"), fill)
    cell._tc.get_or_add_tcPr().append(element)


def add_table(document: Document, headers: list[str], rows: list[list[str]]) -> None:
    table = document.add_table(rows=1, cols=len(headers))
    table.style = "Table Grid"
    for index, value in enumerate(headers):
        cell = table.rows[0].cells[index]
        cell.text = value
        shade(cell)
        for run in cell.paragraphs[0].runs:
            run.bold = True
    for values in rows:
        cells = table.add_row().cells
        for index, value in enumerate(values):
            cells[index].text = value
    document.add_paragraph()


def build_cover_letter() -> Path:
    document = Document()
    configure(document)
    document.add_paragraph(date.today().strftime("%B %d, %Y"))
    document.add_paragraph("Editors\nPLOS Computational Biology")
    subject = document.add_paragraph()
    subject.add_run("Re: Research Article submission—").bold = True
    subject.add_run(FULL_TITLE)
    document.add_paragraph("Dear Editors,")
    document.add_paragraph(
        "We submit this manuscript for consideration as a Research Article in "
        "PLOS Computational Biology. It asks whether a capacitive representation "
        "of the inner mitochondrial membrane and a two-threshold relay acting on "
        "a normalized electron transport chain proton-pumping term can organize "
        "history-dependent bioenergetic control across the cell cycle."
    )
    document.add_paragraph(
        "The fast model contains two continuous bioenergetic states corresponding "
        "to the positive magnitude of the mitochondrial inner membrane potential "
        "and the matrix-minus-intermembrane-space pH difference. Their "
        "Nernst-weighted sum gives protonmotive force. Seven "
        "adjustable parameters specify the two effective relaxation times, normalized "
        "ATP-linked proton-return and leak coefficients, cell-cycle ETC-source-gain "
        "modulation, and two relay thresholds. A fixed normalized residual-source "
        "coefficient prevents the inactive relay state from implying zero modeled "
        "source; its nominal value is a high-contrast convention rather than a "
        "physiological ETC fraction."
    )
    document.add_paragraph(
        "The nominal two-event orbit was evaluated with exact phase segmentation, "
        "relay-event root localization, an event-resolved Poincaré map, and "
        "saltation matrices. Both linearizations give the same multipliers, "
        "providing consistent numerical evidence for local asymptotic stability of "
        "the fixed-phase return map on the retained itinerary; the autonomous "
        "clock-neutral multiplier is outside this forced-map formulation. Synthetic "
        "held-out comparisons favored the generating two-threshold family over "
        "refitted memoryless and finite-relaxation competitors. Conditional "
        "coefficient analysis, noisy synthetic "
        "recovery, and structural-choice analyses state explicitly which conclusions "
        "depend on known inputs, known relay events, and fixed closure conventions."
    )
    document.add_paragraph(
        "A one-state slow subsystem is included only as a prospective extension. "
        "Its bistability is imposed rather than inferred, and it is not part of the "
        "primary mechanistic evidence for the fast relay."
    )
    document.add_paragraph(
        "The code, tests, dependency specifications, machine-readable results, and "
        "figure sources are supplied as S1 Code and Data. No primary human, animal, "
        "tissue, or experimental dataset was generated. Figs 1 and 2 are "
        "author-designed schematics; Figs 3–5 were rendered from fast-model "
        "artifacts, and Fig 6 shows the explicitly prospective slow extension."
    )
    confirmation = document.add_paragraph()
    add_placeholder(
        confirmation,
        "AUTHOR CONFIRMATION REQUIRED: all authors approve the submission; the work "
        "is original, unpublished, and not under consideration elsewhere.",
    )
    document.add_paragraph(
        "The authors declare no competing interests, subject to final confirmation "
        "by every author."
    )
    document.add_paragraph("Thank you for considering this work.\n\nSincerely,")
    document.add_paragraph("Jorgelindo da Veiga Moreira\nCorresponding author")
    contact = document.add_paragraph()
    add_placeholder(contact, "EMAIL AND ORCID TO BE INSERTED")
    path = PACKAGE_DIR / "01_Cover_Letter_PLOS_CompBio.docx"
    document.save(path)
    return path


def build_companion() -> Path:
    document = Document()
    configure(document)
    title = document.add_paragraph(style="Title")
    title.alignment = WD_ALIGN_PARAGRAPH.CENTER
    title.add_run("PLOS Computational Biology submission-form companion")
    note = document.add_paragraph()
    add_placeholder(
        note,
        "Internal worksheet—do not upload. Yellow entries require author confirmation.",
    )

    document.add_heading("1. Article information", level=1)
    add_table(
        document,
        ["Field", "Recommended entry"],
        [
            ["Article type", "Research Article"],
            ["Journal section", "Cell Biology & Physiology"],
            ["Full title", FULL_TITLE],
            ["Short title", SHORT_TITLE],
            [
                "Keywords",
                "mitochondrial bioenergetics; protonmotive force; membrane potential; "
                "pH; hybrid control; hysteresis; cell cycle; systems biology",
            ],
        ],
    )

    document.add_heading("2. Upload map", level=1)
    add_table(
        document,
        ["File", "Item type", "Description"],
        [
            ["01_Cover_Letter_PLOS_CompBio.docx", "Cover Letter", "Letter to editors"],
            [
                "02_Manuscript_PLOS_CompBio.docx",
                "Manuscript",
                "Double-spaced Word manuscript with equations and embedded figures",
            ],
            ["Fig1.tif–Fig6.tif", "Figure", "Upload each 300-dpi TIFF separately"],
            [
                "S1_Code_and_Data.zip",
                "Supporting Information",
                "Code, tests, artifacts, and figure source data",
            ],
        ],
    )

    document.add_heading("3. Author metadata and CRediT", level=1)
    add_table(
        document,
        ["Author", "Affiliation", "Proposed CRediT roles", "Required metadata"],
        [
            [
                "Jorgelindo da Veiga Moreira",
                "Polytechnique Montréal",
                "Conceptualization; Methodology; Software; Formal analysis; "
                "Investigation; Visualization; Writing – original draft; "
                "Writing – review & editing",
                "Email and ORCID",
            ],
            [
                "Laurent Schwartz",
                "Assistance Publique–Hôpitaux de Paris",
                "Conceptualization; Writing – original draft; "
                "Writing – review & editing",
                "Email and ORCID if available",
            ],
            [
                "Mario Jolicoeur",
                "Polytechnique Montréal",
                "Methodology; Software; Formal analysis; Validation; "
                "Writing – review & editing",
                "Email and ORCID if available",
            ],
        ],
    )

    document.add_heading("4. Declaration fields", level=1)
    add_table(
        document,
        ["Form item", "Draft answer or author action"],
        [
            [
                "Ethics",
                "No human participants, animals, tissues, or identifiable personal "
                "data were used.",
            ],
            [
                "Data availability",
                "S1 Code and Data is the current manuscript-aligned archive. "
                "Deposit this exact release in a permanent versioned repository and "
                "insert its DOI before submission.",
            ],
            ["Competing interests", "No competing interests. [CONFIRM ALL AUTHORS]"],
            ["Funding", "[AUTHOR INPUT REQUIRED FOR PLOS FINANCIAL DISCLOSURE]"],
            [
                "Copyrighted figures",
                "No third-party material; Figs 1–2 are author-designed schematics "
                "and Figs 3–6 are model outputs.",
            ],
            ["Originality", "[CONFIRM ORIGINALITY AND NO SIMULTANEOUS CONSIDERATION]"],
        ],
    )

    document.add_heading("5. Reviewer expertise coverage", level=1)
    add_table(
        document,
        ["Slot", "Expertise", "Author action"],
        [
            ["1", "Mitochondrial bioenergetics and calibrated ΔΨm/ΔpH", "Verify reviewer"],
            ["2", "Cell-cycle bioenergetics and mitochondrial signalling", "Verify reviewer"],
            ["3", "Hybrid dynamical systems, relay control, and stroboscopic maps", "Verify reviewer"],
            [
                "4",
                "Parameter identifiability, experimental calibration, and model "
                "discrimination",
                "Verify reviewer",
            ],
        ],
    )

    document.add_heading("6. Final approval sequence", level=1)
    for item in (
        "Resolve every bracketed placeholder.",
        "Deposit and cite the versioned code archive.",
        "Verify all uploaded figures and extracted metadata.",
        "Inspect the Editorial Manager PDF, including every equation and table.",
        "Obtain approval of the compiled submission from all authors.",
    ):
        document.add_paragraph(item, style="List Number")

    path = PACKAGE_DIR / "Submission_Form_Companion_DO_NOT_UPLOAD.docx"
    document.save(path)
    return path


def supporting_files() -> list[Path]:
    # This is a positive allowlist. In particular, the archived five-state
    # geometry model (src/model_circuit.py and its analyses) must not enter the
    # manuscript-aligned S1 archive.
    required_relative = [
        "README.md",
        "LICENSE",
        "pyproject.toml",
        "requirements.txt",
        "requirements-lock.txt",
        "figures/generate_electrochemical_replan.py",
        "figures/generate_energetic_state_reversal_figures.py",
        "figures/prepare_minimal_reference_figures.py",
        "figures/source/Fig2_reworked_user_2026-07-28.png",
        "figures/reference/Fig1_reference.png",
        "figures/reference/Fig1_reference_minimal.png",
        "figures/reference/Fig2_reference.png",
        "figures/reference/Fig2_reference_minimal.png",
        "manuscript/manuscript_plos_source.md",
        "manuscript/requirements.txt",
        "manuscript/build_plos_docx.py",
        "manuscript/build_submission_package.py",
        "src/__init__.py",
        "src/electrochemical_hysteresis.py",
        "src/energetic_state_reversal.py",
        "src/experimental_observation.py",
        "analysis/build_manifest.py",
        "analysis/run_hybrid_numerics_validation.py",
        "analysis/run_electrochemical_boundedness_screen.py",
        "analysis/run_electrochemical_perturbation_scenarios.py",
        "analysis/run_biological_forcing_scenarios.py",
        "analysis/run_event_resolved_bifurcation.py",
        "analysis/electrochemical_model_discrimination.py",
        "analysis/run_model_discrimination_identifiability.py",
        "analysis/run_experimental_observation_contract.py",
        "analysis/run_energetic_state_reversal.py",
        "tests/test_electrochemical_hysteresis.py",
        "tests/test_electrochemical_boundedness_screen.py",
        "tests/test_basal_source_forcing_scenarios.py",
        "tests/test_event_resolved_bifurcation.py",
        "tests/test_hybrid_numerics_remediation.py",
        "tests/test_model_discrimination_identifiability.py",
        "tests/test_experimental_observation.py",
        "tests/test_energetic_state_reversal.py",
        "tests/test_frontmatter_contract.py",
        "tests/test_figure2_contract.py",
        "tests/test_primary_fast_model_figures.py",
        "tests/test_manuscript_scientific_consistency.py",
        "tests/test_active_model_manifest.py",
        "artifacts/electrochemical_hybrid_numerics_validation.json",
        "artifacts/electrochemical_forcing_scenarios.json",
        "artifacts/electrochemical_event_bifurcation.json",
        "artifacts/electrochemical_model_discrimination.json",
        "artifacts/electrochemical_multiscale_identifiability.json",
        "artifacts/experimental_observation_operator.json",
        "artifacts/energetic_state_reversal_validation.json",
        "artifacts/model_manifest.json",
    ]
    required = [ROOT / value for value in required_relative]
    missing = [str(path.relative_to(ROOT)) for path in required if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing supporting-information files: {missing}")

    # Include all manuscript-aligned numerical/source-data artifacts while
    # excluding unrelated legacy artifacts by construction.
    artifact_patterns = (
        "electrochemical_*.json",
        "electrochemical_*.csv",
        "energetic_state_reversal_*.json",
        "energetic_state_reversal_*.csv",
        "experimental_observation_operator.json",
        "Fig3*_source_data.csv",
        "Fig4*_source_data.csv",
        "Fig5*_source_data.csv",
        "Fig6_slow_state_source_data.csv",
        "Fig6_cycle_span_source_data.csv",
    )
    artifact_files = {
        path
        for pattern in artifact_patterns
        for path in (ROOT / "artifacts").glob(pattern)
        if path.is_file()
    }
    legacy_broad_artifacts = {
        ROOT / "artifacts" / name
        for name in (
            "electrochemical_minimal_validation.json",
            "electrochemical_cycle_trace.csv",
            "electrochemical_phase_summary.csv",
            "electrochemical_robustness.csv",
            "electrochemical_sensitivity.csv",
            "electrochemical_switching_regime_map.csv",
        )
    }
    artifact_files -= legacy_broad_artifacts

    files = {
        *required,
        *artifact_files,
    }
    forbidden = {
        ROOT / "src" / "model_circuit.py",
        ROOT / "src" / "simulation_circuit.py",
        ROOT / "analysis" / "formal_dynamics.py",
        ROOT / "figures" / "generate_all_paper_figures.py",
    }
    overlap = files & forbidden
    if overlap:
        raise AssertionError(
            "Legacy five-state files entered S1 allowlist: "
            f"{[str(path.relative_to(ROOT)) for path in sorted(overlap)]}"
        )
    return sorted(files, key=lambda path: path.relative_to(ROOT).as_posix())


def build_supporting_archive() -> Path:
    path = PACKAGE_DIR / "S1_Code_and_Data.zip"
    readme = (
        "S1 Code and Data\n"
        "================\n\n"
        "This is the manuscript-aligned reproducibility archive for the reduced "
        "two-state electrochemical model. It contains the event-localized fast "
        "solver, hybrid Poincare/saltation validation, an exploratory event-resolved "
        "threshold-width response scan, "
        "competitor-model comparison, conditional-coefficient and synthetic-recovery "
        "analyses, explicit experimental observation equations, structural "
        "sensitivity, active-model tests, source data, figure generators, environment "
        "specifications, and manuscript source. The one-state slow model underlying "
        "main-text Fig 6 is included only as a prospective extension. The retired "
        "five-state geometry model is "
        "not part of this archive.\n\n"
        "No primary biological dataset was fitted or analyzed. Synthetic recovery "
        "and model-discrimination results are validation of the computational "
        "workflow under the stated data-generating assumptions, not empirical "
        "evidence for a physiological relay.\n\n"
        "Recommended execution order (from the extracted archive root):\n"
        "  python -m pip install -r requirements-lock.txt\n"
        "  python -m pip install -r manuscript/requirements.txt\n"
        "  python analysis/run_experimental_observation_contract.py\n"
        "  python analysis/run_hybrid_numerics_validation.py\n"
        "  python analysis/run_electrochemical_boundedness_screen.py\n"
        "  python analysis/run_electrochemical_perturbation_scenarios.py\n"
        "  python analysis/run_biological_forcing_scenarios.py\n"
        "  python analysis/run_event_resolved_bifurcation.py\n"
        "  python analysis/run_model_discrimination_identifiability.py\n"
        "  python analysis/run_energetic_state_reversal.py\n"
        "  python figures/generate_electrochemical_replan.py\n"
        "  python figures/prepare_minimal_reference_figures.py\n"
        "  python figures/generate_energetic_state_reversal_figures.py\n"
        "  python analysis/build_manifest.py\n"
        "  python -m pytest -q\n\n"
        "Building the Word manuscript is optional for result reproduction and "
        "requires Microsoft Office's MML2OMML transform in addition to the Python "
        "packages in manuscript/requirements.txt. Start with README.md. File-level "
        "SHA-256 hashes are recorded in S1_MANIFEST_SHA256.txt.\n"
    )
    files = supporting_files()
    manifest_lines = [
        f"{hashlib.sha256(source.read_bytes()).hexdigest()}  "
        f"{source.relative_to(ROOT).as_posix()}"
        for source in files
    ]
    manifest_lines.append(
        f"{hashlib.sha256(readme.encode('utf-8')).hexdigest()}  S1_README.txt"
    )
    manifest = "\n".join(
        sorted(manifest_lines, key=lambda value: value.split("  ", 1)[1])
    )
    with zipfile.ZipFile(
        path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9
    ) as archive:
        archive.writestr("S1_README.txt", readme)
        archive.writestr("S1_MANIFEST_SHA256.txt", manifest + "\n")
        for source in files:
            archive.write(source, source.relative_to(ROOT).as_posix())
    return path


def copy_upload_files() -> list[Path]:
    if not MANUSCRIPT_SOURCE.exists():
        raise FileNotFoundError(MANUSCRIPT_SOURCE)
    for stale in PACKAGE_DIR.glob("02_Manuscript_PLOS_CompBio_before_rebuild_*.docx"):
        stale.unlink()
    manuscript_target = PACKAGE_DIR / "02_Manuscript_PLOS_CompBio.docx"
    shutil.copy2(MANUSCRIPT_SOURCE, manuscript_target)
    copied = [manuscript_target]
    for stale in PACKAGE_DIR.glob("Fig*.tif"):
        if stale.stem not in {f"Fig{number}" for number in range(1, FIGURE_COUNT + 1)}:
            stale.unlink()
    for stale in PACKAGE_DIR.glob("S*_Fig.tif"):
        stale.unlink()
    for number in range(1, FIGURE_COUNT + 1):
        source = FIGURE_DIR / f"Fig{number}.tif"
        if not source.exists():
            raise FileNotFoundError(source)
        target = PACKAGE_DIR / source.name
        shutil.copy2(source, target)
        copied.append(target)
    for label in SUPPORTING_FIGURES:
        source = FIGURE_DIR / f"{label}.tif"
        if not source.exists():
            raise FileNotFoundError(source)
        target = PACKAGE_DIR / source.name
        shutil.copy2(source, target)
        copied.append(target)
    return copied


def write_checksums(paths: list[Path]) -> Path:
    path = PACKAGE_DIR / "SHA256SUMS.txt"
    lines = [
        f"{hashlib.sha256(item.read_bytes()).hexdigest()}  {item.name}"
        for item in sorted(paths, key=lambda value: value.name.lower())
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def write_checklist() -> Path:
    path = PACKAGE_DIR / "UPLOAD_CHECKLIST.txt"
    path.write_text(
        f"""PLOS Computational Biology upload checklist
============================================

Article type: Research Article
Section: Cell Biology & Physiology
Short title: {SHORT_TITLE}

UPLOAD
[ ] 01_Cover_Letter_PLOS_CompBio.docx — Cover Letter
[ ] 02_Manuscript_PLOS_CompBio.docx — Manuscript
[ ] Fig1.tif through Fig6.tif — upload individually as Figure
[ ] S1_Code_and_Data.zip — Supporting Information

DO NOT UPLOAD
- Submission_Form_Companion_DO_NOT_UPLOAD.docx
- SHA256SUMS.txt
- UPLOAD_CHECKLIST.txt

AUTHOR ACTIONS BEFORE UPLOAD
[ ] Replace corresponding-author email placeholder and add ORCID identifiers
[ ] Insert permanent versioned repository DOI
[ ] Confirm that the existing MIT code license is intended and approved by all rights holders
[ ] Confirm author order, affiliations, and CRediT roles
[ ] Enter and confirm funding and competing-interest declarations
[ ] Confirm originality and no simultaneous consideration
[ ] Verify current conflict-cleared reviewer suggestions if requested
[ ] Extract S1_Code_and_Data.zip in a clean directory and run its active test suite

FINAL ACTION
[ ] Build and inspect the Editorial Manager PDF before approval
""",
        encoding="utf-8",
    )
    return path


def main() -> None:
    PACKAGE_DIR.mkdir(parents=True, exist_ok=True)
    cover = build_cover_letter()
    companion = build_companion()
    support = build_supporting_archive()
    copied = copy_upload_files()
    checklist = write_checklist()
    checksum = write_checksums([cover, companion, support, *copied])
    print(f"Built submission package: {PACKAGE_DIR}")
    for path in [cover, *copied, support, companion, checklist, checksum]:
        print(f"  {path.name}: {path.stat().st_size} bytes")


if __name__ == "__main__":
    main()
