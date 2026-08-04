"""Build the revised PLOS manuscript directly from its Markdown source."""

from __future__ import annotations

import re
import shutil
from pathlib import Path

from PIL import Image
from docx import Document
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.shared import Inches, Pt, RGBColor
from latex2mathml.converter import convert as latex_to_mathml
from lxml import etree

REPO_ROOT = Path(__file__).resolve().parents[1]
MANUSCRIPT_DIR = REPO_ROOT / "manuscript"
SOURCE = MANUSCRIPT_DIR / "manuscript_plos_source.md"
OUTPUT = MANUSCRIPT_DIR / "manuscript_plos_computational_biology.docx"
STEP9_OUTPUT = MANUSCRIPT_DIR / "manuscript_plos_computational_biology_step9.docx"
STEP9_CURRENT_OUTPUT = (
    MANUSCRIPT_DIR / "manuscript_plos_computational_biology_step9_current.docx"
)
PLOS_FIGURE_DIR = MANUSCRIPT_DIR / "plos_figures"
MML2OMML = Path(r"C:\Program Files\Microsoft Office\root\Office16\MML2OMML.XSL")
OMML_NS = {"m": "http://schemas.openxmlformats.org/officeDocument/2006/math"}

FIGURES = {
    "Fig1": REPO_ROOT / "figures" / "reference" / "Fig1_reference_minimal.png",
    "Fig2": REPO_ROOT / "figures" / "reference" / "Fig2_reference_minimal.png",
    "Fig3": REPO_ROOT
    / "figures"
    / "electrochemical_replan"
    / "Fig3_cycle_charge_discharge_draft.png",
    "Fig4": REPO_ROOT
    / "figures"
    / "electrochemical_replan"
    / "Fig4_phase_resolved_outputs.png",
    "Fig5": REPO_ROOT
    / "figures"
    / "electrochemical_replan"
    / "Fig5_hysteresis_sufficiency.png",
    "Fig6": REPO_ROOT
    / "figures"
    / "energetic_state_reversal"
    / "Fig6_slow_state_reversal.png",
}


def add_page_number(paragraph) -> None:
    paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = paragraph.add_run()
    begin = OxmlElement("w:fldChar")
    begin.set(qn("w:fldCharType"), "begin")
    instruction = OxmlElement("w:instrText")
    instruction.set(qn("xml:space"), "preserve")
    instruction.text = " PAGE "
    end = OxmlElement("w:fldChar")
    end.set(qn("w:fldCharType"), "end")
    run._r.extend([begin, instruction, end])


def configure_document(doc: Document) -> None:
    section = doc.sections[0]
    section.top_margin = Inches(0.9)
    section.bottom_margin = Inches(0.9)
    section.left_margin = Inches(0.9)
    section.right_margin = Inches(0.9)
    section.header_distance = Inches(0.35)
    section.footer_distance = Inches(0.35)
    line_numbers = OxmlElement("w:lnNumType")
    line_numbers.set(qn("w:countBy"), "1")
    line_numbers.set(qn("w:restart"), "continuous")
    section._sectPr.append(line_numbers)
    add_page_number(section.footer.paragraphs[0])

    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(11)
    normal._element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
    normal.paragraph_format.line_spacing = 2.0
    normal.paragraph_format.space_after = Pt(0)

    for style_name, size in (("Title", 16), ("Heading 1", 14), ("Heading 2", 12)):
        style = doc.styles[style_name]
        style.font.name = "Arial"
        style.font.size = Pt(size)
        style.font.bold = True
        style.font.color.rgb = RGBColor(0, 0, 0)
        style._element.rPr.rFonts.set(qn("w:eastAsia"), "Arial")


def prepare_figures() -> dict[str, Path]:
    PLOS_FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    expected_names = {
        f"{label}.{extension}"
        for label in FIGURES
        for extension in ("png", "tif")
    }
    for pattern in ("Fig*", "S1_Fig*"):
        for existing in PLOS_FIGURE_DIR.glob(pattern):
            if existing.is_file() and existing.name not in expected_names:
                existing.unlink()
    prepared: dict[str, Path] = {}
    for label, source in FIGURES.items():
        if not source.exists():
            raise FileNotFoundError(source)
        png_target = PLOS_FIGURE_DIR / f"{label}.png"
        tif_target = PLOS_FIGURE_DIR / f"{label}.tif"
        # Preserve the canonical PNG byte-for-byte so conceptual references
        # and their manuscript copies cannot silently diverge through a
        # second encoder.  The separate TIFF is the 300-dpi upload asset.
        shutil.copy2(source, png_target)
        with Image.open(source) as image:
            rgb = image.convert("RGB")
            tif = rgb.copy()
            # PLOS publication dimensions at 300 dpi: width 789–2250 px,
            # height no greater than 2625 px.
            tif.thumbnail((2250, 2625), Image.Resampling.LANCZOS)
            tif.save(tif_target, format="TIFF", dpi=(300, 300), compression="tiff_lzw")
        prepared[label] = png_target
    return prepared


def add_hyperlink(paragraph, url: str) -> None:
    relationship = paragraph.part.relate_to(url, RT.HYPERLINK, is_external=True)
    hyperlink = OxmlElement("w:hyperlink")
    hyperlink.set(qn("r:id"), relationship)
    run = OxmlElement("w:r")
    properties = OxmlElement("w:rPr")
    color = OxmlElement("w:color")
    color.set(qn("w:val"), "0563C1")
    underline = OxmlElement("w:u")
    underline.set(qn("w:val"), "single")
    properties.extend([color, underline])
    run.append(properties)
    value = OxmlElement("w:t")
    value.text = url
    run.append(value)
    hyperlink.append(run)
    paragraph._p.append(hyperlink)


def add_inline_markdown(paragraph, text: str) -> None:
    """Render the limited inline syntax used by the manuscript."""
    position = 0
    token_pattern = re.compile(r"\*\*(.+?)\*\*|(https?://[^\s]+)")
    for match in token_pattern.finditer(text):
        if match.start() > position:
            paragraph.add_run(text[position : match.start()])
        if match.group(1) is not None:
            run = paragraph.add_run(match.group(1))
            run.bold = True
        else:
            url = match.group(2)
            trailing = ""
            while url and url[-1] in ".,;:)":
                trailing = url[-1] + trailing
                url = url[:-1]
            add_hyperlink(paragraph, url)
            if trailing:
                paragraph.add_run(trailing)
        position = match.end()
    if position < len(text):
        paragraph.add_run(text[position:])


def add_display_equation(doc: Document, latex: str) -> None:
    if not MML2OMML.exists():
        raise FileNotFoundError(f"Office Math transform not found: {MML2OMML}")
    mathml = latex_to_mathml(latex)
    transform = etree.XSLT(etree.parse(str(MML2OMML)))
    omml = transform(etree.fromstring(mathml.encode("utf-8")))
    empty_arguments = omml.xpath(
        ".//m:e[not(*) and not(normalize-space())]", namespaces=OMML_NS
    )
    if empty_arguments:
        raise ValueError(f"Equation conversion produced an empty Word math argument: {latex}")

    # Word stores a display equation as m:oMathPara nested inside a normal
    # w:p paragraph.  A bare m:oMathPara directly under w:body is accepted by
    # python-docx/lxml but Microsoft Word rejects the package when opening it.
    equation_paragraph = doc.add_paragraph()
    math_paragraph = OxmlElement("m:oMathPara")
    math_paragraph_properties = OxmlElement("m:oMathParaPr")
    justification = OxmlElement("m:jc")
    justification.set(qn("m:val"), "center")
    math_paragraph_properties.append(justification)
    math_paragraph.append(math_paragraph_properties)
    math_paragraph.append(omml.getroot())
    equation_paragraph._p.append(math_paragraph)


def validate_document_math(document: Document, source_text: str) -> dict[str, int]:
    """Verify that every Markdown display block became non-empty native OMML."""
    if "\\widehat" in source_text:
        raise ValueError(r"Use \hat, not \widehat; the latter is misconverted by MML2OMML")
    expected = len(re.findall(r"(?m)^\$\$\s*$", source_text)) // 2
    xml = etree.fromstring(document._element.xml.encode("utf-8"))
    equations = xml.xpath(".//m:oMath", namespaces=OMML_NS)
    empty_arguments = xml.xpath(
        ".//m:e[not(*) and not(normalize-space())]", namespaces=OMML_NS
    )
    accents = xml.xpath(".//m:acc", namespaces=OMML_NS)
    required_accents = source_text.count("\\hat")
    if len(equations) != expected:
        raise ValueError(
            f"Display-equation count mismatch: source={expected}, Word={len(equations)}"
        )
    if empty_arguments:
        raise ValueError(
            f"Word document contains {len(empty_arguments)} empty equation arguments"
        )
    if len(accents) < required_accents:
        raise ValueError(
            f"Word accent conversion mismatch: source={required_accents}, Word={len(accents)}"
        )
    return {
        "source_display_equations": expected,
        "native_word_equations": len(equations),
        "native_word_accents": len(accents),
    }


def ensure_on(parent, tag: str) -> None:
    """Set an idempotent WordprocessingML boolean property to true."""
    element = parent.find(qn(tag))
    if element is None:
        element = OxmlElement(tag)
        parent.append(element)
    element.set(qn("w:val"), "true")


def harden_table_layout(table) -> None:
    """Repeat the header and prevent any row from splitting across pages."""
    if not table.rows:
        return
    ensure_on(table.rows[0]._tr.get_or_add_trPr(), "w:tblHeader")
    for row in table.rows:
        ensure_on(row._tr.get_or_add_trPr(), "w:cantSplit")


def harden_document_layout(document: Document) -> None:
    """Keep captions and mathematical blocks intact during Word pagination."""
    paragraphs = document.paragraphs
    equation_flags = [
        bool(paragraph._p.xpath(".//m:oMathPara")) for paragraph in paragraphs
    ]

    for index, paragraph in enumerate(paragraphs):
        text = paragraph.text.strip()
        if re.match(r"^Table\s+\d+\.", text):
            paragraph.paragraph_format.keep_together = True
            paragraph.paragraph_format.keep_with_next = True
        elif re.match(r"^(?:Fig\s+\d+|S1\s+Fig)\.", text):
            paragraph.paragraph_format.keep_together = True

        if not equation_flags[index]:
            continue
        paragraph.paragraph_format.keep_together = True
        if index + 1 < len(paragraphs) and equation_flags[index + 1]:
            paragraph.paragraph_format.keep_with_next = True
        if index > 0 and not equation_flags[index - 1]:
            introduction = paragraphs[index - 1]
            if introduction.text.strip():
                introduction.paragraph_format.keep_with_next = True


def add_table(doc: Document, rows: list[str]) -> None:
    parsed = [[cell.strip() for cell in row.strip().strip("|").split("|")] for row in rows]
    if len(parsed) < 3:
        return
    headers = parsed[0]
    body = parsed[2:]
    table = doc.add_table(rows=1, cols=len(headers))
    table.style = "Table Grid"
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    for idx, value in enumerate(headers):
        cell = table.rows[0].cells[idx]
        cell.text = value
        cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
        shading = OxmlElement("w:shd")
        shading.set(qn("w:fill"), "D9EAF7")
        cell._tc.get_or_add_tcPr().append(shading)
        for paragraph in cell.paragraphs:
            paragraph.paragraph_format.line_spacing = 1.0
            paragraph.paragraph_format.space_after = Pt(0)
            for run in paragraph.runs:
                run.bold = True
                run.font.name = "Times New Roman"
                run.font.size = Pt(9)
    for row in body:
        cells = table.add_row().cells
        for idx, value in enumerate(row):
            cells[idx].text = value
            cells[idx].vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            for paragraph in cells[idx].paragraphs:
                paragraph.paragraph_format.line_spacing = 1.0
                paragraph.paragraph_format.space_after = Pt(0)
                for run in paragraph.runs:
                    run.font.name = "Times New Roman"
                    run.font.size = Pt(9)
    harden_table_layout(table)


def build_document(source_text: str, prepared_figures: dict[str, Path]) -> Document:
    doc = Document()
    configure_document(doc)
    lines = source_text.splitlines()
    index = 0
    title_seen = False
    frontmatter = True
    current_section = ""

    while index < len(lines):
        stripped = lines[index].strip()
        if not stripped:
            index += 1
            continue

        if stripped == "$$":
            equation_lines: list[str] = []
            index += 1
            while index < len(lines) and lines[index].strip() != "$$":
                equation_lines.append(lines[index].strip())
                index += 1
            equation = " ".join(equation_lines)
            add_display_equation(doc, equation)
            index += 1
            continue

        if stripped.startswith("|"):
            table_lines: list[str] = []
            while index < len(lines) and lines[index].strip().startswith("|"):
                table_lines.append(lines[index].strip())
                index += 1
            add_table(doc, table_lines)
            continue

        image_match = re.match(r"!\[((?:Fig\s*\d+)|(?:S1[ _]?Fig))\]\((.+?)\)", stripped)
        if image_match:
            raw_label = image_match.group(1).replace(" ", "").replace("_", "")
            label = "S1_Fig" if raw_label == "S1Fig" else raw_label
            paragraph = doc.add_paragraph()
            paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
            paragraph.paragraph_format.line_spacing = 1.0
            paragraph.paragraph_format.keep_with_next = True
            paragraph.add_run().add_picture(str(prepared_figures[label]), width=Inches(6.6))
            index += 1
            continue

        if stripped.startswith("# "):
            heading = stripped[2:].strip()
            if not title_seen:
                paragraph = doc.add_paragraph(style="Title")
                paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
                paragraph.add_run(heading)
                title_seen = True
            else:
                if heading == "Abstract":
                    doc.add_page_break()
                doc.add_heading(heading, level=1)
                current_section = heading
                frontmatter = False
            index += 1
            continue

        if stripped.startswith("## "):
            heading = stripped[3:].strip()
            doc.add_heading(heading, level=2)
            current_section = heading
            index += 1
            continue

        paragraph = doc.add_paragraph()
        if frontmatter:
            paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
        if current_section == "References" and re.match(r"^\d+\.\s", stripped):
            paragraph.paragraph_format.left_indent = Inches(0.25)
            paragraph.paragraph_format.first_line_indent = Inches(-0.25)
        if stripped.startswith("**Fig "):
            paragraph.paragraph_format.space_after = Pt(6)
            paragraph.paragraph_format.keep_together = True
        add_inline_markdown(paragraph, stripped)
        index += 1

    harden_document_layout(doc)

    properties = doc.core_properties
    properties.title = next(
        (line[2:].strip() for line in lines if line.startswith("# ")),
        "PLOS Computational Biology manuscript",
    )
    properties.author = "Jorgelindo da Veiga Moreira; Laurent Schwartz; Mario Jolicoeur"
    properties.subject = "PLOS Computational Biology manuscript"
    properties.keywords = (
        "mitochondria; bioenergetics; control theory; hysteresis; protonmotive force; "
        "membrane potential; pH; cell cycle; energetic-state reversal"
    )
    return doc


def main() -> None:
    source_text = SOURCE.read_text(encoding="utf-8")
    prepared = prepare_figures()
    document = build_document(source_text, prepared)
    math_report = validate_document_math(document, source_text)
    document.save(OUTPUT)
    shutil.copy2(OUTPUT, STEP9_CURRENT_OUTPUT)
    step9_written = True
    try:
        shutil.copy2(OUTPUT, STEP9_OUTPUT)
    except PermissionError:
        step9_written = False

    submission_copy = MANUSCRIPT_DIR / "submission_package" / "02_Manuscript_PLOS_CompBio.docx"
    if submission_copy.parent.exists():
        shutil.copy2(OUTPUT, submission_copy)

    word_count = len(re.findall(r"\b[\w’'-]+\b", source_text))
    print(f"Built {OUTPUT}")
    print(f"Built current step-9 copy {STEP9_CURRENT_OUTPUT}")
    if step9_written:
        print(f"Built step-9 copy {STEP9_OUTPUT}")
    else:
        print(f"Canonical step-9 path is locked: {STEP9_OUTPUT}")
    print(
        "Native equations: "
        f"{math_report['native_word_equations']} "
        f"(accents: {math_report['native_word_accents']})"
    )
    print(f"Approximate source word count: {word_count}")
    print(f"Figures prepared: {', '.join(prepared)}")


if __name__ == "__main__":
    main()
