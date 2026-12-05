"""Build the complete, reproducible Scientific Reports submission package."""

from __future__ import annotations

from collections import OrderedDict
from hashlib import sha256
from pathlib import Path
from shutil import copyfile
from zipfile import ZIP_DEFLATED, ZipFile
import json
import re

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor
from lxml import etree

ROOT = Path(__file__).resolve().parents[1]
PLOS_TEMPLATE = ROOT / "manuscript" / "submission_package"
SREP_FIGURES = ROOT / "figures" / "scientific_reports"
PACKAGE = ROOT / "manuscript" / "submission_package_scientific_reports"
ARCHIVE_NAME = "Supplementary_Code_and_Data.zip"

TITLE = (
    "A two-threshold model of mitochondrial energetic hysteresis "
    "under cell-cycle forcing"
)
AUTHORS = "Jorgelindo da Veiga Moreira, Laurent Schwartz and Mario Jolicoeur"
EMAIL = "jorgelindo.daveiga@polymtl.ca"
REPO_URL = "https://github.com/Jorgelindo238/mitohysteresis"
SUBMISSION_DATE = "5 December 2026"
KEYWORDS = (
    "Mitochondrial bioenergetics; protonmotive force; membrane potential; "
    "hysteresis; cell cycle; mitochondrial quality control"
)

ABSTRACT = (
    "Mitochondrial quality control depends on how mitochondria respond to "
    "energetic stress. We asked whether a minimal feedback rule makes the "
    "energetic response depend on prior state rather than instantaneous "
    "conditions alone. The model tracks inner-membrane potential magnitude "
    "(ΔΨm) and the matrix-minus-intermembrane-space pH difference (ΔpH), "
    "which together determine protonmotive force (Δp), with separate "
    "activation and deactivation thresholds regulating a normalized "
    "proton-pumping drive. Under an illustrative cell-cycle schedule, the "
    "model generated a locally stable recurring two-switch response. "
    "Matched simulations starting from identical energetic states but "
    "opposite prior relay commands diverged by up to 34.0 mV in Δp before "
    "decaying transiently onto a unique forced attractor. Moderate "
    "increases in proton return lengthened pump engagement, moderate "
    "source restriction induced a period-2 subharmonic orbit, and severe "
    "source loss abolished upper-threshold recovery. Switch timing depended "
    "on the imposed schedule. Under blind broad-start optimization without "
    "ground-truth initialization, the two-threshold relay outperformed "
    "refitted memoryless and single-threshold alternatives on held-out "
    "synthetic protocols and passed symmetric cross-recovery checks. "
    "Whether biological mitochondria implement this feedback remains an "
    "experimental question."
)

# Verified bibliography entries: (byline, article_title, journal_abbr, volume, pages, year, doi)
REFERENCES: dict[int, tuple[str, str, str, str, str, str, str]] = {
    1: (
        "Mitchell, P.",
        "Coupling of phosphorylation to electron and hydrogen transfer by a chemi-osmotic type of mechanism",
        "Nature",
        "191",
        "144–148",
        "1961",
        "10.1038/191144a0",
    ),
    2: (
        "Dzbek, J. & Korzeniewski, B.",
        "Control over the contribution of the mitochondrial membrane potential (ΔΨ) and proton gradient (ΔpH) to the protonmotive force (Δp). In silico studies",
        "J. Biol. Chem.",
        "283",
        "33232–33239",
        "2008",
        "10.1074/jbc.M802404200",
    ),
    3: (
        "Padmaraj, D., Pande, R., Miller, J. H. Jr, Wosik, J. & Zagozdzon-Wosik, W.",
        "Mitochondrial membrane studies using impedance spectroscopy with parallel pH monitoring",
        "PLoS One",
        "9",
        "e101793",
        "2014",
        "10.1371/journal.pone.0101793",
    ),
    4: (
        "Mitra, K., Wunder, C., Roysam, B., Lin, G. & Lippincott-Schwartz, J.",
        "A hyperfused mitochondrial state achieved at G1–S regulates cyclin E buildup and entry into S phase",
        "Proc. Natl. Acad. Sci. U.S.A.",
        "106",
        "11960–11965",
        "2009",
        "10.1073/pnas.0904875106",
    ),
    5: (
        "Wang, Z. et al.",
        "Cyclin B1/Cdk1 coordinates mitochondrial respiration for cell-cycle G2/M progression",
        "Dev. Cell",
        "29",
        "217–232",
        "2014",
        "10.1016/j.devcel.2014.03.012",
    ),
    6: (
        "Taguchi, N., Ishihara, N., Jofuku, A., Oka, T. & Mihara, K.",
        "Mitotic phosphorylation of dynamin-related GTPase Drp1 participates in mitochondrial fission",
        "J. Biol. Chem.",
        "282",
        "11521–11529",
        "2007",
        "10.1074/jbc.M607279200",
    ),
    7: (
        "Hirusaki, K., Yokoyama, K., Cho, K. & Ohta, Y.",
        "Temporal depolarization of mitochondria during M phase",
        "Sci. Rep.",
        "7",
        "16044",
        "2017",
        "10.1038/s41598-017-15907-3",
    ),
    8: (
        "Rovini, A. et al.",
        "Quantitative analysis of mitochondrial membrane potential heterogeneity in unsynchronized and synchronized cancer cells",
        "FASEB J.",
        "35",
        "e21148",
        "2021",
        "10.1096/fj.202001693R",
    ),
    9: (
        "Schieke, S. M., McCoy, J. P. Jr & Finkel, T.",
        "Coordination of mitochondrial bioenergetics with G1 phase cell cycle progression",
        "Cell Cycle",
        "7",
        "1782–1787",
        "2008",
        "10.4161/cc.7.12.6067",
    ),
    10: (
        "Kang, J. H. et al.",
        "Monitoring and modeling of lymphocytic leukemia cell bioenergetics reveals decreased ATP synthesis during cell division",
        "Nat. Commun.",
        "11",
        "4983",
        "2020",
        "10.1038/s41467-020-18769-y",
    ),
    11: (
        "Gorospe, C. M. et al.",
        "Mitochondrial membrane potential acts as a retrograde signal to regulate cell cycle progression",
        "Life Sci. Alliance",
        "6",
        "e202302091",
        "2023",
        "10.26508/lsa.202302091",
    ),
    12: (
        "Wacquier, B., Combettes, L. & Dupont, G.",
        "Dual dynamics of mitochondrial permeability transition pore opening",
        "Sci. Rep.",
        "10",
        "3924",
        "2020",
        "10.1038/s41598-020-60177-1",
    ),
    13: (
        "Markevich, N. I., Galimova, M. H. & Markevich, L. N.",
        "Hysteresis and bistability in the succinate-CoQ reductase activity and reactive oxygen species production in the mitochondrial respiratory complex II",
        "Redox Biol.",
        "37",
        "101630",
        "2020",
        "10.1016/j.redox.2020.101630",
    ),
    14: (
        "Kowaltowski, A. J. & Abdulkader, F.",
        "How and when to measure mitochondrial inner membrane potentials",
        "Biophys. J.",
        "123",
        "4150–4157",
        "2024",
        "10.1016/j.bpj.2024.03.011",
    ),
    15: (
        "Beard, D. A.",
        "A biophysical model of the mitochondrial respiratory system and oxidative phosphorylation",
        "PLoS Comput. Biol.",
        "1",
        "e36",
        "2005",
        "10.1371/journal.pcbi.0010036",
    ),
    16: (
        "Kong, N. J., Payne, J. J., Zhu, J. & Johnson, A. M.",
        "Saltation matrices: the essential tool for linearizing hybrid dynamical systems",
        "Proc. IEEE",
        "112",
        "585–608",
        "2024",
        "10.1109/JPROC.2024.3440211",
    ),
    17: (
        "Raue, A. et al.",
        "Structural and practical identifiability analysis of partially observed dynamical models by exploiting the profile likelihood",
        "Bioinformatics",
        "25",
        "1923–1929",
        "2009",
        "10.1093/bioinformatics/btp358",
    ),
    18: (
        "Villaverde, A. F., Barreiro, A. & Papachristodoulou, A.",
        "Structural identifiability of dynamic systems biology models",
        "PLoS Comput. Biol.",
        "12",
        "e1005153",
        "2016",
        "10.1371/journal.pcbi.1005153",
    ),
    19: (
        "Krishnamoorthy, G. & Hinkle, P. C.",
        "Non-ohmic proton conductance of mitochondria and liposomes",
        "Biochemistry",
        "23",
        "1640–1645",
        "1984",
        "10.1021/bi00303a009",
    ),
    20: (
        "Gerencser, A. A. et al.",
        "Quantitative measurement of mitochondrial membrane potential in cultured cells: calcium-induced de- and hyperpolarization of neuronal mitochondria",
        "J. Physiol.",
        "590",
        "2845–2871",
        "2012",
        "10.1113/jphysiol.2012.228387",
    ),
    21: (
        "Abad, M. F. C., Di Benedetto, G., Magalhães, P. J., Filippin, L. & Pozzan, T.",
        "Mitochondrial pH monitored by a new engineered green fluorescent protein mutant",
        "J. Biol. Chem.",
        "279",
        "11521–11529",
        "2004",
        "10.1074/jbc.M306766200",
    ),
    22: (
        "Porcelli, A. M. et al.",
        "pH difference across the outer mitochondrial membrane measured with a green fluorescent protein mutant",
        "Biochem. Biophys. Res. Commun.",
        "326",
        "799–804",
        "2005",
        "10.1016/j.bbrc.2004.11.105",
    ),
    23: (
        "Gerencser, A. A. et al.",
        "Quantitative microplate-based respirometry with correction for oxygen diffusion",
        "Anal. Chem.",
        "81",
        "6868–6878",
        "2009",
        "10.1021/ac900881z",
    ),
    24: (
        "Mookerjee, S. A., Gerencser, A. A., Nicholls, D. G. & Brand, M. D.",
        "Quantifying intracellular rates of glycolytic and oxidative ATP production and consumption using extracellular flux measurements",
        "J. Biol. Chem.",
        "292",
        "7189–7207",
        "2017",
        "10.1074/jbc.M116.774471",
    ),
    25: (
        "Mookerjee, S. A., Gerencser, A. A., Nicholls, D. G. & Brand, M. D.",
        "Correction: Quantifying intracellular rates of glycolytic and oxidative ATP production and consumption using extracellular flux measurements",
        "J. Biol. Chem.",
        "293",
        "12649–12652",
        "2018",
        "10.1074/jbc.AAC118.004855",
    ),
    26: (
        "Grant, G. D., Kedziora, K. M., Limas, J. C., Cook, J. G. & Purvis, J. E.",
        "Accurate delineation of cell cycle phase transitions in living cells with PIP-FUCCI",
        "Cell Cycle",
        "17",
        "2496–2516",
        "2018",
        "10.1080/15384101.2018.1547001",
    ),
    27: (
        "Bowling, J. L. et al.",
        "Temporal integration of mitochondrial stress signals by the PINK1:Parkin pathway",
        "BMC Mol. Cell Biol.",
        "20",
        "33",
        "2019",
        "10.1186/s12860-019-0220-5",
    ),
    28: (
        "Acharya, S. et al.",
        "Electron tomography reveals mitochondrial network and cristae remodelling during cell differentiation in the human placenta",
        "Nat. Commun.",
        "17",
        "8407",
        "2026",
        "10.1038/s41467-026-75408-8",
    ),
    29: (
        "Papereux, S. et al.",
        "DeepCristae, a CNN for the restoration of mitochondria cristae in live microscopy images",
        "Commun. Biol.",
        "8",
        "320",
        "2025",
        "10.1038/s42003-025-07684-x",
    ),
    30: (
        "Desmaison, P.-J. & Bertolin, G.",
        "How mitochondrial heterogeneity fuels a dynamic organelle ecosystem",
        "Commun. Biol.",
        "9",
        "1248",
        "2026",
        "10.1038/s42003-026-11029-7",
    ),
    31: (
        "Ryu, K. W. et al.",
        "Cellular ATP demand creates metabolically distinct subpopulations of mitochondria",
        "Nature",
        "635",
        "746–754",
        "2024",
        "10.1038/s41586-024-08146-w",
    ),
    32: (
        "Sharma, R. K., Chafik, A. & Bertolin, G.",
        "Aurora kinase A/AURKA functionally interacts with the mitochondrial ATP synthase to regulate energy metabolism and cell death",
        "Cell Death Discov.",
        "9",
        "203",
        "2023",
        "10.1038/s41420-023-01501-2",
    ),
    33: (
        "Wolf, D. M. et al.",
        "Individual cristae within the same mitochondrion display different membrane potentials and are functionally independent",
        "EMBO J.",
        "38",
        "e101056",
        "2019",
        "10.15252/embj.2018101056",
    ),
    34: (
        "Rieger, B., Arroum, T., Borowski, M.-T., Villalta, J. & Busch, K. B.",
        "Mitochondrial F1FO ATP synthase determines the local proton motive force at cristae rims",
        "EMBO Rep.",
        "22",
        "e52727",
        "2021",
        "10.15252/embr.202152727",
    ),
    35: (
        "Twig, G. et al.",
        "Fission and selective fusion govern mitochondrial segregation and elimination by autophagy",
        "EMBO J.",
        "27",
        "433–446",
        "2008",
        "10.1038/sj.emboj.7601963",
    ),
    36: (
        "Kleele, T. et al.",
        "Distinct fission signatures predict mitochondrial degradation or biogenesis",
        "Nature",
        "593",
        "435–439",
        "2021",
        "10.1038/s41586-021-03510-6",
    ),
    37: (
        "Brand, M. D. & Nicholls, D. G.",
        "Assessing mitochondrial dysfunction in cells",
        "Biochem. J.",
        "435",
        "297–312",
        "2011",
        "10.1042/BJ20110162",
    ),
    38: (
        "Santo-Domingo, J. & Demaurex, N.",
        "Perspectives on: SGP symposium on mitochondrial physiology and medicine: the renaissance of mitochondrial pH",
        "J. Gen. Physiol.",
        "139",
        "415–423",
        "2012",
        "10.1085/jgp.201110767",
    ),
    39: (
        "Aon, M. A., Cortassa, S., Marbán, E. & O'Rourke, B.",
        "Synchronized whole cell oscillations in mitochondrial metabolism triggered by a local release of reactive oxygen species in cardiac myocytes",
        "J. Biol. Chem.",
        "278",
        "44735–44744",
        "2003",
        "10.1074/jbc.M302673200",
    ),
}

EQ8_OMML = """
<m:oMathPara xmlns:m="http://schemas.openxmlformats.org/officeDocument/2006/math"
             xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">
  <m:oMathParaPr><m:jc m:val="center"/></m:oMathParaPr>
  <m:oMath>
    <m:sSub>
      <m:sSubPr><m:ctrlPr><w:rPr><w:rFonts w:ascii="Cambria Math" w:hAnsi="Cambria Math"/></w:rPr></m:ctrlPr></m:sSubPr>
      <m:e><m:r><w:rPr><w:rFonts w:ascii="Cambria Math" w:hAnsi="Cambria Math"/></w:rPr><m:t>τ</m:t></m:r></m:e>
      <m:sub><m:r><w:rPr><w:rFonts w:ascii="Cambria Math" w:hAnsi="Cambria Math"/></w:rPr><m:t>z</m:t></m:r></m:sub>
    </m:sSub>
    <m:f>
      <m:fPr><m:ctrlPr><w:rPr><w:rFonts w:ascii="Cambria Math" w:hAnsi="Cambria Math"/></w:rPr></m:ctrlPr></m:fPr>
      <m:num><m:r><w:rPr><w:rFonts w:ascii="Cambria Math" w:hAnsi="Cambria Math"/></w:rPr><m:t>dz</m:t></m:r></m:num>
      <m:den><m:r><w:rPr><w:rFonts w:ascii="Cambria Math" w:hAnsi="Cambria Math"/></w:rPr><m:t>dt</m:t></m:r></m:den>
    </m:f>
    <m:r><w:rPr><w:rFonts w:ascii="Cambria Math" w:hAnsi="Cambria Math"/></w:rPr><m:t>=4z(1−z)(z−θ)+</m:t></m:r>
    <m:sSub>
      <m:sSubPr><m:ctrlPr><w:rPr><w:rFonts w:ascii="Cambria Math" w:hAnsi="Cambria Math"/></w:rPr></m:ctrlPr></m:sSubPr>
      <m:e><m:r><w:rPr><w:rFonts w:ascii="Cambria Math" w:hAnsi="Cambria Math"/></w:rPr><m:t>u</m:t></m:r></m:e>
      <m:sub><m:r><w:rPr><w:rFonts w:ascii="Cambria Math" w:hAnsi="Cambria Math"/></w:rPr><m:t>res</m:t></m:r></m:sub>
    </m:sSub>
    <m:r><w:rPr><w:rFonts w:ascii="Cambria Math" w:hAnsi="Cambria Math"/></w:rPr><m:t>(t)(1−z)−</m:t></m:r>
    <m:sSub>
      <m:sSubPr><m:ctrlPr><w:rPr><w:rFonts w:ascii="Cambria Math" w:hAnsi="Cambria Math"/></w:rPr></m:ctrlPr></m:sSubPr>
      <m:e><m:r><w:rPr><w:rFonts w:ascii="Cambria Math" w:hAnsi="Cambria Math"/></w:rPr><m:t>u</m:t></m:r></m:e>
      <m:sub><m:r><w:rPr><w:rFonts w:ascii="Cambria Math" w:hAnsi="Cambria Math"/></w:rPr><m:t>rec</m:t></m:r></m:sub>
    </m:sSub>
    <m:r><w:rPr><w:rFonts w:ascii="Cambria Math" w:hAnsi="Cambria Math"/></w:rPr><m:t>(t)z,</m:t></m:r>
  </m:oMath>
</m:oMathPara>
"""


def replace_text(paragraph, value: str) -> None:
    if len(paragraph.runs) == 1:
        paragraph.runs[0].text = value
    else:
        paragraph.clear()
        paragraph.add_run(value)


def set_rich_runs(paragraph, segments: list[tuple[str, bool]]) -> None:
    paragraph.clear()
    for text, is_bold in segments:
        run = paragraph.add_run(text)
        if is_bold:
            run.bold = True


def remove_paragraph(paragraph) -> None:
    paragraph._p.getparent().remove(paragraph._p)


def add_hyperlink(paragraph, url: str, label: str) -> None:
    hyperlink = OxmlElement("w:hyperlink")
    hyperlink.set(
        qn("r:id"), paragraph.part.relate_to(url, RT.HYPERLINK, is_external=True)
    )
    run = OxmlElement("w:r")
    text = OxmlElement("w:t")
    text.text = label
    run.append(text)
    hyperlink.append(run)
    paragraph._p.append(hyperlink)


def replace_inline_image(paragraph, image_path: Path, width_in: float) -> None:
    old_rids = [
        blip.get(qn("r:embed"))
        for blip in paragraph._p.xpath('.//*[local-name()="blip"]')
        if blip.get(qn("r:embed"))
    ]
    paragraph.clear()
    paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    paragraph.paragraph_format.keep_with_next = True
    paragraph.add_run().add_picture(str(image_path), width=Inches(width_in))
    for rid in old_rids:
        paragraph.part.rels.pop(rid, None)


def replace_omml(paragraph, omml_xml: str) -> None:
    for child in list(paragraph._p):
        if child.tag != qn("w:pPr"):
            paragraph._p.remove(child)
    paragraph._p.append(etree.fromstring(omml_xml.encode("utf-8")))
    paragraph.paragraph_format.keep_together = True


def style_title(document: Document) -> None:
    style = document.styles["Title"]
    style.font.color.rgb = RGBColor(0, 0, 0)
    border = style.element.find(".//" + qn("w:pBdr"))
    if border is not None:
        border.getparent().remove(border)


def expand_citation_range(content: str) -> list[int]:
    result: list[int] = []
    for part in content.split(","):
        bounds = re.split("[–-]", part)
        result.extend(range(int(bounds[0]), int(bounds[-1]) + 1))
    return result


def build_manuscript_docx() -> tuple[Path, dict[str, int]]:
    doc = Document(PLOS_TEMPLATE / "02_Manuscript_PLOS_CompBio.docx")
    p = doc.paragraphs

    # --- Front matter ---
    replace_text(p[0], TITLE)
    style_title(doc)
    remove_paragraph(p[1])

    p[2].clear()
    for name, marker, separator in [
        ("Jorgelindo da Veiga Moreira", "1,*", ", "),
        ("Laurent Schwartz", "2", ", "),
        ("Mario Jolicoeur", "1", ""),
    ]:
        p[2].add_run(name)
        p[2].add_run(marker).font.superscript = True
        p[2].add_run(separator)

    replace_text(
        p[3],
        "¹ Research Laboratory in Applied Metabolic Engineering, "
        "Department of Chemical Engineering, Polytechnique Montréal, "
        "Montréal, Québec, Canada",
    )
    replace_text(
        p[4],
        "² Assistance Publique–Hôpitaux de Paris, Avenue Victoria, Paris, France",
    )
    p[5].clear()
    p[5].add_run("*Correspondence to Jorgelindo da Veiga Moreira (")
    add_hyperlink(p[5], f"mailto:{EMAIL}", EMAIL)
    p[5].add_run(").")

    replace_text(p[8], ABSTRACT)
    p[9].insert_paragraph_before(f"Keywords: {KEYWORDS}")
    remove_paragraph(p[9])
    remove_paragraph(p[10])

    # --- Introduction ---
    replace_text(
        p[12],
        "Mitochondria convert redox free energy into a transmembrane "
        "electrochemical proton gradient. Within the chemiosmotic framework [1], "
        "electron transport chain complexes I, III, and IV translocate protons "
        "from the matrix to the intermembrane space, and proton return through "
        "ATP synthase couples stored free energy to ATP synthesis [37]. The "
        "resulting protonmotive force, Δp, comprises an electrical component, "
        "ΔΨm, and a chemical pH-gradient component, ZTΔpH. Experimental studies "
        "and mechanistic models show that the partition between these "
        "contributions can vary while total Δp remains constrained [2,38]. A "
        "reduced description must therefore resolve ΔΨm and ΔpH separately "
        "before combining them into Δp.",
    )
    replace_text(
        p[14],
        "Cell-cycle progression alters mitochondrial demand and regulation, "
        "but published studies do not define a universal bioenergetic phase "
        "program. Mitochondrial hyperfusion near G1/S has been linked to "
        "increased ΔΨm and ATP output [4], Cyclin B1–Cdk1 enhances Complex I "
        "respiration at G2/M [5], Aurora kinase A (AURKA) interacts with ATP "
        "synthase to regulate bioenergetics and cell survival [32], mitotic "
        "Drp1 phosphorylation drives fission [6], and transient depolarization "
        "occurs during M phase [7]. Quantitative measurements in cancer cells "
        "revealed substantial intercellular ΔΨm heterogeneity without a simple "
        "phase correlation [8], whereas G1 progression increased oxidative "
        "capacity [9] and early mitosis in lymphocytic leukemia cells paired "
        "hyperpolarization with an approximately 50% drop in ATP synthesis [10]. "
        "Cell type, synchronization, nutrients, and measurement modality thus "
        "define each experimental context. Figure 1 illustrates the "
        "phase-associated morphology used to contextualize the nominal "
        "computational schedule.",
    )
    replace_text(
        p[17],
        "Mitochondrial bioenergetic state also feeds back on cell-cycle "
        "progression and organelle quality control. In budding yeast, reduced "
        "ΔΨm delayed G1/S progression and potential restoration rescued timing, "
        "supporting a retrograde bioenergetic signal [11]. In mammalian cells, "
        "selective fission and fusion segregate depolarized mitochondria for "
        "autophagic removal when recovery fails [35,36].",
    )
    p[18].insert_paragraph_before(
        "Time-dependent responses to depolarization link bioenergetics "
        "directly to mitochondrial quality control. In live cells, partial "
        "depolarization under continuous intermediate protonophore exposure "
        "(5 μM CCCP) elicited transient PINK1 pulses, whereas repeated "
        "high-dose protonophore pulses (10 μM CCCP) causing complete "
        "depolarization drove stepwise Parkin accumulation across successive "
        "insults [27]. More broadly, Desmaison and Bertolin framed "
        "mitochondrial heterogeneity as a dynamic organelle ecosystem in which "
        "distinguishing transient stress-induced functional states from "
        "temporally persistent subclasses remains a central challenge [30]. "
        "These findings motivate a bioenergetic question: can prior stress "
        "alter subsequent Δp trajectories after the energetic state and "
        "external inputs are matched?"
    )
    replace_text(
        p[19],
        "Mitochondrial subsystems can display nonlinear oscillations, "
        "hysteresis, or bistability in other contexts. Triggered reactive "
        "oxygen species release drives synchronized whole-cell ΔΨm oscillations "
        "in cardiac myocytes [39], coupled modeling and experiments support "
        "hysteretic mitochondrial permeability transition pore opening [12], "
        "and a mechanistic Complex II model predicts bistable succinate "
        "oxidation and ROS production [13]. The cell-cycle relay studied here "
        "is a distinct hypothesis evaluated by its dynamical consequences and "
        "controller-discriminating predictions.",
    )
    replace_text(
        p[20],
        "This distinction matters because the principal observables are "
        "difficult to quantify and spatially heterogeneous. Potentiometric "
        "probes require calibration for mitochondrial mass, probe "
        "redistribution, quenching, and plasma-membrane potential [14,37], and "
        "matrix pH reporters require in situ calibration with a defined "
        "intermembrane-space reference [21,22,38]. Furthermore, individual "
        "cristae can sustain independent membrane potentials and local "
        "protonmotive forces [33,34], and cellular ATP demand can establish "
        "metabolically distinct mitochondrial subpopulations [31]. Experimental "
        "model discrimination therefore requires an explicit separation of "
        "measured observables, derived quantities, latent states, imposed "
        "inputs, and adjustable parameters.",
    )
    replace_text(
        p[24],
        p[24].text.replace(
            "We tested whether",
            "Using the model in Fig. 2, we tested whether",
            1,
        ),
    )

    # --- Replace inline figures with Scientific Reports publication PNGs ---
    figure_widths = {15: 6.4, 22: 6.4, 29: 6.4, 41: 6.4, 63: 5.8, 69: 6.4}
    for num, para_idx in enumerate((15, 22, 29, 41, 63, 69), start=1):
        png_path = SREP_FIGURES / f"Fig{num}.png"
        assert png_path.is_file(), f"Missing publication PNG: {png_path}"
        replace_inline_image(p[para_idx], png_path, figure_widths[para_idx])

    # --- Figure legends (bold lowercase panel labels, <= 350 words each) ---
    set_rich_runs(
        p[16],
        [
            ("Figure 1. ", True),
            (
                "Illustrative phase-associated mitochondrial morphology used to "
                "contextualize the nominal computational schedule. The schematic "
                "summarizes one experimentally motivated fusion–fission sequence "
                "across G1, G1/S, S/G2, and M, motivated by G1/S hyperfusion [4] "
                "and mitotic Drp1-mediated fission and M-phase depolarization [6,7]. "
                "It is a qualitative, system-dependent hypothesis rather than a "
                "quantitative or universal phase program. Morphology remains outside "
                "the electrochemical state vector, and no morphology-to-respiration "
                "transfer function is assumed.",
                False,
            ),
        ],
    )
    set_rich_runs(
        p[23],
        [
            ("Figure 2. ", True),
            (
                "Minimal electrochemical control model for mitochondrial energetic "
                "hysteresis. A normalized cell-cycle coordinate prescribes "
                "dimensionless ETC-source-gain sc and ATP-linked proton-return-load "
                "Dc factors; the fusion–fission sequence provides qualitative context "
                "and is not a model state. The latent relay q commands the regulated "
                "part of one modeled ETC proton-source term: it activates when "
                "inactive and Δp≤pon, deactivates when active and Δp≥poff, and "
                "otherwise retains its preceding value. The plant resolves positive "
                "inner-membrane-potential magnitude ΔΨm and "
                "matrix-minus-intermembrane-space ΔpH; their sum Δp=ΔΨm+ZTΔpH closes "
                "the feedback loop. The schematic shows the nominal a(t)=1 protocol "
                "with dimensional return terms jATP=gATP Dc Δp/V0 and "
                "jleak=gL Δp/V0; declared perturbations multiply the source by an "
                "external scale a(t). A fixed residual-source term b0=0.05 remains "
                "inside jpump when q=0 as a high-contrast convention rather than an "
                "estimate that physiological ETC activity falls to 5%. The capacitor "
                "symbol denotes charge separation, whereas τΨ and τH are "
                "coarse-grained phase-envelope response scales in normalized cycle "
                "units. The seven adjustable parameters are τΨ, τH, gL, gATP, kc, "
                "pon, and poff; b0, fΨ, Δprev, and V0 are fixed structural "
                "conventions examined by sensitivity analyses. Here [x]+=max(x,0), "
                "and reverse transport is not represented.",
                False,
            ),
        ],
    )
    set_rich_runs(
        p[30],
        [
            ("Figure 3. ", True),
            ("Prescribed inputs and event-resolved recurring electrochemical response. ", False),
            ("a", True),
            (" Normalized ETC-source-gain sc and ATP-linked proton-return-load Dc inputs. ", False),
            ("b", True),
            (" ΔΨm and matrix-minus-intermembrane-space ΔpH displayed on independent axes; visual proximity does not imply numerical equivalence. ", False),
            ("c", True),
            (" Derived Δp, lower and upper thresholds, and root-localized directed switching events. ", False),
            ("d", True),
            (" Latent relay command q and normalized jpump, including the fixed b0=0.05 term when q=0. Shaded bands delimit the imposed G1, G1/S, S/G2, and M intervals.", False),
        ],
    )
    set_rich_runs(
        p[42],
        [
            ("Figure 4. ", True),
            ("Phase-resolved outputs, perturbation responses, and period-2 subharmonic locking. ", False),
            ("a–c", True),
            (" Within-phase means (symbols) and minimum-to-maximum ranges (whiskers) for ΔΨm, ΔpH, and derived Δp under the nominal schedule. ", False),
            ("d", True),
            (" Within-phase q=1 occupancy fraction (bars, left axis) and mean jpump (points, right axis); residual b0=0.05 keeps jpump nonzero when q=0. ", False),
            ("e", True),
            (" Summary across the five perturbation scenarios showing detected period k, switch count per cycle, relay-on duty, mean Δp, and mean jpump (trapezoidal quadrature over full closed periodic orbits). ", False),
            ("f", True),
            (" Live two-cycle period-2 (1:2 subharmonic) orbit under 60% ETC-source scaling (etc_source_0.6x; k=2 cycles, 1.0 switch/cycle, 68.0% duty, mean Δp=176.28 mV, mean jpump=0.1345), alternating an unswitched charging cycle with a two-switch discharging cycle.", False),
        ],
    )
    set_rich_runs(
        p[64],
        [
            ("Figure 5. ", True),
            ("Transient relay history dependence, blind broad-start model discrimination, and parameter recovery. ", False),
            ("a", True),
            (" Quasistatic Δp sweep showing distinct activation (pon=155 mV) and deactivation (poff=190 mV) thresholds. ", False),
            ("b", True),
            (" Matched-state simulations initialized inside the hysteresis band (ΔΨm=135 mV, ΔpH=0.6095) with opposite admissible commands q(0)=0 or 1 reach a 34.0 mV maximum sampled Δp separation at cycle phase 0.8625 before decaying transiently (half-life ~1.5 cycles, <2 mV by cycle 6) onto the unique forced attractor. ", False),
            ("c,d", True),
            (" Blind broad-start refitted controller predictions for ΔΨm and ΔpH; cycles 1–2 show the pre-perturbation baseline and cycles 2–5 show the held-out triangular source ramp (points carry 2 mV and 0.02 pH synthetic noise). ", False),
            ("e", True),
            (" Ten-replicate blind parameter recovery achieving 10/10 Gaussian noise-floor convergence (wMSR 0.826–1.097) and per-parameter absolute relative errors. ", False),
            ("f", True),
            (" Symmetric 3×3 blind cross-recovery confusion matrix (held-out ΔNLL relative to row winner; 3/3 diagonal rank-1 wins, 0 relay false positives).", False),
        ],
    )
    set_rich_runs(
        p[70],
        [
            ("Figure 6. ", True),
            ("Event-resolved prospective slow-state extension generating protocol-dependent persistence and reversal. ", False),
            ("a", True),
            (" Restriction and recovery inputs ures(t) and urec(t) in normalized coordinates. ", False),
            ("b", True),
            (" Latent slow state z and its imposed zero-input basin boundary z=0.5. ", False),
            ("c", True),
            (" Derived Δp relative to fast-relay thresholds pon and poff integrated with event-resolved DOP853 (maximum guard residual 1.11×10⁻¹⁶ V). ", False),
            ("d", True),
            (" Per-cycle spans of ΔΨm, ΔpH, and Δp normalized to pre-pulse baseline. Short and long recovery pulses end in opposite basins by construction; this panel is a prospective protocol map rather than evidence for a biological slow state.", False),
        ],
    )

    # --- Results updates ---
    replace_text(
        p[31],
        "Phase averages reflected the imposed scenario. Mean Δp was 177.51 mV "
        "in G1, 186.13 mV in G1/S, 171.25 mV in S/G2, and 158.47 mV in M. The "
        "q=1 fractions were 100.0%, 8.5%, 0.0%, and 43.0%, respectively. Mean "
        "jpump remained nonzero during q=0 because the residual-source term is "
        "part of the source law. These phase values are conditional synthetic "
        "outputs, not calibration targets or universal mammalian constants.",
    )
    replace_text(
        p[39],
        "The controller activated the modeled ETC proton-pumping term by "
        "switching q to 1 when Δp fell to 155 mV and deactivated it by "
        "switching q to 0 when Δp reached 190 mV. Between these thresholds, "
        "Δp alone did not specify the command because the preceding relay "
        "state was retained. This prescribed two-threshold rule is the only "
        "source of hysteresis in the fast model (Fig. 2 and Methods).",
    )
    replace_text(
        p[40],
        "The phase-resolved summaries made the conditional differences "
        "explicit (Fig. 4a–d). Mean ΔΨm was 139.2, 147.0, 133.5, and 122.0 mV "
        "across G1, G1/S, S/G2, and M; mean ΔpH was 0.622, 0.636, 0.614, and "
        "0.594. Within-phase ranges crossed several phase boundaries, and the "
        "relay command could not be reconstructed from an instantaneous Δp "
        "value inside the 155–190 mV band. Figure 4d also separates q from "
        "jpump because the fixed residual-source term preserves a small "
        "modeled source when q=0.",
    )
    replace_text(
        p[44],
        "The effect of initial relay state was isolated while holding the "
        "initial electrochemical state and forcing fixed (Fig. 5a,b). Two "
        "simulations began inside the hysteresis band with identical "
        "ΔΨm=135 mV, ΔpH=0.6095, phase, inputs, and parameters, but with the "
        "two admissible relay histories q(0)=0 and q(0)=1. The maximum sampled "
        "Δp separation reached 34.0 mV at cycle phase 0.8625, after one relay "
        "switch in each trajectory. Extending these trajectories beyond one "
        "cycle showed that the discrete relay re-synchronized during cycle 2 "
        "and the Δp separation decayed with a half-life of approximately "
        "1.5 cycles, falling below the 2 mV observation noise floor by cycle 6 "
        "(1.29 mV) as both trajectories converged onto the unique forced "
        "attractor. This matched-state calculation demonstrates transient "
        "relay memory rather than permanent bistability or coexisting attractors.",
    )
    replace_text(
        p[48],
        "An exploratory event-resolved threshold-width response scan varied "
        "poff−pon from 5 to 130 mV at a fixed 172.5 mV midpoint. Seventeen "
        "directional samples, including a duplicated nominal sample, were "
        "seeded outward from the 35 mV response. Three scan records refined to "
        "two-switch period-one fixed points, representing two unique widths "
        "(30 and 35 mV) because the nominal 35 mV record was duplicated; one "
        "refined to a multi-switch fixed point, and three refined to "
        "continuously engaged fixed points. Ten attempted roots did not meet "
        "the period-one criterion (two retained two switches and eight had "
        "nonstandard or higher-period itineraries). Itinerary-change candidates "
        "were bracketed over 20–25, 15–20, 10–15, 40–45, and 70–85 mV, "
        "depending on scan direction and phase-zero relay state. These narrow "
        "locking bounds reflect a narrow 1:1 Arnold tongue for the forced "
        "relaxation oscillator and remain an exploratory response scan rather "
        "than bifurcation or branch-continuation evidence.",
    )
    replace_text(
        p[49],
        "Perturbations separated period-1 compensation, period-2 subharmonic "
        "locking, and loss of upper-threshold reachability",
    )
    replace_text(
        p[50],
        "Perturbation scenarios were integrated over 32 cycles and summarized "
        "by trapezoidal quadrature over the full detected periodic orbit "
        "(Fig. 4e). Moderate increases in proton return preserved closed "
        "period-1 (k=1) two-switch orbits while raising relay-on occupancy. "
        "Increasing proton leak by 80% raised the q=1 duty cycle from 0.349 "
        "to 0.462 (2 switches/cycle) at a mean Δp of 172.32 mV. Increasing "
        "ATP-linked proton return by 30% raised duty to 0.453 (2 switches/cycle) "
        "at a mean Δp of 172.24 mV. Both period-1 orbits satisfied "
        "cycle-averaged flux balance to within 1×10⁻⁵.",
    )
    replace_text(
        p[51],
        "Reducing the normalized ETC-source scale to 60% broke 1:1 locking and "
        "produced a closed period-2 (1:2 subharmonic) orbit spanning two full "
        "cell cycles (k=2; Fig. 4e,f). One charge–discharge loop executed two "
        "switches per two-cycle period (1.0 switch/cycle), alternating an "
        "unswitched charging cycle at q=1 with a two-switch discharging cycle. "
        "Integrated over the full two-cycle period, relay-on duty nearly "
        "doubled from 34.9% to 68.0% (0.680), mean Δp was 176.28 mV, and mean "
        "jpump (0.1345) matched mean jreturn (0.1344) with a flux-balance "
        "residual below 1×10⁻⁴. Period-2 subharmonic locking thus extended "
        "duty-cycle compensation when a single cell cycle could no longer "
        "recharge Δp to poff.",
    )
    replace_text(
        p[52],
        "At 30% of the nominal ETC-source scale, the orbit returned to "
        "period-1 (k=1) with zero switches: the relay remained continuously "
        "engaged (q=1, duty 1.0), Δp contracted to 158.66–163.41 mV (mean "
        "161.87 mV), and the upper-threshold reachability margin fell to "
        "−26.59 mV relative to the 190 mV deactivation boundary. Loss of "
        "switching therefore reports insufficient normalized source drive to "
        "reach poff; biological interpretation requires concurrent corrected "
        "OCR, viability, and cell-state measurements.",
    )
    replace_text(
        p[53],
        "A 7D Latin-hypercube screen separated numerical boundedness from 1:1 periodic locking",
    )
    replace_text(
        p[54],
        "We evaluated 128 parameter sets drawn from a seeded 7D Latin-hypercube "
        "design (scipy.stats.qmc.LatinHypercube) varying the five kinetic "
        "parameters by ±20%, threshold width by ±20%, and common threshold "
        "offset by ±5 mV over 20 prescribed cycles. All 128/128 draws (100.0%) "
        "remained within the prespecified numerical bounds (ΔΨm 80–200 mV, "
        "ΔpH 0.1–1.2, Δp 120–230 mV, ≤6 switches/cycle).",
    )
    replace_text(
        p[55],
        "Separating boundedness from periodic locking revealed substantial "
        "dynamical diversity: 69/128 draws (53.9%) closed as genuine period-1 "
        "two-switch orbits, whereas 59/128 draws (46.1%) entered subharmonic "
        "or unlocked regimes (13 closed higher-period orbits with k∈{2,3,4} "
        "and 46 unlocked or aperiodic trajectories). Thus, trajectory "
        "boundedness across ±20% parameter variation does not imply broad 1:1 "
        "phase-locking robustness or population-level biological probability.",
    )
    replace_text(
        p[58],
        "This establishes conditional uniqueness of lumped coefficients, not "
        "structural identifiability of the partially observed hybrid model. "
        "The result fails when q(t) is ambiguous, one directed crossing is "
        "absent, forcing lacks persistent excitation, or b0, fΨ, V0, or Δprev "
        "is unknown. Under independent 2 mV ΔΨm and 0.02 pH noise, blind "
        "broad-start two-stage optimization without ground-truth "
        "initialization converged to the Gaussian noise floor in all 10/10 "
        "replicates (Fig. 5e; weighted mean squared residual wMSR 0.826–1.097, "
        "median 0.891, matching expected 1−p/N≈0.96). Median absolute relative "
        "errors (with 5th–95th percentile ranges across the 10 replicates) "
        "were 3.59% (1.17–5.48%) for τΨ, 5.92% (3.27–11.73%) for τH, 11.48% "
        "(5.79–58.65%) for gL, 3.98% (1.03–17.85%) for gATP, 14.60% "
        "(2.33–27.60%) for kc, 0.30% (0.13–0.53%) for pon, and 0.27% "
        "(0.11–0.56%) for poff. These 5th–95th percentile ranges are "
        "descriptive order statistics across ten Monte Carlo realizations, not "
        "confidence intervals. Even under this noise-floor blind recovery, "
        "strong local correlation between gL and gATP left leak and source-gain "
        "directions less tightly constrained than the switching thresholds [17,18].",
    )
    replace_text(
        p[59],
        "Blind broad-start held-out tests and 3×3 cross-recovery separated the "
        "generating controller without oracle starts",
    )
    replace_text(
        p[60],
        "The two-threshold relay, a memoryless sigmoid, and a single-threshold "
        "relaxing controller were jointly fitted with the same five plant "
        "nuisance parameters to n=128 calibration observations across two "
        "one-cycle synthetic transients (fixed b0=0.05 in all families). "
        "To eliminate oracle-start bias, every family used ground-truth-blind "
        "two-stage optimization over broad phenomenological bounds (seeded "
        "Latin-hypercube global differential evolution followed by "
        "derivative-free Nelder–Mead and Powell refinement and exact DOP853 "
        "trust-region reflective polishing across five broad basins).",
    )
    replace_text(
        p[61],
        "Fitted controllers were scored without refitting on n=128 held-out "
        "observations across two protocols (a triangular source ramp and a "
        "mixed perturbation sequence; Fig. 5c,d). Under relay-generated truth, "
        "the blind-fitted relay achieved calibration wRSS=123.60, held-out "
        "Gaussian NLL=−457.54, mean trajectory NRMSE=0.0308, 0 unmatched "
        "held-out events, and 0.0156 cycles event-time MAE. The "
        "single-threshold relaxing controller ranked second (calibration "
        "wRSS=274.98, held-out NLL=+746.33, ΔNLL=+1203.88 or 9.41 per "
        "observation, NRMSE=0.328, 10 unmatched events), and the memoryless "
        "sigmoid ranked third (calibration wRSS=551.72, held-out NLL=+1220.86, "
        "ΔNLL=+1678.41 or 13.11 per observation, NRMSE=0.394, 12 unmatched "
        "events). Refining solver tolerances preserved the ranking with "
        "maximum reference-to-tight changes of 0.151 in total NLL and "
        "1.13×10⁻⁵ in mean NRMSE.",
    )
    replace_text(
        p[62],
        "Two additional tests addressed model-selection symmetry and latent "
        "initial states. In a symmetric 3×3 blind cross-recovery matrix "
        "generating synthetic data from each controller family in turn "
        "(Fig. 5f), the true generating family won held-out NLL in 3/3 cases "
        "with 0 relay false positives (the relay ranked third under both "
        "sigmoid truth, ΔNLL=+125.10, and relaxing single-threshold truth, "
        "ΔNLL=+394.55). For held-out trajectories initialized inside the "
        "hysteresis band (Δp(0)=172.52 mV across four protocol×q(0) cases) "
        "with unknown q(0), misspecifying q(0) penalized the relay by "
        "+2222.04 NLL (−886.70 to +1335.34), whereas marginalizing over "
        "q(0)∈{0,1} incurred only the exact 4 ln 2=2.77-nat prior overhead "
        "(−883.93) and cycle-0 prefix selection achieved 4/4 (100%) mode "
        "accuracy (−886.70), preserving the relay's rank-1 margin. The ideal "
        "instantaneous single-threshold comparator remained unranked because "
        "direct coupling creates a sliding/chattering singularity.",
    )
    replace_text(
        p[66],
        "Prespecified structural alternatives varied electrical allocation fΨ, "
        "Δprev, phase boundaries, source-program amplitude, return-law form, "
        "and fixed residual source b0 across the 5-cycle baseline and 4-cycle "
        "held-out source-ramp intervals. Electrical allocation and Δprev "
        "produced the largest shifts (maximum trajectory NRMSE=0.8590 for low "
        "fΨ). Residual-source sensitivity revealed a narrow 1:1 Arnold tongue: "
        "validated period-1 two-switch roots existed at b0∈{0.0, 0.025, 0.05} "
        "but already lost period-1 locking at b0=0.075 and 0.10. Higher "
        "residual values further suppressed switching: b0=0.25 reduced event "
        "counts from 10 to 5 over the 5-cycle baseline and from 8 to 5 over "
        "the 4-cycle held-out ramp, and b0=0.50 yielded 0 baseline and 2 "
        "held-out events. Nonlinear leak and saturating ATP-return variants "
        "had smaller local effects near the nominal orbit, though real proton "
        "conductance can be non-ohmic [19]. Finally, substituting eΨ=ΔΨm/Δp "
        "cancels Δp in jreturn, making the continuous plant piecewise-affine "
        "with exact V0 rescaling invariance and tightly pinning ΔΨm/Δp to "
        "0.767–0.793 around fΨ=0.78; structural choices therefore require "
        "calibration or nested comparison before biological interpretation.",
    )
    replace_text(
        p[68],
        "To separate rapidly decaying relay memory from slower persistence, "
        "we coupled the fast plant one way to a single latent state z∈[0,1] "
        "integrated with event-resolved DOP853 (maximum guard residual "
        "1.11×10⁻¹⁶ V; Fig. 6a–d). Increasing z attenuated cell-cycle phase "
        "modulation via μ=1−z and blended the discrete relay into a continuous "
        "midpoint-balancing engagement qeff=(1−z)q+z qsteady. A restriction "
        "pulse pushed z above the imposed separatrix θ=0.5 and collapsed "
        "cycle-resolved Δp oscillations; after withdrawal, a short recovery "
        "pulse remained above z=0.5 whereas a longer pulse crossed below "
        "z=0.5 and restored two-switch cycling. Across 806 recovery protocols, "
        "194 returned below z=0.5 after eight unforced cycles. Because "
        "bistability and one-way coupling are imposed by construction, this "
        "extension is a prospective protocol map rather than evidence for a "
        "biological slow state.",
    )

    # --- Discussion (concise, <= 4,500 total main-text words, NO subheadings) ---
    replace_text(
        p[72],
        "A two-threshold relay is computationally sufficient to produce "
        "energetic history dependence and a locally stable recurring response "
        "in a minimal two-state inner-membrane model. Notably, the fast "
        "model is not multistable: matched trajectories re-synchronize q "
        "within two cycles and decay below 2 mV by cycle 6 (half-life ~1.5 "
        "cycles) onto a unique forced attractor. Distinguishing this transient "
        "relay memory from persistent bioenergetic states directly addresses "
        "the challenge highlighted by Desmaison and Bertolin of separating "
        "temporary stress-induced functional states from temporally persistent "
        "mitochondrial subclasses [30].",
    )
    replace_text(
        p[73],
        "Prior experiments linked G1 progression to increased oxidative "
        "capacity [9], implicated AURKA in ATP-synthase regulation [32], and "
        "inferred reduced mitotic ATP synthesis alongside hyperpolarization "
        "[10]. The proposed relay does not fit those cell-specific datasets "
        "but adds a sharp dynamical prediction: phase delay alone cannot prove "
        "hysteresis because paired ascending and descending Δp trajectories "
        "must resolve distinct activation and deactivation thresholds.",
    )
    replace_text(
        p[74],
        "Resolving ΔΨm and ΔpH separately remains necessary because total Δp "
        "conceals how electrical and chemical components are partitioned [2,38]. "
        "The dimensionless fractions u=ΔΨm/Δp and 1−u=ZTΔpH/Δp sum to one, "
        "whereas h=Δp/ΔΨm=1+ZTΔpH/ΔΨm is only an inverse-composition index, "
        "not power, work, or respiratory flux.",
    )
    remove_paragraph(p[75])
    replace_text(
        p[76],
        "Two structural limitations of the reduced plant must be stated "
        "openly. First, substituting eΨ=ΔΨm/Δp and eH=ZTΔpH/Δp cancels Δp "
        "from jreturn, leaving each fixed-relay continuous subsystem "
        "piecewise-affine with exact V0 gauge invariance and pinning ΔΨm/Δp "
        "narrowly around fΨ=0.78 (0.767–0.793). Second, τΨ and τH are "
        "coarse-grained cycle-envelope inertia scales absorbing slow "
        "remodeling, buffering, counter-ion transport, and reporter averaging "
        "rather than millisecond membrane RC charging, and the linear leak "
        "law is only a local approximation to non-ohmic proton conductance [19]. "
        "Moreover, the lumped single-compartment model averages over "
        "intra-organellar cristae ΔΨm and local PMF heterogeneity [33,34] as "
        "well as ATP-demand-driven mitochondrial subpopulations [31]. Detailed "
        "biophysical models are required when stoichiometry, redox state, or "
        "spatial microdomains govern the question [15].",
    )
    replace_text(
        p[77],
        "Return-map and saltation analyses confirm local asymptotic stability "
        "for the nominal transverse two-event orbit [16], while the "
        "threshold-width scan, basal-source breakdown at b0=0.075, and 53.9% "
        "period-1 closure rate in the 7D Latin-hypercube screen demonstrate "
        "that 1:1 two-switch locking occupies a narrow Arnold tongue. "
        "Subharmonic period-2 locking, observed here under 60% ETC-source "
        "restriction (Fig. 4f), is therefore an expected dynamical regime "
        "rather than a numerical anomaly. Because resting cellular ETC "
        "activity typically exceeds 5%, biological tests must evaluate "
        "whether higher basal respiration co-scaled with proton return "
        "preserves switching or shifts cells into subharmonic or unswitched "
        "regimes.",
    )
    replace_text(
        p[78],
        "Perturbations separated three regimes relevant to mitochondrial "
        "quality control: period-1 duty-cycle compensation under elevated "
        "leak or ATP demand, period-2 subharmonic compensation under moderate "
        "source loss, and persistent engagement with a negative upper-threshold "
        "margin (−26.59 mV) under severe source restriction. Near-nominal mean "
        "Δp can therefore mask substantial shifts in underlying proton fluxes, "
        "whereas failure to reach the recovery threshold parallels the "
        "persistent depolarization that marks organelles for fission-mediated "
        "segregation and mitophagy [35,36].",
    )
    replace_text(
        p[79],
        "Blind broad-start optimization resolved non-smooth hybrid fitting "
        "without oracle seeding, achieving 10/10 noise-floor parameter "
        "recovery (wMSR 0.826–1.097), 3/3 symmetric cross-recovery with zero "
        "relay false positives, and robust unknown-q(0) scoring via "
        "marginalization or cycle-0 prefix selection. Even under this "
        "favorable synthetic design, strong correlation between gL and gATP "
        "left leak and source-gain parameters less constrained than thresholds "
        "[17,18], and high sensitivity to fΨ, Δprev, and b0 argues for nested "
        "model comparison rather than fixing closure constants as known biology.",
    )
    remove_paragraph(p[80])
    replace_text(
        p[81],
        "An explicit observation contract is essential for experimental "
        "testing. Quantitative ΔΨm requires calibrated potentiometric-probe "
        "modeling correcting for plasma-membrane potential, mitochondrial "
        "mass, redistribution, binding, and quenching [14,20,37]. ΔpH requires "
        "contemporaneously calibrated matrix and intermembrane-space reporters "
        "because cytosolic pH is not automatically an intermembrane-space "
        "substitute [21,22,38]. Corrected OCR [23] constrains the ETC-source "
        "flux only through an experiment-specific H+/O2 stoichiometry and "
        "cannot be equated directly with q or ATP synthesis [24,25,37].",
    )
    replace_text(
        p[82],
        "Cell-cycle bioenergetic schedules vary across systems [4–10], and "
        "simulations confirmed that entrainment, event order, phase assignment, "
        "and duty depend on the imposed forcing. Experimental comparisons "
        "must therefore measure phase-aligned covariates independently and "
        "hold them fixed across candidate controller families. Structural "
        "remodeling provides an orthogonal readout: electron tomography and "
        "proteomics in human placenta resolved network and crista differences "
        "between progenitor and differentiated trophoblasts [28], while "
        "low-illumination live crista restoration (DeepCristae) [29] can track "
        "structure alongside calibrated energetic reporters without "
        "constraining the relay parameters directly.",
    )
    replace_text(
        p[83],
        "The one-coordinate slow extension (Fig. 6) is strictly prospective: "
        "its bistable cubic potential and one-way coupling are imposed, with no "
        "feedback from the fast plant and no observation map. It illustrates "
        "how a slow persistence variable differs from transient relay memory "
        "without providing evidence for a biological slow state [30].",
    )
    replace_text(
        p[84],
        "A direct experimental falsification test would track live cell "
        "lineages with a phase reporter such as PIP-FUCCI [26] through "
        "distinct perturbation histories and compare recovery at matched "
        "final exposure, cell-cycle phase, ΔΨm, and ΔpH while monitoring "
        "mitochondrial mass, viability, and live crista architecture [29]. "
        "Each candidate controller should refit shared plant parameters "
        "blindly and marginalize or infer initial latent state before "
        "predicting held-out ΔΨm and ΔpH trajectories, with corrected OCR [23] "
        "and directed crossing order as independent checks. Convergence of "
        "calibrated trajectories under matched conditions without resolvable "
        "activation–deactivation separation would falsify this relay mechanism.",
    )
    remove_paragraph(p[85])
    replace_text(
        p[86],
        "In summary, a minimal two-threshold electrochemical relay suffices "
        "to generate transient history-dependent protonmotive force, period-2 "
        "subharmonic compensation, and distinguishable held-out trajectory "
        "predictions under blind inference. Global hybrid stability, formal "
        "structural identifiability under partial observation, and biological "
        "existence remain open experimental and mathematical questions.",
    )

    # --- Methods ---
    replace_text(p[87], "Methods")
    replace_text(
        p[89],
        "The fast model is a deterministic hybrid system with two continuous "
        "states, positive inner-membrane potential magnitude ΔΨm and "
        "matrix-minus-intermembrane-space pH difference ΔpH, and one binary "
        "command q. Table 1 summarizes the experimental status, nominal "
        "values, and operational definitions of all model states, derived "
        "quantities, inputs, and parameters. Time is normalized to a "
        "prescribed cell-cycle scenario; response constants therefore describe "
        "phase-envelope dynamics rather than millisecond membrane charging, "
        "and flux terms are dimensionless drive equivalents rather than "
        "calibrated molar currents. Geometry, cristae architecture, adenine "
        "nucleotides, oxygen, redox state, calcium, reactive oxygen species, "
        "and differentiation lie outside the state vector. No parameter was "
        "fitted to biological data.",
    )
    replace_text(
        p[97],
        "Writing eΨ=ΔΨm/Δp and eH=ZTΔpH/Δp (clipped to [0,1]), substituting "
        "these fractions cancels Δp from the return terms, rendering each "
        "fixed-relay continuous subsystem piecewise-affine on the positive "
        "sub-reversal branch with exact V0 rescaling gauge invariance. The "
        "state balance equations were",
    )
    replace_text(
        p[101],
        "Thus, for pon<Δp<poff, the same continuous state admits either "
        "command according to the preceding trajectory. The nominal schedule "
        "divided a normalized cycle into G1, G1/S, S/G2, and M intervals "
        "[0,0.25), [0.25,0.40), [0.40,0.80), and [0.80,1]. Within each "
        "interval, sc and Dc were linearly interpolated between declared "
        "endpoints. These inputs are synthetic forcing scenarios, not "
        "universal measurements of cell-cycle phases.",
    )
    replace_text(
        p[102],
        "Adaptive DOP853 integration treated forcing boundaries exactly and "
        "localized relay crossings by directed terminal root finding. Default "
        "tolerances were rtol=10⁻¹⁰ and atol=10⁻¹² (maximum internal step "
        "1/64 cycle); periodic-point refinement and Fig. 3 used rtol=10⁻¹¹, "
        "atol=10⁻¹³, maximum step 1/128 cycle, 4,000 output intervals per "
        "cycle, and state scaling (35 mV, 0.055 pH units) for the scaled "
        "fixed-point residual. Matched-state trajectories (Fig. 5b) sampled "
        "2,000 intervals per cycle. Perturbation scenarios ran for 32 cycles "
        "at 1,200 intervals per cycle, detected closed periodic orbits across "
        "candidate periods k∈{1,2,3,4} cycles, and computed cycle averages "
        "by trapezoidal quadrature over the full detected periodic orbit with "
        "root-localized relay duty. The 128-draw boundedness and closure "
        "screen used a seeded 7D Latin-hypercube design "
        "(scipy.stats.qmc.LatinHypercube, seed 20260727) integrated for "
        "20 cycles.",
    )
    replace_text(
        p[106],
        "The dominant return-map multiplier was calculated by centered finite "
        "differences and verified against continuous variational propagation "
        "combined with identity-reset saltation matrices. Exploratory "
        "threshold-width response scanning, one-parameter sweeps, 7D "
        "Latin-hypercube screening, and local multiscale sensitivity "
        "evaluated recurrence, reachability, boundedness, and coefficient "
        "confounding. These calculations establish local nominal stability "
        "and finite-horizon behavior, not global hybrid stability or "
        "structural identifiability.",
    )
    replace_text(
        p[107],
        "For synthetic parameter recovery, we generated ten independent "
        "realizations of noisy ΔΨm and ΔpH (independent Gaussian noise, "
        "standard deviations 2 mV and 0.02 pH units) under four protocols "
        "(baseline and pulses of leak, source capacity, and ATP-linked load). "
        "Seven parameters were estimated per realization without ground-truth "
        "initialization using a blind two-stage optimizer: seeded global "
        "differential evolution initialized by Latin-hypercube sampling over "
        "broad bounds, followed by derivative-free Nelder–Mead and Powell "
        "refinement and exact DOP853 trust-region reflective polishing "
        "(noise-floor criterion wMSR<2.0). In controller discrimination, the "
        "two-threshold relay was compared with a memoryless sigmoid and a "
        "single-threshold relaxing controller,",
    )
    replace_text(
        p[109],
        "using identical plant equations, solver tolerances, and Gaussian "
        "noise across families. Five shared plant parameters and each "
        "controller's parameters were fitted blindly (no oracle starts) over "
        "broad bounds across five deterministic basins to n=128 calibration "
        "observations from two one-cycle transients (leak and source pulses) "
        "and scored without refitting on n=128 held-out observations across "
        "two protocols (a triangular source ramp and a mixed sequence) by "
        "Gaussian NLL and trajectory NRMSE. Structural-choice sensitivity "
        "evaluated a 5-cycle baseline and a 4-cycle held-out source ramp. "
        "Symmetric 3×3 cross-recovery repeated blind fitting and held-out "
        "scoring with synthetic truth generated by each family in turn. "
        "Unknown-q(0) scoring evaluated four in-band held-out cases "
        "(Δp(0)=172.52 mV, two protocols × q(0)∈{0,1}) under known, "
        "misspecified, marginalized, and cycle-0 prefix-selected initial "
        "commands.",
    )
    replace_text(
        p[111],
        "A one-state, one-way extension tested whether an imposed slow "
        "coordinate could generate post-perturbation persistence. A latent "
        "state z∈[0,1] evolved with commitment time τz=2.5 cycles, separatrix "
        "θ=0.5, and quasistatic saddle-node threshold ucrit=0.25 under",
    )
    replace_omml(p[112], EQ8_OMML)
    replace_text(
        p[113],
        "with positive invariance on [0,1] for all ures(t)≥0 and urec(t)≥0 "
        "without artificial clamping and with no feedback from the fast plant "
        "onto z. Increasing z attenuated cell-cycle phase modulation via "
        "μ=1−z, interpolating sc and Dc toward their cycle means (0.562 and "
        "0.663), and blended the discrete relay into a derived midpoint-"
        "balancing continuous engagement qeff=(1−z)q+z qsteady (without "
        "attenuating maximal ETC source capacity). Both coupled trajectories "
        "and the 806-point recovery amplitude–duration scan were integrated "
        "using adaptive event-resolved DOP853 (rtol=10⁻¹⁰, atol=10⁻¹², "
        "maximum guard residual 1.11×10⁻¹⁶ V). Because bistability, coupling "
        "direction, and threshold are imposed assumptions, this extension "
        "provides a falsifiable protocol map rather than evidence for a "
        "biological slow state.",
    )
    p[115].clear()
    p[115].add_run("Simulations, analyses, figures, and manuscript packaging used ")
    software_entries = [
        ("Python 3.14.10", "https://www.python.org"),
        ("NumPy 2.4.3", "https://numpy.org"),
        ("SciPy 1.17.1", "https://scipy.org"),
        ("Matplotlib 3.10.7", "https://matplotlib.org"),
        ("Pillow 11.3.0", "https://python-pillow.org"),
        ("python-docx 1.2.0", "https://python-docx.readthedocs.io"),
        ("pytest 9.0.2", "https://docs.pytest.org"),
    ]
    for idx, (label, url) in enumerate(software_entries):
        if idx == len(software_entries) - 1:
            p[115].add_run(", and ")
        elif idx > 0:
            p[115].add_run(", ")
        p[115].add_run(f"{label} (")
        add_hyperlink(p[115], url, url)
        p[115].add_run(")")
    p[115].add_run(
        ". The Supplementary Code and Data archive contains deterministic "
        "seeds, environment specifications, machine-readable artifacts, "
        "figure generators, and tests. Artificial intelligence tools assisted "
        "manuscript editing and code review; the authors verified all "
        "equations, analyses, citations, and final text."
    )

    # --- Data Availability & Code Availability (before References) ---
    replace_text(
        p[117],
        "The simulation outputs, machine-readable analysis artifacts, and "
        "figure source data underlying all results are included in the "
        "Supplementary Code and Data archive. The study generated and "
        "analyzed synthetic model data only.",
    )
    p[118].insert_paragraph_before("Code Availability", style="Heading 1")
    code_p = p[118].insert_paragraph_before(
        "All model code, analysis and figure-generation scripts, automated "
        "tests, and environment specifications are included in the "
        "Supplementary Code and Data archive and are publicly available at "
    )
    add_hyperlink(code_p, REPO_URL, REPO_URL)
    code_p.add_run(".")

    # Prepare back-matter headings to move after References
    replace_text(p[118], "Additional Information")
    ci_heading = p[119].insert_paragraph_before(
        "Competing interests", style="Heading 2"
    )
    replace_text(
        p[119],
        "Jorgelindo da Veiga Moreira, Laurent Schwartz and Mario Jolicoeur "
        "declare no competing interests.",
    )
    replace_text(
        p[121],
        "Author initials: Jorgelindo da Veiga Moreira (JdVM), Laurent "
        "Schwartz (LS), and Mario Jolicoeur (MJ). JdVM: Conceptualization, "
        "Methodology, Software, Formal analysis, Investigation, "
        "Visualization, Writing – original draft, Writing – review & editing. "
        "LS: Conceptualization, Writing – original draft, Writing – review & "
        "editing. MJ: Methodology, Software, Formal analysis, Validation, "
        "Writing – review & editing. JdVM designed the study, ran the "
        "simulations, and wrote the manuscript. LS reviewed the study and "
        "wrote parts of the manuscript. MJ reviewed the study and implemented "
        "the mathematical descriptions and control-theory aspects. All authors "
        "reviewed and approved the manuscript.",
    )
    remove_paragraph(p[122])
    remove_paragraph(p[123])
    remove_paragraph(p[151])
    remove_paragraph(p[152])

    # Normalize Fig / Figure notation across body text
    for paragraph in doc.paragraphs:
        if paragraph._p is p[124]._p:
            break
        for run in paragraph.runs:
            updated = re.sub(r"\bFig ([1-6])", r"Fig. \1", run.text)
            updated = re.sub(
                r"(^|[.!?]\s+)Fig\.\s+([1-6])", r"\1Figure \2", updated
            )
            if updated != run.text:
                run.text = updated

    # --- Sequential citation renumbering [1]..[N] ---
    citation_re = re.compile(r"\[(\d+(?:\s*[,–-]\s*\d+)*)\]")
    order: OrderedDict[int, int] = OrderedDict()
    for paragraph in doc.paragraphs:
        if paragraph._p is p[124]._p:
            break
        for match in citation_re.finditer(paragraph.text):
            for old_id in expand_citation_range(match.group(1)):
                if old_id:
                    order.setdefault(old_id, len(order) + 1)

    missing_refs = sorted(set(REFERENCES) - set(order))
    unknown_refs = sorted(set(order) - set(REFERENCES))
    assert not missing_refs and not unknown_refs, (
        f"Citation mismatch: uncited={missing_refs}, unknown={unknown_refs}"
    )

    def renumber(match: re.Match[str]) -> str:
        old_ids = expand_citation_range(match.group(1))
        if 0 in old_ids:
            return match.group(0)
        seq = sorted(order[num] for num in old_ids)
        if len(seq) >= 3 and seq == list(range(seq[0], seq[-1] + 1)):
            return f"[{seq[0]}–{seq[-1]}]"
        return "[" + ",".join(map(str, seq)) + "]"

    for paragraph in doc.paragraphs:
        if paragraph._p is p[124]._p:
            break
        for run in paragraph.runs:
            new_text = citation_re.sub(renumber, run.text)
            if new_text != run.text:
                run.text = new_text

    # --- Scientific Reports / Nature-style References ---
    last = p[150]._p
    for old_id, new_num in order.items():
        byline, article, journal, volume, pages, year, doi = REFERENCES[old_id]
        entry = doc.add_paragraph()
        entry.paragraph_format.space_after = Pt(0)
        entry.paragraph_format.keep_together = True
        entry.paragraph_format.left_indent = Inches(0.30)
        entry.paragraph_format.first_line_indent = Inches(-0.30)
        entry.add_run(f"{new_num}.  {byline} {article}. ")
        entry.add_run(journal).italic = True
        entry.add_run(" ")
        entry.add_run(f"{volume},").bold = True
        entry.add_run(f" {pages} ({year}). ")
        doi_url = f"https://doi.org/{doi}"
        add_hyperlink(entry, doi_url, doi_url)
        last.addnext(entry._p)
        last = entry._p

    for paragraph in p[125:151]:
        remove_paragraph(paragraph)

    # --- Back matter after References ---
    ack_heading = doc.add_paragraph("Acknowledgements", style="Heading 1")
    ack_paragraph = doc.add_paragraph(
        "Figures 1 and 2 were created programmatically by the authors in "
        "Matplotlib as original vector schematics."
    )
    funding_heading = doc.add_paragraph("Funding", style="Heading 1")
    funding_paragraph = doc.add_paragraph(
        "This research received no specific external funding. Laurent "
        "Schwartz is supported by the NAOS Foundation (France)."
    )
    for paragraph in (
        ack_heading,
        ack_paragraph,
        funding_heading,
        funding_paragraph,
        p[120],
        p[121],
        p[118],
        ci_heading,
        p[119],
    ):
        last.addnext(paragraph._p)
        last = paragraph._p

    # --- Layout hygiene: left-aligned body, clean table, pagination ---
    normal_format = doc.styles["Normal"].paragraph_format
    normal_format.line_spacing = 1.18
    normal_format.space_after = Pt(7)
    for paragraph in doc.paragraphs:
        if paragraph.alignment == WD_ALIGN_PARAGRAPH.JUSTIFY:
            paragraph.alignment = WD_ALIGN_PARAGRAPH.LEFT

    p[90].paragraph_format.keep_with_next = True
    for shade in doc.tables[0]._tbl.xpath(".//w:shd"):
        shade.getparent().remove(shade)
    table = doc.tables[0]
    for row_number, row in enumerate(table.rows):
        tr_pr = row._tr.get_or_add_trPr()
        if not tr_pr.xpath("./w:cantSplit"):
            tr_pr.append(OxmlElement("w:cantSplit"))
        if row_number == 0 and not tr_pr.xpath("./w:tblHeader"):
            tr_pr.append(OxmlElement("w:tblHeader"))
        for cell in row.cells:
            for paragraph in cell.paragraphs:
                paragraph.paragraph_format.space_after = Pt(2)
                paragraph.paragraph_format.line_spacing = 1.08
                paragraph.paragraph_format.keep_with_next = (
                    row_number < len(table.rows) - 1
                )

    for index in (16, 23, 30, 42, 64, 70):
        p[index].paragraph_format.line_spacing = 1.12
        p[index].paragraph_format.space_after = Pt(8)
        p[index].paragraph_format.keep_together = True

    doc.core_properties.title = TITLE
    doc.core_properties.subject = "Scientific Reports original Article"
    doc.core_properties.keywords = KEYWORDS
    doc.core_properties.comments = ""

    output = PACKAGE / "02_Manuscript_Scientific_Reports.docx"
    doc.save(output)

    # --- Compute & enforce Scientific Reports manuscript limits ---
    stats = compute_manuscript_stats(output)
    assert stats["abstract_words"] <= 200, stats
    assert stats["main_text_words"] <= 4500, stats
    assert stats["max_legend_words"] <= 350, stats
    assert stats["docx_bytes"] <= 3_000_000, stats
    assert stats["embedded_images"] == 6, stats
    return output, stats


def compute_manuscript_stats(docx_path: Path) -> dict[str, int]:
    doc = Document(docx_path)
    section = ""
    abstract_words = 0
    main_words = 0
    methods_words = 0
    legend_counts: list[int] = []
    for para in doc.paragraphs:
        text = para.text.strip()
        if not text:
            continue
        if para.style.name == "Heading 1":
            section = text
            continue
        if text.startswith("Figure ") and re.match(r"^Figure [1-6]\.", text):
            legend_counts.append(len(text.split()))
            continue
        if section == "Abstract":
            if not text.startswith("Keywords:"):
                abstract_words += len(text.split())
        elif section in ("Introduction", "Results", "Discussion"):
            main_words += len(text.split())
        elif section == "Methods":
            if not text.startswith("Table 1."):
                methods_words += len(text.split())
    with ZipFile(docx_path) as zf:
        embedded_images = sum(
            1 for name in zf.namelist() if name.startswith("word/media/")
        )
    return {
        "abstract_words": abstract_words,
        "main_text_words": main_words,
        "methods_words": methods_words,
        "max_legend_words": max(legend_counts) if legend_counts else 0,
        "legend_count": len(legend_counts),
        "reference_count": len(REFERENCES),
        "docx_bytes": docx_path.stat().st_size,
        "embedded_images": embedded_images,
    }


def build_cover_letter_docx() -> Path:
    cover = Document(PLOS_TEMPLATE / "01_Cover_Letter_PLOS_CompBio.docx")
    q = cover.paragraphs
    replace_text(q[0], SUBMISSION_DATE)
    replace_text(
        q[1],
        "Dr. Giulia Bertolin and Dr. Arianne Theiss, Guest Editors, "
        "Mitochondrial Quality Control Collection\n"
        "Editors of Scientific Reports",
    )
    replace_text(
        q[2],
        f"Submission to Scientific Reports (Mitochondrial Quality Control Collection): {TITLE}",
    )
    replace_text(q[3], "Dear Guest Editors and Editors of Scientific Reports,")
    replace_text(
        q[4],
        f'We submit "{TITLE}" for consideration as an original Article in '
        "Scientific Reports and request inclusion in the Mitochondrial "
        "Quality Control Collection.",
    )
    replace_text(
        q[5],
        "Our computational study asks whether a minimal two-threshold "
        "feedback rule acting on mitochondrial protonmotive force can make "
        "energetic trajectories depend on prior stress history even when "
        "initial membrane potential, pH gradient, and external inputs are "
        "matched. In matched-state simulations, protonmotive force diverged "
        "by up to 34.0 mV before decaying transiently (half-life ~1.5 cycles) "
        "onto a unique forced attractor. Across perturbation regimes, the "
        "model distinguished period-1 duty-cycle compensation under elevated "
        "proton leak or ATP demand, period-2 (1:2 subharmonic) locking under "
        "moderate ETC-source restriction (60% source, 68.0% duty), and loss "
        "of upper-threshold reachability under severe source loss. Under "
        "blind broad-start optimization without ground-truth initialization, "
        "the relay outperformed refitted memoryless and single-threshold "
        "alternatives on held-out synthetic protocols, achieved 10/10 "
        "noise-floor parameter recovery, and passed symmetric 3×3 "
        "cross-recovery and unknown-initial-state checks.",
    )
    replace_text(
        q[6],
        "This framework aligns directly with the Mitochondrial Quality "
        "Control Collection's focus on stress sensing, recovery, and the "
        "challenge highlighted by Desmaison and Bertolin (Commun. Biol. 9, "
        "1248, 2026) of distinguishing transient stress-induced bioenergetic "
        "states from temporally persistent mitochondrial subclasses. We "
        "explicitly scope our findings as computational sufficiency and "
        "define a falsifiable live-cell test pairing calibrated membrane "
        "potential, compartment-specific pH, phase tracking, and structural "
        "imaging. All code, synthetic data, automated tests, and publication "
        "figures are provided for full reproduction.",
    )
    replace_text(
        q[7],
        "This manuscript reports original computational research and is not "
        "under consideration elsewhere. All three authors have approved the "
        "manuscript and agreed to its submission, and all declare no "
        "competing interests. We have no excluded reviewers and are prepared "
        "to enter suggested reviewers with expertise in quantitative "
        "mitochondrial bioenergetics and hybrid systems modeling in the "
        "submission portal.",
    )
    replace_text(
        q[8],
        "Prior to submission, the corresponding author contacted Dr. Giulia "
        "Bertolin regarding the potential scope fit of this manuscript within "
        "the Mitochondrial Quality Control Collection and received a reply.",
    )
    for paragraph in q[9:11]:
        remove_paragraph(paragraph)
    replace_text(q[11], "Thank you for considering our manuscript.\n\nSincerely,")
    replace_text(
        q[12],
        "Jorgelindo da Veiga Moreira\n"
        "Corresponding author\n"
        "Research Laboratory in Applied Metabolic Engineering\n"
        "Department of Chemical Engineering, Polytechnique Montréal\n"
        "Montréal, Québec, Canada",
    )
    replace_text(q[13], EMAIL)

    for paragraph in cover.paragraphs:
        if paragraph.alignment == WD_ALIGN_PARAGRAPH.JUSTIFY:
            paragraph.alignment = WD_ALIGN_PARAGRAPH.LEFT

    cover.core_properties.title = f"Cover letter for {TITLE}"
    cover.core_properties.subject = (
        "Scientific Reports — Mitochondrial Quality Control Collection"
    )
    cover.core_properties.comments = ""
    output = PACKAGE / "01_Cover_Letter_Scientific_Reports.docx"
    cover.save(output)
    return output


def collect_live_supplementary_files() -> dict[str, bytes]:
    """Collect active, PLOS-free repository files for Supplementary_Code_and_Data.zip."""
    selected: list[Path] = []
    root_files = (
        "README.md",
        "LICENSE",
        "pyproject.toml",
        "requirements.txt",
        "requirements-lock.txt",
        "manuscript/build_scientific_reports.py",
        "manuscript/requirements.txt",
    )
    for rel in root_files:
        path = ROOT / rel
        assert path.is_file(), f"Missing required root file: {rel}"
        selected.append(path)

    selected.extend(sorted((ROOT / "src").glob("*.py")))
    selected.extend(sorted((ROOT / "analysis").glob("*.py")))

    selected.extend(sorted((ROOT / "figures").glob("*.py")))
    for num in range(1, 7):
        selected.append(SREP_FIGURES / f"Fig{num}.png")
        selected.append(SREP_FIGURES / f"Fig{num}.tiff")
    for ref_name in (
        "Fig1_reference.png",
        "Fig1_reference_minimal.png",
        "Fig2_reference.png",
        "Fig2_reference_minimal.png",
    ):
        ref_path = ROOT / "figures" / "reference" / ref_name
        if ref_path.is_file():
            selected.append(ref_path)

    excluded_tests = {
        "test_frontmatter_contract.py",
        "test_word_layout_contract.py",
        "test_figure2_contract.py",
        "test_primary_fast_model_figures.py",
    }
    selected.extend(
        sorted(
            path
            for path in (ROOT / "tests").glob("test_*.py")
            if path.name not in excluded_tests
        )
    )
    selected.extend(
        sorted(
            path
            for path in (ROOT / "artifacts").iterdir()
            if path.is_file() and path.suffix in {".json", ".csv"}
        )
    )

    entries: dict[str, bytes] = {}
    for path in selected:
        rel = path.relative_to(ROOT).as_posix()
        assert "plos" not in rel.lower(), f"PLOS path leaked into ZIP: {rel}"
        entries[rel] = path.read_bytes()
    return entries


def build_supplementary_zip() -> tuple[Path, int, int]:
    entries = collect_live_supplementary_files()

    archive_readme = (
        "Supplementary Code and Data\n"
        "===========================\n\n"
        f"Title: {TITLE}\n"
        f"Authors: {AUTHORS}\n"
        "Journal: Scientific Reports (Mitochondrial Quality Control Collection)\n"
        f"Repository: {REPO_URL}\n\n"
        "Overview\n"
        "--------\n"
        "This archive contains the complete active computational codebase, "
        "deterministic analysis scripts, figure generators, 300-DPI publication "
        "figures, machine-readable JSON/CSV artifacts, hash manifest "
        "(artifacts/model_manifest.json), environment specifications, and "
        "automated verification tests underlying the Scientific Reports "
        "manuscript.\n\n"
        "Start with README.md for the mathematical equations, verified software "
        "environment (Python 3.14.10, NumPy 2.4.3, SciPy 1.17.1, Matplotlib "
        "3.10.7, Pillow 11.3.0, python-docx 1.2.0, pytest 9.0.2), and full "
        "reproduction commands.\n\n"
        "Contents\n"
        "--------\n"
        "- src/: Active two-state hybrid electrochemical model "
        "(electrochemical_hysteresis.py), event-resolved DOP853 slow-state "
        "extension (energetic_state_reversal.py), and experimental observation "
        "contract (experimental_observation.py).\n"
        "- analysis/: Event-resolved hybrid numerics, 32-cycle perturbation "
        "periodicity/quadrature scenarios, 7D Latin-hypercube boundedness and "
        "closure screen, biological forcing scenarios, threshold-width scan, "
        "blind two-stage model discrimination, 10-replicate parameter recovery, "
        "3x3 cross-recovery, unknown-q(0) scoring, slow-state reversal, and "
        "hash manifest builder.\n"
        "- figures/: Pure-Matplotlib figure generators and final 300-DPI RGB "
        "LZW TIFF and PNG assets (figures/scientific_reports/Fig1..6).\n"
        "- artifacts/: All machine-readable JSON/CSV summaries, figure source "
        "data tables, and artifacts/model_manifest.json.\n"
        "- tests/: Automated pytest suite verifying model invariants, "
        "numerical convergence, blind recovery, and manifest hashes.\n"
        "- manuscript/: Reproducible Scientific Reports submission builder "
        "(manuscript/build_scientific_reports.py) and manuscript requirements.\n"
        "- MANIFEST_SHA256.txt: File-level SHA-256 checksums for every file "
        "in this archive.\n"
    )
    entries["SUPPLEMENTARY_README.txt"] = archive_readme.encode("utf-8")

    # Verify zero legacy PLOS strings in key documentation and manifest files
    forbidden = (
        "PLOS Computational Biology",
        "Mitochondrial energetic hysteresis as a candidate organizing principle",
    )
    for key in (
        "SUPPLEMENTARY_README.txt",
        "README.md",
        "artifacts/model_manifest.json",
    ):
        text = entries[key].decode("utf-8")
        for needle in forbidden:
            assert needle not in text, f"Forbidden PLOS string '{needle}' found in {key}"

    manifest_lines = [
        f"{sha256(entries[name]).hexdigest()}  {name}" for name in sorted(entries)
    ]
    manifest_bytes = ("\n".join(manifest_lines) + "\n").encode("utf-8")

    output = PACKAGE / ARCHIVE_NAME
    with ZipFile(output, "w", ZIP_DEFLATED, compresslevel=9) as target:
        target.writestr("SUPPLEMENTARY_README.txt", entries["SUPPLEMENTARY_README.txt"])
        target.writestr("MANIFEST_SHA256.txt", manifest_bytes)
        for name in sorted(entries):
            if name != "SUPPLEMENTARY_README.txt":
                target.writestr(name, entries[name])

    zip_bytes = output.stat().st_size
    assert zip_bytes <= 50_000_000, f"ZIP exceeds 50 MB limit: {zip_bytes}"
    return output, len(entries) + 1, zip_bytes


def export_individual_tiffs() -> list[Path]:
    figures_dir = PACKAGE / "Figures_individuelles"
    figures_dir.mkdir(exist_ok=True)
    outputs: list[Path] = []
    for num in range(1, 7):
        src = SREP_FIGURES / f"Fig{num}.tiff"
        dst = figures_dir / f"Fig{num}.tiff"
        assert src.is_file(), f"Missing publication TIFF: {src}"
        copyfile(src, dst)
        outputs.append(dst)
    return outputs


def write_submission_guide(
    stats: dict[str, int], zip_file_count: int, zip_bytes: int
) -> Path:
    docx_mb = stats["docx_bytes"] / 1_000_000
    zip_mb = zip_bytes / 1_000_000
    companion = f"""# Soumission à Scientific Reports

Article original pour la collection [Mitochondrial Quality Control](https://www.nature.com/collections/edejehaceh), ouverte jusqu’au **31 mars 2027** (éditeurs invités : Dr. Giulia Bertolin et Dr. Arianne Theiss).

## Fichiers à déposer

| Fichier | Type dans le portail | Taille / contenu |
| --- | --- | --- |
| `01_Cover_Letter_Scientific_Reports.docx` | Cover letter | Lettre adressée aux éditeurs de la collection et de *Scientific Reports* |
| `02_Manuscript_Scientific_Reports.docx` | Manuscript File | {docx_mb:.2f} Mo (≤ 3 Mo) — texte ({stats['main_text_words']} mots), {stats['reference_count']} références, 6 figures intégrées et Tableau 1 éditable |
| `{ARCHIVE_NAME}` | Supplementary Information | {zip_mb:.2f} Mo (≤ 50 Mo) — {zip_file_count} fichiers (code actif, artefacts, tests, figures 300 DPI, `MANIFEST_SHA256.txt`) |

Les fichiers TIFF haute résolution (`Figures_individuelles/Fig1.tiff` à `Fig6.tiff`, 300 DPI, RGB, compression LZW, largeur ≤ 180 mm) sont prêts si le portail demande des figures séparées ou lors de la révision. Pour ce dépôt initial avec figures intégrées, déposer le seul DOCX du manuscrit pour le texte et les figures. Ce guide et `SHA256SUMS.txt` sont des documents internes à ne pas déposer.

Sélectionner **Article** puis **Mitochondrial Quality Control** dans le menu des collections. Saisir les métadonnées ci-dessous à l’identique. Consulter les [consignes de la revue](https://www.nature.com/srep/author-instructions/submission-guidelines) et la [checklist de soumission initiale](https://www.nature.com/documents/srep-checklist-for-initial-submissions.pdf).

## Déclarations confirmées et vérifications au dépôt

- Accord des trois auteurs confirmé, absence d’intérêts concurrents pour chaque auteur et absence de soumission simultanée.
- Échange de présoumission avec Dr. Giulia Bertolin déclaré factuellement dans la lettre de couverture.
- Aucune exclusion d’évaluateur ; saisir les suggestions d’évaluateurs dans le portail si souhaité.
- Code source public vérifié : `{REPO_URL}`.
- Toutes les figures (Fig. 1 à Fig. 6) sont générées de façon déterministe par les scripts Matplotlib des auteurs (créditées dans *Acknowledgements*).
- Vérifier `SHA256SUMS.txt` avant téléversement (toutes les empreintes correspondent aux fichiers générés).

## Métadonnées à copier

**Titre**  
{TITLE}

**Auteurs**  
Jorgelindo da Veiga Moreira (1, correspondant), Laurent Schwartz (2), Mario Jolicoeur (1).

1. Research Laboratory in Applied Metabolic Engineering, Department of Chemical Engineering, Polytechnique Montréal, Montréal, Québec, Canada.
2. Assistance Publique–Hôpitaux de Paris, Avenue Victoria, Paris, France.

**Correspondance**  
{EMAIL}

**Funding**  
This research received no specific external funding. Laurent Schwartz is supported by the NAOS Foundation (France).

**Competing interests**  
Jorgelindo da Veiga Moreira, Laurent Schwartz and Mario Jolicoeur declare no competing interests.

**Abstract** ({stats['abstract_words']} mots)  
{ABSTRACT}

**Keywords**  
{KEYWORDS}

## Résumé de la version finale reproductible

- Manuscrit généré intégralement par `python manuscript/build_scientific_reports.py` à partir des artefacts actifs de la Phase 2 et des six figures redessinées (`figures/scientific_reports/Fig1..6`).
- Perturbations sur 32 cycles avec détection automatique de période et intégration trapézoïdale : `etc_source_0.6x` rapporté rigoureusement comme orbite sous-harmonique de période 2 (`k = 2`, 1,0 commutation/cycle, rapport cyclique 68,0 %, `Δp` moyen 176,28 mV, bilan de flux `< 1e-4`).
- Criblage Latin-hypercube 7D (`scipy.stats.qmc.LatinHypercube`, 128 tirages, 20 cycles) : 128/128 bornés, 69/128 (53,9 %) période-1 à deux commutations, 59/128 (46,1 %) sous-harmoniques ou non verrouillés ; perte du verrouillage période-1 dès `b0 = 0,075` documentée explicitement.
- Discrimination et récupération de paramètres à l’aveugle sans initialisation oracle (`oracle_starts_used = False`) : 10/10 réplicats au plancher de bruit (`wMSR` 0,826–1,097, médiane 0,891), matrice de confusion 3×3 (`3/3` victoires diagonales, 0 faux positif), et évaluation `q(0)` inconnu par marginalisation et sélection sur le cycle 0.
- Extension lente intégrée par `DOP853` avec détection exacte d’événements (`max guard residual 1,11e-16 V`) et équation (8) alignée exactement sur le code (`τ_z dz/dt = 4 z(1−z)(z−θ) + u_res(t)(1−z) − u_rec(t) z`).
- Bibliographie vérifiée de {stats['reference_count']} références au format *Scientific Reports* (abréviations avec points, volume et virgule en gras, DOI complets), intégrant notamment Desmaison & Bertolin (*Commun. Biol.* **9,** 1248, 2026).
"""
    output = PACKAGE / "LIRE_AVANT_SOUMISSION.md"
    output.write_text(companion, encoding="utf-8", newline="\n")
    return output


def write_package_checksums() -> Path:
    checksums = [
        f"{sha256(path.read_bytes()).hexdigest()}  "
        f"{path.relative_to(PACKAGE).as_posix()}"
        for path in sorted(PACKAGE.rglob("*"))
        if path.is_file()
        and path.name != "SHA256SUMS.txt"
        and not path.name.startswith("~$")
    ]
    output = PACKAGE / "SHA256SUMS.txt"
    output.write_text("\n".join(checksums) + "\n", encoding="utf-8", newline="\n")
    return output


def main() -> None:
    PACKAGE.mkdir(parents=True, exist_ok=True)
    export_individual_tiffs()
    manuscript_path, stats = build_manuscript_docx()
    build_cover_letter_docx()
    _, zip_file_count, zip_bytes = build_supplementary_zip()
    write_submission_guide(stats, zip_file_count, zip_bytes)
    checksums_path = write_package_checksums()
    summary = {
        "manuscript": manuscript_path.name,
        **stats,
        "zip_file_count": zip_file_count,
        "zip_bytes": zip_bytes,
        "checksums_entries": len(checksums_path.read_text(encoding="utf-8").splitlines()),
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
