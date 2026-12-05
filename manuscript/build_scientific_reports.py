from collections import OrderedDict
from copy import deepcopy
from hashlib import sha256
from pathlib import Path
from shutil import copyfile
from zipfile import ZIP_DEFLATED, ZipFile
import re

from docx import Document
from docx.enum.text import WD_COLOR_INDEX
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

root = Path(__file__).resolve().parents[1]
plos = root / "manuscript" / "submission_package"
package = root / "manuscript" / "submission_package_scientific_reports"
package.mkdir(exist_ok=True)
title = "A two-threshold model of mitochondrial energetic hysteresis under cell-cycle forcing"
authors = "Jorgelindo da Veiga Moreira, Laurent Schwartz and Mario Jolicoeur"
email = "Jorgelindo.daveiga@polymtl.ca"
code_url = "https://github.com/Jorgelindo238/mitohysteresis/tree/51a78b50cb3fd279be38eb5d2cecd89da92aa33b"
archive_name = "Supplementary_Code_and_Data.zip"
abstract = (
    "Mitochondrial quality control depends on how mitochondria respond to energetic stress. "
    "We asked whether a simple feedback rule could make the response depend on prior energetic conditions. "
    "Our model tracked the inner-membrane potential and pH gradient, which together determine the protonmotive force. "
    "Separate activation and deactivation thresholds regulated the modeled proton-pumping drive. "
    "Under an illustrative cell-cycle schedule, the model generated a locally stable recurring response. "
    "Simulations starting from identical energetic conditions but different prior controller states diverged by up to 34.0 mV in protonmotive force. "
    "The modeled pump stayed engaged longer when proton return increased moderately, whereas severe source loss prevented recovery to the upper threshold. "
    "Switch timing depended on the imposed schedule. "
    "On held-out synthetic protocols, the two-threshold controller predicted both energetic trajectories better than fitted memoryless and single-threshold alternatives. "
    "The model predicts that cells exposed to different perturbation histories could follow distinct energetic trajectories after their initial conditions have been matched. "
    "Whether mitochondria use this feedback mechanism remains an experimental question."
)
keywords = "Mitochondrial bioenergetics; protonmotive force; membrane potential; hysteresis; cell cycle; mitochondrial quality control"
doc = Document(plos / "02_Manuscript_PLOS_CompBio.docx")
p = doc.paragraphs

def replace(paragraph, value):
    if len(paragraph.runs) == 1:
        paragraph.runs[0].text = value
    else:
        paragraph.clear()
        paragraph.add_run(value)

def append(paragraph, value):
    paragraph.add_run(" " + value)

def remove(paragraph):
    paragraph._p.getparent().remove(paragraph._p)

def first_title_style(document):
    style = document.styles["Title"]
    style.font.color.rgb = RGBColor(0, 0, 0)
    border = style.element.find(".//" + qn("w:pBdr"))
    if border is not None:
        border.getparent().remove(border)

def link(paragraph, url, label):
    from docx.opc.constants import RELATIONSHIP_TYPE as RT
    hyperlink = OxmlElement("w:hyperlink")
    hyperlink.set(qn("r:id"), paragraph.part.relate_to(url, RT.HYPERLINK, is_external=True))
    run = OxmlElement("w:r")
    text = OxmlElement("w:t")
    text.text = label
    run.append(text)
    hyperlink.append(run)
    paragraph._p.append(hyperlink)

replace(p[0], title)
first_title_style(doc)
remove(p[1])
p[2].clear()
for name, marker, separator in [
    ("Jorgelindo da Veiga Moreira", "1,*", ", "),
    ("Laurent Schwartz", "2", ", "),
    ("Mario Jolicoeur", "1", ""),
]:
    p[2].add_run(name)
    p[2].add_run(marker).font.superscript = True
    p[2].add_run(separator)
replace(p[5], "*Correspondence to Jorgelindo da Veiga Moreira (")
link(p[5], "mailto:" + email, email)
p[5].add_run(").")
replace(p[8], abstract)
p[9].insert_paragraph_before("Keywords: " + keywords)
remove(p[9])
remove(p[10])
replace(p[87], "Methods")
replace(p[59], "Held-out synthetic protocols favored the generating relay over two fitted alternatives")

append(p[14], "Figure 1 illustrates the phase-associated morphology used to contextualize the nominal schedule.")
p[18].insert_paragraph_before(
    "Time-dependent responses to depolarization are relevant to mitochondrial quality control. "
    "In live cells subjected to repeated protonophore pulses, PINK1 responded transiently to partial depolarization and Parkin could accumulate across successive insults [27]. "
    "These downstream responses motivate a separate question at the level of bioenergetic regulation: can prior stress alter subsequent protonmotive-force dynamics after the energetic state and external inputs have been matched?"
)
replace(p[24], p[24].text.replace(
    "We tested whether", "Using the model in Fig. 2, we tested whether", 1
))
replace(p[72], "A two-threshold relay is sufficient to produce energetic history dependence and a locally stable recurring response in the modeled inner membrane. The predicted separation after matched initial conditions gives a measurable criterion for testing the mechanism.")
replace(p[73], "Prior experiments linked G1 progression to increased mitochondrial oxidative capacity [9] and used single-cell measurements and a circuit model to infer reduced ATP synthesis during early mitosis [10]. The proposed relay adds a specific prediction for paired measurements of ΔΨm and ΔpH under phase-matched perturbation protocols.")
replace(p[74], "Phase delay alone is insufficient evidence of hysteresis. An experimental test must resolve Δp trajectories in both directions to estimate separate activation and deactivation thresholds.")
replace(p[76], "The normalized response times τΨ and τH aggregate unresolved buffering, counter-ion movement, transport and reporter averaging. The weighted balance checks internal bookkeeping. Source and return allocation remain closure assumptions, and the linear leak law is a local approximation to potentially non-ohmic conductance [19]. Detailed oxidative-phosphorylation models are appropriate when mass, charge, substrate, redox or thermodynamic constraints are central [15].")
replace(p[77], "The return-map and saltation calculations agree on local asymptotic stability for the nominal transverse itinerary. The prescribed periodic input removes the autonomous time-shift direction from the map. Unresolved roots and dependence on scan direction and initial relay state in the 17-point scan leave bifurcation type, branch topology and basins undetermined [16].")
replace(p[78], "A near-nominal mean Δp can conceal changes in source, ATP-linked return and leak because the relay stays engaged longer. Under severe source reduction, sustained engagement and a negative upper-threshold margin classify a failure to reach the modeled recovery threshold.")
replace(p[79], "Coefficient recovery required the complete relay itinerary, known forcing and fixed structural constants. Even with simulated observations, weak conditioning limited recovery of gL and kc [17,18]. Reporter errors, heterogeneity and uncertain inputs could further compromise inference. The sensitivity to electrical allocation, reversal PMF and the basal source motivates comparing models with different structural assumptions.")
replace(p[80], "The held-out ranking is conditional on relay-generated data, two calibration transients, fixed structural constants, bounded local optimization and independent Gaussian errors. The best finite-relaxation fit approached a no-load, no-phase-gain boundary, and the sigmoid selected a steep boundary-adjacent slope. Experimental comparisons would need to estimate or marginalize the initial relay state. Event discrepancies provide a separate mechanistic check alongside the likelihood ranking.")
replace(p[82], "Cell-cycle measurements differ across experimental systems [4–10]. In simulations, phase permutation reversed event order and constant forcing produced a period unlocked from the cell-cycle coordinate. Comparisons with data therefore require phase-aligned inputs that are estimated independently and held fixed across controller families.")

p[83].insert_paragraph_before(
    "Mitochondrial structure provides a complementary readout of state changes. In the human placenta, Acharya and colleagues used electron tomography and proteomics to identify differences in network morphology, crista architecture and respiratory-protein composition between progenitor and differentiated trophoblasts [28]. "
    "Those observations concern differentiation across cell types. The present simulations address energetic trajectories within a prescribed cell-cycle scenario. "
    "Morphology and crista architecture lie outside the model, so the placental data do not constrain the relay thresholds or its slow extension."
)
replace(p[84],
    "A direct experimental test would track cell lineages through distinct perturbation histories and compare recovery at matched final exposure, phase, ΔΨm and ΔpH. "
    "A live-cell phase reporter such as PIP-FUCCI could help assign cell-cycle phase [26]. Tracking mitochondrial mass, viability and cell loss would help distinguish within-lineage history dependence from changes in population composition. "
    "Live crista imaging at low illumination, as demonstrated with DeepCristae [29], could provide a separate structural readout alongside calibrated energetic reporters. "
    "Each candidate controller should refit the shared plant parameters before predicting ΔΨm and ΔpH under held-out protocols. Corrected OCR and the order of directed crossings could provide independent mechanistic checks. "
    "The specified relay would lose support if calibrated trajectories converged at matched conditions and sufficiently informative protocols yielded no separation between activation and deactivation thresholds."
)
remove(p[85])
replace(p[86],
    "The simulations show that separate switching thresholds can produce history-dependent protonmotive force in a model that resolves membrane potential and the pH gradient. "
    "The prediction can be tested by measuring both quantities after different stress histories under matched conditions. "
    "The current analyses establish local stability for the nominal itinerary and discrimination under the tested synthetic design. Global stability, structural identifiability under partial observation and biological robustness remain open."
)

replace(p[101], 'Thus, for pon<Δp<poff, the same continuous state admits either command according to the preceding trajectory. The nominal schedule divided a normalized cycle into G1, G1/S, S/G2, and M intervals [0,0.25), [0.25,0.40), [0.40,0.80), and [0.80,1]. Within each interval, sc and Dc were linearly interpolated between declared endpoints. These inputs are synthetic forcing scenarios, not universal measurements of cell-cycle phases.')
replace(p[102], 'DOP853 integration treated forcing boundaries exactly and localized relay crossings by root finding. Default tolerances were rtol=10⁻¹⁰ and atol=10⁻¹², with a maximum internal step of 1/64 cycle. Periodic-point calculations and Fig. 3 used rtol=10⁻¹¹, atol=10⁻¹³, and a maximum step of 1/128 cycle. Output sampling was independent of internal integration. Fig. 3 sampled one cycle from the refined periodic point at 4,000 intervals. Each matched-state Fig. 5B trajectory used one cycle at 2,000 intervals. Source loss, leak increase, and ATP-return changes were imposed independently over 16 cycles at 1,200 intervals per cycle, with the final complete cycle summarized. The 128-draw boundedness screen used seven cycles at 900 intervals per cycle and uniform sampling over the prespecified parameter ranges.')

replace(p[44], 'The effect of initial relay state was isolated while holding the initial electrochemical state and forcing fixed (Fig. 5A,B). Two simulations began inside the hysteresis band with identical ΔΨm=135 mV, ΔpH=0.6095, phase, inputs, and parameters, but with the two admissible relay histories q(0)=0 and q(0)=1. The maximum sampled Δp separation was 34.0 mV at cycle phase 0.8625, after each trajectory had undergone one relay switch. This matched-state calculation demonstrates history dependence generated by the initial relay state.')
p[64].runs[1].text = p[64].runs[1].text.replace('develop a 34.0-mV maximum Δp separation before threshold crossings reset the command.', 'reach a maximum sampled Δp separation of 34.0 mV at cycle phase 0.8625, after one relay switch in each trajectory.')

replace(p[107],
    "For synthetic parameter recovery, we generated ten independent realizations of noisy ΔΨm and ΔpH from the nominal relay under four protocols (baseline and pulses of leak, source capacity and ATP-linked load). "
    "Independent Gaussian noise had standard deviations of 2 mV and 0.02 pH units. Seven parameters were estimated by bounded least squares for each realization, starting near the generating values. "
    "In a separate controller comparison, the two-threshold relay was compared with a memoryless sigmoid and a single-threshold relaxing controller,"
)
replace(p[109],
    "using the same plant equations, solver tolerances and observation noise model across candidate families. We fitted the five shared plant parameters and each controller's own parameters to two one-cycle training transients (leak and source pulses), using five deterministic starts per family. "
    "Fits were conditioned on observed initial ΔΨm and ΔpH and, where applicable, the initial controller state. "
    "We scored predictions without refitting on two held-out protocols (a triangular source perturbation and a mixed perturbation sequence), using observation-level Gaussian negative log likelihood and normalized root-mean-square error. "
    "In a separate matched-history calculation, we initialized identical continuous states inside the hysteresis band with q(0)=0 or q(0)=1 and compared their trajectories."
)
replace(p[115], "The simulations and analyses were implemented in Python using NumPy, SciPy, pandas and Matplotlib. "
    "Pillow and python-docx were used in figure and document preparation, and pytest was used for tests. "
    "The Supplementary Code and Data archive contains the deterministic seeds and environment specifications. "
    "Artificial intelligence tools assisted manuscript editing and code review. The authors are responsible for the final text and analyses.")
replace(p[117], "The simulation outputs and numerical data underlying the results are included in the Supplementary Code and Data archive. "
    "It contains machine-readable analysis outputs and figure source data. The study used synthetic data generated by the model.")
code_heading = p[118].insert_paragraph_before("Code Availability", style="Heading 1")
cp = p[118].insert_paragraph_before("The model, analysis and figure-generation scripts, tests and environment specifications are included in the Supplementary Code and Data archive. The code is also available in the ")
link(cp, code_url, "versioned GitHub repository")
cp.add_run(".")
remove(p[122])
remove(p[123])
replace(p[118], "Additional Information")
ci_heading = p[119].insert_paragraph_before("Competing interests", style="Heading 2")
replace(p[119], "Jorgelindo da Veiga Moreira, Laurent Schwartz and Mario Jolicoeur declare no competing interests.")
remove(p[151])
remove(p[152])

# Keep the original figure artwork and native equations. Adjust caption labels and callouts.
for paragraph in doc.paragraphs:
    for run in paragraph.runs:
        original = run.text
        replacement = re.sub(r"\bFig ([1-6])", r"Fig. \1", original)
        if replacement != original:
            run.text = replacement
for index in (15, 22, 29, 41, 63, 69):
    p[index].paragraph_format.keep_with_next = True
p[90].paragraph_format.keep_with_next = True

# Reference numbers follow first citation. The numeric interval [0,1] is model notation.
citation = re.compile(r"\[(\d+(?:\s*[,–-]\s*\d+)*)\]")
def expand(content):
    result = []
    for part in content.split(","):
        bounds = re.split("[–-]", part)
        result.extend(range(int(bounds[0]), int(bounds[-1]) + 1))
    return result

references = {
    n: p[124+n].text.split(". ",1)[1] for n in range(1, 27)
}
references.update({
    27: "Bowling JL, Skolfield MC, Riley WA, et al. Temporal integration of mitochondrial stress signals by the PINK1:Parkin pathway. BMC Mol Cell Biol. 2019;20:33. doi:10.1186/s12860-019-0220-5.",
    28: "Acharya S, Hanssen E, Botha VB, et al. Electron tomography reveals mitochondrial network and cristae remodelling during cell differentiation in the human placenta. Nat Commun. 2026;17:8407. doi:10.1038/s41467-026-75408-8.",
    29: "Papereux S, Leconte L, Valades-Cruz CA, et al. DeepCristae, a CNN for the restoration of mitochondria cristae in live microscopy images. Commun Biol. 2025;8:320. doi:10.1038/s42003-025-07684-x.",
})
order = OrderedDict()
for paragraph in doc.paragraphs:
    if paragraph._p is p[124]._p:
        break
    for match in citation.finditer(paragraph.text):
        for old in expand(match[1]):
            if old:
                order.setdefault(old, len(order) + 1)
assert set(order) == set(references), (set(references) - set(order), order)
def renumber(match):
    old = expand(match[1])
    if 0 in old:
        return match[0]
    seq = sorted(order[num] for num in old)
    if len(seq) >= 3 and seq == list(range(seq[0], seq[-1]+1)):
        return f"[{seq[0]}–{seq[-1]}]"
    return "[" + ",".join(map(str,seq)) + "]"
for paragraph in doc.paragraphs:
    if paragraph._p is p[124]._p:
        break
    for run in paragraph.runs:
        new_text = citation.sub(renumber, run.text)
        if new_text != run.text:
            run.text = new_text

last = p[150]._p
for n, text in references.items():
    assert "doi:" in text
for old, new in order.items():
    ref = references[old]
    first_period = re.search(r"\. ", ref)
    author_text = ref[:first_period.start()]
    rest = ref[first_period.end():]
    details = re.fullmatch(r"(.+)\. ([^.]+)\. (\d{4});([^( :]+)(?:\([^)]+\))?:([^.]+)\. doi:([^.].+)\.", rest)
    assert details, ref
    article, journal, year, volume, pages, doi = details.groups()
    people = []
    et_al = author_text.endswith(", et al")
    author_text = author_text.removesuffix(", et al")
    for name in author_text.split(", "):
        match = re.fullmatch(r"(.+?) ([A-Z]{1,4})( Jr)?", name)
        assert match, name
        surname, initials, suffix = match.groups()
        people.append(f"{surname}, {' '.join(c + '.' for c in initials)}" + (" Jr" if suffix else ""))
    if et_al or len(people) > 5:
        byline = people[0] + " et al."
    else:
        byline = ", ".join(people[:-1]) + " & " + people[-1] if len(people) > 1 else people[0]
    entry = doc.add_paragraph()
    entry.paragraph_format.space_after = Pt(0)
    entry.paragraph_format.keep_together = True
    entry.paragraph_format.left_indent = Inches(0.30)
    entry.paragraph_format.first_line_indent = Inches(-0.30)
    entry.add_run(f"{new}.  {byline} {article}. ")
    entry.add_run(journal).italic = True
    entry.add_run(" ")
    entry.add_run(volume).bold = True
    entry.add_run(f", {pages} ({year}). ")
    link(entry, "https://doi.org/" + doi, "https://doi.org/" + doi)
    last.addnext(entry._p)
    last = entry._p
for paragraph in p[125:151]:
    remove(paragraph)

# Place author statements after the references. Keep data and code availability before them.
funding_heading = doc.add_paragraph("Funding", style="Heading 1")
funding_paragraph = doc.add_paragraph('This research received no specific external funding. Laurent Schwartz is supported by the NAOS Foundation (France).')
for paragraph in (funding_heading, funding_paragraph):
    last.addnext(paragraph._p)
    last = paragraph._p

for paragraph in (p[120], p[121], p[118], ci_heading, p[119]):
    last.addnext(paragraph._p)
    last = paragraph._p

normal_format = doc.styles["Normal"].paragraph_format
normal_format.line_spacing = 1.18
normal_format.space_after = Pt(7)
for shade in doc.tables[0]._tbl.xpath(".//w:shd"):
    shade.getparent().remove(shade)
table = doc.tables[0]
for row_number, row in enumerate(table.rows):
    row._tr.get_or_add_trPr().append(OxmlElement("w:cantSplit"))
    for cell in row.cells:
        for paragraph in cell.paragraphs:
            paragraph.paragraph_format.space_after = Pt(2)
            paragraph.paragraph_format.line_spacing = 1.08
            paragraph.paragraph_format.keep_with_next = row_number < len(table.rows) - 1

for index in (16, 23, 30, 42, 64, 70):
    p[index].paragraph_format.line_spacing = 1.12
    p[index].paragraph_format.space_after = Pt(8)
    p[index].paragraph_format.keep_together = True

doc.core_properties.title = title
doc.core_properties.subject = "Scientific Reports original Article"
doc.core_properties.keywords = keywords
doc.core_properties.comments = ""
doc.save(package / "02_Manuscript_Scientific_Reports.docx")

cover = Document(plos / "01_Cover_Letter_PLOS_CompBio.docx")
q = cover.paragraphs
replace(q[0], "9 November 2026")
replace(q[1], "Editors of Scientific Reports")
replace(q[2], "Submission to the Mitochondrial Quality Control collection")
replace(q[4], f'We submit “{title}” for consideration as an Article in Scientific Reports and request inclusion in the Mitochondrial Quality Control collection.')
replace(q[5], "Our study asks whether mitochondria could follow different energetic trajectories after distinct stress histories, even when their initial membrane potential, pH gradient and external conditions are matched. We used a two-threshold model of the inner membrane to derive a quantitative prediction. In matched-state simulations, protonmotive force diverged by up to 34.0 mV. The model also distinguished compensation through longer proton-pump engagement from failure to reach the recovery threshold under severe source restriction.")
replace(q[6], "The study addresses the collection’s interest in how mitochondria respond to stress and restore function. It defines an experiment that pairs calibrated membrane-potential and pH measurements with phase tracking to test for history-dependent energetic recovery. The model, synthetic data and analysis scripts are included for reproduction. Experimental confirmation of the proposed feedback rule remains open.")
replace(q[7], 'The manuscript reports original computational research and is not under consideration elsewhere. All three authors have approved the manuscript and agreed to its submission. The authors declare no competing interests.')
replace(q[8], 'The corresponding author contacted Dr Giulia Bertolin about the potential fit of this manuscript within the Mitochondrial Quality Control collection and received a reply before submission.')
for paragraph in q[9:11]:
    remove(paragraph)
replace(q[11], "Thank you for considering our manuscript.\n\nSincerely,")
replace(q[12], "Jorgelindo da Veiga Moreira\nCorresponding author\nResearch Laboratory in Applied Metabolic Engineering\nDepartment of Chemical Engineering, Polytechnique Montréal\nMontréal, Québec, Canada")
replace(q[13], email)
cover.core_properties.title = f"Cover letter for {title}"
cover.core_properties.subject = "Scientific Reports and the Mitochondrial Quality Control collection"
cover.core_properties.comments = ""
cover.save(package / "01_Cover_Letter_Scientific_Reports.docx")

# Keep the scientific payload byte-identical and update its submission-specific front matter.
with ZipFile(plos / "S1_Code_and_Data.zip") as src:
    old_manifest = src.read("S1_MANIFEST_SHA256.txt").decode("utf-8").splitlines()
    expected = {name: checksum for checksum, name in (line.split("  ",1) for line in old_manifest)}
    entries = {name: src.read(name) for name in src.namelist() if name != "S1_MANIFEST_SHA256.txt"}
    assert {name: sha256(data).hexdigest() for name, data in entries.items()} == expected
# Historical figure-contract tests require these exact prepared derivatives.
figure_test_assets = [
    "figures/electrochemical_replan/Fig2_minimal_electrochemical_control_proposal.png",
    "figures/fig02_control_architecture_revised.png",
    "manuscript/figures/fig02_control_architecture_revised.png",
]
figure_test_assets.extend(
    f"manuscript/plos_figures/Fig{number}.{extension}"
    for number in range(1, 7)
    for extension in ("png", "tif")
)
for name in figure_test_assets:
    assert name not in entries
    entries[name] = (root / name).read_bytes()

entries["analysis/run_electrochemical_validation.py"] = (root / "analysis/run_electrochemical_validation.py").read_bytes()
readme = entries.pop("S1_README.txt").decode("utf-8").split("\n", 3)[3]
readme = readme.replace("main-text Fig 6", "main-text Fig. 6").replace(
    "File-level SHA-256 hashes are recorded in S1_MANIFEST_SHA256.txt.",
    "File-level SHA-256 hashes are recorded in MANIFEST_SHA256.txt."
)
archive_readme = (
    f"Supplementary Code and Data\n\n{title}\n{authors}\n"
    f"Scientific Reports | Mitochondrial Quality Control\n\n{readme}\n"
    "The manuscript source in the manuscript/ directory is the historical computational release. "
    "The current Scientific Reports manuscript is the separate submission DOCX. "
    "The original computational files match the historical release byte for byte. Prepared figure derivatives are included at the paths expected by the original tests.\n"
)
entries["SUPPLEMENTARY_README.txt"] = archive_readme.encode("utf-8")
with ZipFile(package / archive_name, "w", ZIP_DEFLATED, compresslevel=9) as target:
    target.writestr("SUPPLEMENTARY_README.txt", entries["SUPPLEMENTARY_README.txt"])
    target.writestr("MANIFEST_SHA256.txt", "\n".join(
        f"{sha256(entries[name]).hexdigest()}  {name}" for name in sorted(entries)
    ) + "\n")
    for name, data in entries.items():
        if name != "SUPPLEMENTARY_README.txt":
            target.writestr(name, data)

figures = package / "Figures_individuelles"
figures.mkdir(exist_ok=True)
for n in range(1, 7):
    copyfile(plos / f"Fig{n}.tif", figures / f"Fig{n}.tiff")

companion = f"""# Soumission à Scientific Reports

Article original pour la collection [Mitochondrial Quality Control](https://www.nature.com/collections/edejehaceh), ouverte jusqu’au **28 décembre 2026** selon la page consultée le 4 novembre 2026.

## Fichiers à déposer

| Fichier | Type dans le portail |
| --- | --- |
| 01_Cover_Letter_Scientific_Reports.docx | Cover letter |
| 02_Manuscript_Scientific_Reports.docx | Manuscript File, avec les six figures et le tableau éditable |
| {archive_name} | Supplementary Information |

Les TIFF de Figures_individuelles sont disponibles si le portail demande des figures séparées. Pour ce dépôt initial avec figures intégrées, utiliser le seul DOCX du manuscrit pour le texte et les figures. Ce guide et les empreintes SHA-256 sont des documents internes.

Sélectionner **Article** puis **Mitochondrial Quality Control** dans le menu des collections. Saisir les métadonnées ci-dessous à l’identique. Consulter les [consignes de la revue](https://www.nature.com/srep/author-instructions/submission-guidelines) et la [checklist de soumission initiale](https://www.nature.com/documents/srep-checklist-for-initial-submissions.pdf).

## Déclarations confirmées et vérifications au dépôt

- Le 9 novembre 2026, l’auteur correspondant a confirmé le financement indiqué ci-dessous, l’accord des trois auteurs pour la soumission, l’absence d’intérêts concurrents pour chacun et l’absence de soumission simultanée.
- Un courriel de présoumission a été envoyé à Giulia Bertolin et une réponse a été reçue. La lettre déclare cet échange.
- Au moment du dépôt, vérifier la saisie des affiliations, de la correspondance et des contributions. Ajouter les suggestions ou exclusions d’évaluateurs si les auteurs en ont et signaler tout préprint ou manuscrit apparenté applicable.

## Métadonnées à copier

**Titre**  
{title}

**Auteurs**  
Jorgelindo da Veiga Moreira (1, correspondant), Laurent Schwartz (2), Mario Jolicoeur (1).

1. Research Laboratory in Applied Metabolic Engineering, Department of Chemical Engineering, Polytechnique Montréal, Montréal, Québec, Canada.
2. Assistance Publique–Hôpitaux de Paris, Avenue Victoria, Paris, France.

**Correspondance**  
{email}

**Funding**  
This research received no specific external funding. Laurent Schwartz is supported by the NAOS Foundation (France).

**Competing interests**  
The authors declare no competing interests.

**Abstract**  
{abstract}

**Keywords**  
{keywords}

## Adaptation scientifique

- Reprise du DOCX du dossier PLOS et de son archive de reproductibilité. Le titre, le résumé et la discussion mettent l’accent sur la récupération énergétique après perturbation. Les résultats, les équations et les fichiers de calcul sont conservés. L’archive inclut les fichiers de figures historiques requis par les tests. Les méthodes précisent les bornes de phase et les réglages propres à chaque analyse. Le maximum de séparation de la figure 5B est situé à 0,8625 cycle, après une commutation dans chaque trajectoire.
- Acharya et al. documentent le remodelage du réseau et des crêtes au cours de la différenciation des trophoblastes. La discussion s’en sert pour situer la morphologie comme dimension complémentaire. [Article de la collection](https://doi.org/10.1038/s41467-026-75408-8)
- Papereux et al. montrent comment l’imagerie à faible illumination peut suivre l’architecture des crêtes en cellule vivante. Le manuscrit propose ce type de mesure comme lecture structurale distincte des mesures énergétiques calibrées. [Article de la collection](https://doi.org/10.1038/s42003-025-07684-x)
- Bowling et al. décrivent l’intégration temporelle de dépolarisations répétées par la voie PINK1/Parkin. Cette étude motive la comparaison de trajectoires de récupération après des historiques de stress différents. [Article connexe](https://doi.org/10.1186/s12860-019-0220-5)
"""
(package / "LIRE_AVANT_SOUMISSION.md").write_text(companion, encoding="utf-8")
checksums = [
    f"{sha256(path.read_bytes()).hexdigest()}  {path.relative_to(package).as_posix()}"
    for path in sorted(package.rglob("*"))
    if path.is_file() and path.name != "SHA256SUMS.txt"
]
(package / "SHA256SUMS.txt").write_text("\n".join(checksums) + "\n", encoding="utf-8")
print(f"{len(abstract.split())} abstract words; {len(references)} references; {len(entries)} supplementary payload files.")






