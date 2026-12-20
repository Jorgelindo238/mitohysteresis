"""Build the code and review bundles from an explicit manuscript folder.

Usage: python review/package.py PATH_TO_FOLDER
Supply Manuscript.docx, Manuscript.pdf, Supplementary_Information.pdf, References.ris,
Figures and Supplementary_Code_and_Data.zip. Rebuild the model manifest first.
No editorial correspondence is included in the public archive.
"""
import hashlib
import json
from pathlib import Path
import io
import sys
from zipfile import ZipFile,ZIP_DEFLATED
from docx import Document
from check_package import check

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent

def bundle(target,files,manifest):
    digests=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in sorted(files.items()))
    with ZipFile(target,'w',ZIP_DEFLATED) as z:
        for k,v in sorted(files.items()):
            z.writestr(k,v)
        z.writestr(manifest,digests.encode())

def code_archive(folder):
    metadata=json.loads((ROOT/'artifacts/model_manifest.json').read_text(encoding='utf8'))
    files=set(metadata['source_sha256']) | set(metadata['artifact_sha256'])
    for pattern in ['artifacts/*.json','artifacts/*.csv','figures/reference/*.png',
                    'figures/scientific_reports/*.png','figures/scientific_reports/*.tiff',
                    'revision_srep/mitosis/Fig7_simulated.png','revision_srep/mitosis/Fig7_simulated.tiff']:
        files.update(p.relative_to(ROOT).as_posix() for p in ROOT.glob(pattern))
    files.update(['analysis/run_electrochemical_validation.py','tests/test_electrochemical_validation_artifact.py','tests/test_electrochemical_validation_integration.py'])
    data={k:(ROOT/k).read_bytes() for k in files}
    # Preserve the article-specific reproduction notes and vector figures.
    with ZipFile(folder/'Supplementary_Code_and_Data.zip') as original:
        guide=original.read('SUPPLEMENTARY_README.txt')
        marker=b'Main Table 1. Run'
        data['SUPPLEMENTARY_README.txt']=guide[guide.index(marker):] if marker in guide else guide
        for k in original.namelist():
            if k.startswith('revision_srep/') and k.endswith('.pdf'):
                data[k]=(ROOT/k).read_bytes()
    guide=data['SUPPLEMENTARY_README.txt'].decode('utf8')
    guide=guide.replace('Supplementary Notes S2 and S3','Respiratory and yeast comparisons').replace('Supplementary Note S4','the feedback-centre analysis').replace('Note S3','the yeast comparison').replace('Note S1','the yeast lineage calculation')
    marker='## Main Figure 7 and Supplementary Figure S5'
    current=data['revision_srep/README.md'].decode('utf8')
    if marker in guide and marker in current:
        guide=guide.split(marker)[0]+marker+current.split(marker,1)[1]
    data['SUPPLEMENTARY_README.txt']=data['revision_srep/robustness/README.md']+b'\n\n'+guide.encode('utf8')
    data['revision_srep/robustness/FigS10.pdf']=(ROOT/'revision_srep/robustness/FigS10.pdf').read_bytes()
    data['revision_srep/robustness/FigS11.pdf']=(ROOT/'revision_srep/robustness/FigS11.pdf').read_bytes()
    data['revision_srep/robustness/FigS12.pdf']=(ROOT/'revision_srep/robustness/FigS12.pdf').read_bytes()
    code='Supplementary_Code_and_Data.zip'
    archive=io.BytesIO()
    bundle(archive,data,'MANIFEST_SHA256.txt')
    return archive.getvalue()

def make(folder):
    code='Supplementary_Code_and_Data.zip'
    archive=code_archive(folder)
    doc='Manuscript.docx'
    main='02_Manuscript_Reading_Copy.pdf'
    si='Supplementary_Information.pdf'
    items={k:(folder/k).read_bytes() for k in [doc,si,'References.ris']+
           [f'Figures/Fig{j}.tiff' for j in [*range(1,8),'S6','S7','S8','S9','S10','S11','S12']]}
    items[main]=(folder/'Manuscript.pdf').read_bytes()
    items[code]=archive
    for name in [main,si]:
        (HERE/name).write_bytes(items[name])
    bundle(HERE/'Scientific_Reports_Review.zip',items,'SHA256SUMS.txt')
    paragraphs=['_Comment copy. Use the [reading PDF](02_Manuscript_Reading_Copy.pdf) for equations, figures and typeset tables._']
    document=Document(folder/doc)
    tables=iter(document.tables)
    for p in document.paragraphs:
        if p._p.xpath('.//m:oMath'):
            paragraphs.append('_Equation in the reading PDF._')
        elif p.text.strip():
            prefix={'Title':'# ','Heading 1':'## ','Heading 2':'### '}.get(p.style.name,'')
            text=p.text.strip()
            if text.startswith('Jorgelindo da Veiga Moreira1,'):
                text='Jorgelindo da Veiga Moreira¹,⁎, Laurent Schwartz², Mario Jolicoeur¹'
            if text.startswith('*Correspondence'):
                text='⁎'+text[1:]
            paragraphs.append(prefix+text)
            if text.startswith(('Table 1.', 'Table 2.')):
                lines=['| '+' | '.join(c.text.replace('\n',' ').replace('|','&#124;') for c in row.cells)+' |' for row in next(tables).rows]
                lines.insert(1,'|'+ ' --- |'*(lines[0].count('|')-1))
                paragraphs.append('\n'.join(lines))
    (HERE/'Manuscript.md').write_text('\n\n'.join(paragraphs)+'\n',encoding='utf8',newline='\n')
    check()

if __name__=='__main__':
    make(Path(sys.argv[1]).resolve())
