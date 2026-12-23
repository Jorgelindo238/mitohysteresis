"""Build the code and review bundles from an explicit manuscript folder.

Usage: python review/package.py PATH_TO_FOLDER
Supply Manuscript.docx, Manuscript.pdf, Supplementary_Information.pdf, References.ris,
and Figures. Rebuild the model manifest first.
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

def code_archive():
    metadata=json.loads((ROOT/'artifacts/model_manifest.json').read_text(encoding='utf8'))
    files=set(metadata['source_sha256']) | set(metadata['artifact_sha256'])
    for pattern in ['artifacts/*.json','artifacts/*.csv','figures/reference/*.png',
                    'figures/scientific_reports/*.png','figures/scientific_reports/*.tiff',
                    'revision_srep/mitosis/Fig7_simulated.png','revision_srep/mitosis/Fig7_simulated.tiff']:
        files.update(p.relative_to(ROOT).as_posix() for p in ROOT.glob(pattern))
    files.update(['analysis/run_electrochemical_validation.py','tests/test_electrochemical_validation_artifact.py','tests/test_electrochemical_validation_integration.py'])
    data={k:(ROOT/k).read_bytes() for k in files}
    # Assemble from tracked sources so a stale guide cannot survive a rebuild.
    guides=('drive_form/README.md','robustness/README.md','README.md','centre/README.md','flux/README.md','convergence/README.md')
    data['SUPPLEMENTARY_README.txt']=b'\n\n'.join(data['revision_srep/'+name].rstrip() for name in guides)+b'\n'
    for figure in ('drive_form/Fig3_drive','drive_form/Fig4_relay','drive_form/Fig5_orbit',
                   'convergence/Fig2','convergence/FigS7','flux/FigS8','centre/FigS9',
                   'robustness/FigS10','robustness/FigS11','robustness/FigS12'):
        path='revision_srep/'+figure+'.pdf'
        data[path]=(ROOT/path).read_bytes()
    archive=io.BytesIO()
    bundle(archive,data,'MANIFEST_SHA256.txt')
    return archive.getvalue()

def make(folder):
    code='Supplementary_Code_and_Data.zip'
    archive=code_archive()
    # Refuse a manuscript pointing to a different science archive.
    with ZipFile(io.BytesIO(archive)) as z:
        prefix=hashlib.sha256(z.read('MANIFEST_SHA256.txt')).hexdigest()[:16]
    assert any(prefix in p.text for p in Document(folder/'Manuscript.docx').paragraphs), prefix
    doc='Manuscript.docx'
    main='02_Manuscript_Reading_Copy.pdf'
    si='Supplementary_Information.pdf'
    items={k:(folder/k).read_bytes() for k in [doc,si,'References.ris']+
           [f'Figures/Fig{j}.tiff' for j in [*range(1,8),'S6','S7','S8','S9','S10','S11','S12','S13']]}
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
            if text.startswith('Table 1.'):
                lines=['| '+' | '.join(c.text.replace('\n',' ').replace('|','&#124;') for c in row.cells)+' |' for row in next(tables).rows]
                lines.insert(1,'|'+ ' --- |'*(lines[0].count('|')-1))
                paragraphs.append('\n'.join(lines))
    (HERE/'Manuscript.md').write_text('\n\n'.join(paragraphs)+'\n',encoding='utf8',newline='\n')
    check()

if __name__=='__main__':
    make(Path(sys.argv[1]).resolve())
