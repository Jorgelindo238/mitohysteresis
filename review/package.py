"""Build the code and review bundles from an explicit manuscript folder.

Usage: python review/package.py PATH_TO_FOLDER
The folder must contain the edited DOCX, rendered reading PDF, SI PDF, RIS and Figures.
No editorial correspondence is included in the public archive.
"""
import hashlib
import json
from pathlib import Path
import shutil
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

def make(folder):
    metadata=json.loads((ROOT/'artifacts/model_manifest.json').read_text(encoding='utf8'))
    files=set(metadata['source_sha256']) | set(metadata['artifact_sha256'])
    for pattern in ['artifacts/*.json','artifacts/*.csv','figures/reference/*.png',
                    'figures/scientific_reports/*.png','figures/scientific_reports/*.tiff',
                    'revision_srep/mitosis/Fig7_simulated.png','revision_srep/mitosis/Fig7_simulated.tiff']:
        files.update(p.relative_to(ROOT).as_posix() for p in ROOT.glob(pattern))
    files.update(['analysis/run_electrochemical_validation.py','tests/test_electrochemical_validation_artifact.py','tests/test_electrochemical_validation_integration.py'])
    data={k:(ROOT/k).read_bytes() for k in files}
    data['SUPPLEMENTARY_README.txt']=data['revision_srep/README.md']
    code='Supplementary_Code_and_Data.zip'
    bundle(folder/code,data,'MANIFEST_SHA256.txt')
    doc='02_Manuscript_Scientific_Reports.docx'
    main='02_Manuscript_Reading_Copy.pdf'
    si='Supplementary_Information.pdf'
    items={k:(folder/k).read_bytes() for k in [doc,main,si,'References.ris',code]+[f'Figures/Fig{j}.tiff' for j in range(1,8)]}
    for name in [main,si]:
        if (folder/name).resolve()!=(HERE/name).resolve():
            shutil.copy2(folder/name,HERE/name)
    bundle(HERE/'Scientific_Reports_Review.zip',items,'SHA256SUMS.txt')
    paragraphs=['_Comment copy. Use the [reading PDF](02_Manuscript_Reading_Copy.pdf) for equations, figures and the parameter table._']
    for p in Document(folder/doc).paragraphs:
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
    (HERE/'Manuscript.md').write_text('\n\n'.join(paragraphs)+'\n',encoding='utf8',newline='\n')
    check()

if __name__=='__main__':
    make(Path(sys.argv[1]).resolve())
