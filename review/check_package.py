"""Validate the published review archive independently of legacy packages."""
from io import BytesIO
from pathlib import Path
import hashlib
import json
import re
from zipfile import ZipFile

from docx import Document

HERE=Path(__file__).resolve().parent

def verify(z,manifest):
    assert z.testzip() is None
    found={k:hashlib.sha256(z.read(k)).hexdigest() for k in z.namelist() if k!=manifest}
    expected={line[66:]:line[:64] for line in z.read(manifest).decode().splitlines()}
    assert found==expected

def check():
    with ZipFile(HERE/'Scientific_Reports_Review.zip') as z:
        verify(z,'SHA256SUMS.txt')
        assert not any('cover' in Path(f).name.lower() for f in z.namelist())
        for k in ['02_Manuscript_Reading_Copy.pdf','Supplementary_Information.pdf']:
            assert z.read(k)==(HERE/k).read_bytes()
        d=Document(BytesIO(z.read('02_Manuscript_Scientific_Reports.docx')))
        assert len(d.inline_shapes)==7 and len(d.tables)==1 and len(d._element.xpath('.//m:oMath'))==8
        t='\n'.join(p.text for p in d.paragraphs)
        body,refs=t.split('\nReferences\n')
        before,rest=body.split('\nDiscussion\n')
        discussion,methods=rest.split('\nMethods\n')
        assert all(k not in before+methods for k in ['Kang','[35]','L1210','TMRE','MOESM'])
        assert 'Kang et al. [35]' in discussion and '35.  Kang,' in refs
        assert '33.21' in before and '10, 3 and 8 cycles' in before
        assert len(re.findall(r'^Figure [1-7]\.',body,re.M))==7
        dois=re.findall(r'https://doi.org/(\S+)',refs)
        assert len(dois)==56 and [x.lower() for x in dois]==[x.lower() for x in re.findall(r'^DO  - (\S+)',z.read('References.ris').decode(),re.M)]
        cited=[int(x) for group in re.findall(r'\[([1-9][0-9, ]*)\]',body) for x in group.split(',')]
        assert list(dict.fromkeys(cited))==list(range(1,57))
        with ZipFile(BytesIO(z.read('Supplementary_Code_and_Data.zip'))) as code:
            verify(code,'MANIFEST_SHA256.txt')
            m=json.loads(code.read('artifacts/model_manifest.json'))
            for key in ['artifact_sha256','source_sha256']:
                for path,digest in m[key].items():
                    assert hashlib.sha256(code.read(path)).hexdigest()==digest,path
            assert 'revision_srep/traces.csv' not in code.namelist()
            for n in range(1,8):
                base=f'figures/scientific_reports/Fig{n}' if n<7 else 'revision_srep/mitosis/Fig7_simulated'
                assert z.read(f'Figures/Fig{n}.tiff')==code.read(base+'.tiff')
                if n==7:
                    rid=d.inline_shapes[-1]._inline.xpath('.//a:blip/@r:embed')[0]
                    assert d.part.related_parts[rid].blob==code.read(base+'.png')
            for path in code.namelist():
                if path.startswith(('revision_srep/','Supplementary_Figures/')) and not path.endswith(('.png','.tiff')):
                    source=HERE.parent/path
                    assert source.is_file() and source.read_bytes().replace(b'\r\n',b'\n')==code.read(path).replace(b'\r\n',b'\n'),path
    print('Review package verified: 7 figures, 56 DOI records, discussion-only comparison, both manifests and revision sources.')

if __name__=='__main__':
    check()
