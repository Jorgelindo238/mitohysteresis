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
    assert len(z.namelist()) == len(set(z.namelist()))
    assert not any(re.search(r'cover[_ -]?letter|submission[_ -]?checklist|claude_astra|(^|/)reviews/', name, re.I) for name in z.namelist())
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
        d=Document(BytesIO(z.read('Manuscript.docx')))
        assert len(d.inline_shapes)==7 and len(d.tables)==1 and len(d._element.xpath('.//m:oMath'))==6
        t='\n'.join(p.text for p in d.paragraphs)
        body,refs=t.split('\nReferences\n')
        before,rest=body.split('\nDiscussion\n')
        discussion,methods=rest.split('\nMethods\n')
        assert methods.index('Code availability') < methods.index('Data availability')
        assert next(p.style.name for p in d.paragraphs if p.text=='Code availability')=='Heading 2'
        assert '0.1045 mV²' in before and '0.0884 mV' in before
        assert '0.818–0.910' in discussion
        assert all(k not in before+methods for k in ['Kang','[45]','L1210','TMRE','MOESM'])
        assert 'Kang et al. [45]' in discussion and '45.  Kang,' in refs
        assert '33.21' in before and '10, 0 and 7' in before and '10, 3 and 8' in before
        assert 'Supplementary Fig. S12' in before and 'Figures/FigS12.tiff' in z.namelist()
        assert 'Supplementary Fig. S11' in before and 'Figures/FigS11.tiff' in z.namelist()
        # Reading offsets are reported separately from the nominal means in Table S6.
        assert all(re.search(rf'Supplementary Table S{i}\b',body) for i in range(1,12) if i!=6)
        assert 'Sensitivity of the respiratory directions' in discussion
        assert 'Supplementary Fig. S13' in before
        assert '1.104 with feedback in supply and 0.813 with feedback in return' in before
        assert 'Kim et al. [39]' in discussion and '[39]' not in before
        assert 'Figures/FigS13.tiff' in z.namelist()
        assert len(d.paragraphs[7].text.split())<=200 and 'Table 2.' not in body
        assert 'Supplementary Fig. S10' in before and 'Figures/FigS10.tiff' in z.namelist()
        assert len(re.findall(r'^Figure [1-7]\.',body,re.M))==7
        dois=re.findall(r'https://doi.org/(\S+)',refs)
        assert len(dois)==52 and [x.lower() for x in dois]==[x.lower() for x in re.findall(r'^DO  - (\S+)',z.read('References.ris').decode(),re.M)]
        cited=[]
        for group in re.findall(r'\[([1-9][0-9, –]*)\]',body):
            for x in group.split(','):
                span=list(map(int,x.split('–')))
                cited.extend(range(span[0],span[-1]+1))
        assert d.paragraphs[0].text==d.core_properties.title
        assert d.tables[0].cell(2,3).text=='3.807'
        assert d.tables[0].cell(3,3).text=='<0.001'
        assert '3.807' in (HERE/'Manuscript.md').read_text(encoding='utf8')
        assert list(dict.fromkeys(cited))==list(range(1,53))
        with ZipFile(BytesIO(z.read('Supplementary_Code_and_Data.zip'))) as code:
            verify(code,'MANIFEST_SHA256.txt')
            prefix = hashlib.sha256(code.read('MANIFEST_SHA256.txt')).hexdigest()[:16]
            assert prefix in body and prefix in (HERE/'Manuscript.md').read_text(encoding='utf8')
            guide=code.read('SUPPLEMENTARY_README.txt').decode()
            assert 'main table 2' not in guide.lower()
            assert 'relay parameters are in Supplementary Table S9' in guide
            assert 'Supplementary Fig. S5 and Supplementary Table S3' in guide
            assert 'revision_srep/convergence/verify.py' in guide
            assert 'revision_srep/three_models/lag_control.py' in code.namelist()
            si=code.read('revision_srep/drive_form/supplement_final.html').decode()
            assert all(v in si for v in ['Supplementary Table S6','Supplementary Table S11','[40, Table I]','[41, Table 1]','[43, preprint v2]'])
            assert all(int(i)<=52 for i in re.findall(r'\[(\d+)(?=, |\])',re.sub(r'<[^>]+>','',si)))
            assert 'kim.csv' not in code.read('revision_srep/drive_form/figure.py').decode().lower()
            assert z.read('Figures/FigS13.tiff')==code.read('figures/scientific_reports/Fig4.tiff')
            import csv
            times=list(csv.DictReader(code.read('revision_srep/drive_form/local_times.csv').decode().splitlines()))
            assert len(times)==16
            for theta,limits in [('0',(16,84)),('1',(15,82))]:
                slow=[max(float(r['low_s']),float(r['high_s'])) for r in times if r['theta']==theta]
                assert len(slow)==8 and (round(min(slow)),round(max(slow)))==limits
            values=list(csv.DictReader(code.read('revision_srep/robustness/noise_origin.csv').decode().splitlines()))
            assert len(values)==18 and all(int(r['changed'])==0 for r in values)
            assert 'Figures/FigS12.tiff' in z.namelist()
            records=list(csv.DictReader(code.read('revision_srep/robustness/sigma50.csv').decode().splitlines()))
            assert len(records)==96 and all(float(r['low'])<float(r['sd50'])<float(r['high']) for r in records)
            for r in records:
                if (r['D'],r['block'],r['T'],r['metric'])==('0.75','5.0','500','recovered'):
                    assert all(format(float(r[k]),'.4f') in before for k in ('sd50','low','high'))
            m=json.loads(code.read('artifacts/model_manifest.json'))
            assert m['manuscript_title']==d.paragraphs[0].text
            for key in ['artifact_sha256','source_sha256']:
                for path,digest in m[key].items():
                    assert hashlib.sha256(code.read(path)).hexdigest()==digest,path
            assert 'revision_srep/traces.csv' not in code.namelist()
            from PIL import Image, ImageChops, ImageStat
            for n,shape in enumerate(d.inline_shapes,1):
                rid=shape._inline.xpath('.//a:blip/@r:embed')[0]
                embedded=d.part.related_parts[rid].blob
                image=Image.open(BytesIO(embedded)).convert('RGB')
                tiff=z.read(f'Figures/Fig{n}.tiff')
                full=Image.open(BytesIO(tiff)).convert('RGB')
                if n in (2,3,4,5,7):
                    assert abs(full.width/full.height-image.width/image.height)<.002
                    delta=ImageChops.difference(full.resize(image.size),image)
                    assert max(ImageStat.Stat(delta).mean)<4
                else:
                    assert ImageChops.difference(full,image).getbbox() is None
                if n==7:
                    assert embedded==code.read('revision_srep/mitosis/Fig7_simulated.png')
                    assert tiff==code.read('revision_srep/mitosis/Fig7_simulated.tiff')
                elif n in (1,6):
                    old=n if n==1 else n-1
                    assert tiff==code.read(f'figures/scientific_reports/Fig{old}.tiff')
            for path in code.namelist():
                if path.startswith(('revision_srep/','Supplementary_Figures/')) and not path.endswith(('.png','.tiff')):
                    source=HERE.parent/path
                    assert source.is_file() and source.read_bytes().replace(b'\r\n',b'\n')==code.read(path).replace(b'\r\n',b'\n'),path
    print('Review package verified: 7 figures, 52 DOI records, discussion-only comparison, both manifests and revision sources.')

if __name__=='__main__':
    check()
