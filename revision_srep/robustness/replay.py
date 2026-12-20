"""Isolated numerical checks from a repository or the submitted code archive."""
from pathlib import Path
import shutil,sys,subprocess,tempfile,csv,math
here=Path(__file__).resolve().parent
root=here.parents[1]
def compare(a,b):
    def read(path):
        with path.open(encoding='utf8') as f:return list(csv.reader(f))
    x,y=read(a),read(b)
    assert len(x)==len(y) and x[0]==y[0],a
    for i,(q,r) in enumerate(zip(x,y)):
        assert len(q)==len(r)
        for l,v in zip(q,r):
            if l!=v:assert math.isclose(float(l),float(v),rel_tol=1e-7,abs_tol=1e-6),(a,i,l,v)
    print(a.name,len(x)-1,'rows passed',flush=True)
if __name__=='__main__':
    assert __debug__
    with tempfile.TemporaryDirectory() as folder:
        t=Path(folder)
        shutil.copytree(root/'revision_srep',t/'revision_srep',ignore=shutil.ignore_patterns('__pycache__'))
        shutil.copytree(root/'src',t/'src',ignore=shutil.ignore_patterns('__pycache__'))
        def run(file,*args):
            subprocess.run([sys.executable,'-B','revision_srep/'+file+'.py',*args],cwd=t,check=True)
        for file,names in [('access/recovery',['recovery']),('flux/constraint',['fit','bounds']),
                           ('robustness/respiration',['directions']),('robustness/stress',['map','accessibility','retention','readout'])]:
            for name in names:(t/'revision_srep'/Path(file).parent/(name+'.csv')).unlink()
            run(file)
            for name in names:
                path=Path('revision_srep')/Path(file).parent/(name+'.csv')
                compare(root/path,t/path)
        run('mitosis/paired_replay','--out','result')
        for name in ['paired.csv','source.csv']:compare(root/'revision_srep/mitosis'/name,t/'result'/name)
        sys.path.insert(0,str(t/'revision_srep/mitosis'))
        from paired_replay import verify,load_csv
        x=load_csv(t/'result/paired.csv')
        y=load_csv(root/'revision_srep/mitosis/paired.csv')
        y[0]['contrast_mV']='1000'
        try:verify(x,y)
        except AssertionError:print('Altered in-memory reference rejected')
        else:raise AssertionError('Negative control failed')
