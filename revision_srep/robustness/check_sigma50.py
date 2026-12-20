"""Check the two tables independently. Pass a second output directory for replay."""
import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
KEY = ('beta','D','block','T','metric')


def load(folder, name, keys):
    with (folder/name).open(encoding='utf8') as stream:
        data = list(csv.DictReader(stream))
    index = {tuple(r[k] for k in keys): r for r in data}
    assert len(data)==len(index)
    return index


def check(folder):
    summaries = load(folder,'sigma50.csv',KEY)
    curves = load(folder,'sigma50_curves.csv',KEY+('sd_mV',))
    assert len(summaries)==96 and len(curves)==2304
    assert {k[:2] for k in summaries} == {(b,d) for b in ('1.05','1.15','1.35')
            for d in ('0.65','0.75','0.85') if (b,d)!=('1.05','0.85')}
    for k,r in summaries.items():
        assert k[2] in ('0.5','2.0','5.0') and k[3] in ('100','500')
        assert k[4] in ('uninterrupted','recovered')
        series = sorted((float(i[-1]),v) for i,v in curves.items() if i[:-1]==k)
        assert len(series)==24
        assert all(int(v['n'])==512 and 0<=int(v['success'])<=512 for _,v in series)
        assert sum(int(v['changed_of_128']) for _,v in series)==int(r['changes'])==0
        brackets = [(x,y,int(a['success']),int(b['success'])) for (x,a),(y,b)
                    in zip(series,series[1:]) if int(a['success'])>256>=int(b['success'])]
        assert len(brackets)==1
        x,y,a,b = brackets[0]
        mid = float(r['sd50'])
        assert math.isclose(mid, (x*(256-b)+y*(a-256))/(a-b),rel_tol=1.e-11)
        assert float(r['low'])<mid<float(r['high']) and 0<=int(r['confirmed_of_256'])<=256
    return summaries,curves


if __name__=='__main__':
    assert __debug__
    reference = check(ROOT)
    if len(sys.argv)==2:
        folder = Path(sys.argv[1]).resolve()
        assert folder!=ROOT
        for source,copy in zip(reference,check(folder)):
            assert source.keys()==copy.keys()
            for k, row in source.items():
                assert row.keys()==copy[k].keys()
                for field,value in row.items():
                    other = copy[k][field]
                    assert value==other or math.isclose(float(value),float(other),rel_tol=1.e-8,abs_tol=1.e-10),(k,field)
        print("Replay matched both numerical tables.")
    print("96 crossings and 2304 amplitude counts verified.")
