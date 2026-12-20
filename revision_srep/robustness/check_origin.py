"""Recompute the 18 signed crossings from the integer outcome counts."""
import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SITES = ('drive', 'voltage', 'pH')
BETAS = (1.05, 1.15, 1.35)
MODES = ('shared', 'independent')


def load(folder, suffix):
    with (folder/('noise_origin'+suffix+'.csv')).open(encoding='utf8') as f:
        return list(csv.DictReader(f))


def check(folder):
    summary = load(folder,'')
    curves = load(folder,'_curves')
    assert len(summary)==18 and len(curves)==270
    expected = {(s,b,m) for s in SITES for b in BETAS for m in MODES}
    key = lambda row: (row['site'],float(row['beta']),row['mode'])
    assert {key(r) for r in summary}==expected
    rate = (.22+.82*.65)/(1-172.5/240)*(.78/2+.22/5.4)
    for row in summary:
        group = [v for v in curves if key(v)==key(row)]
        assert len(group)==15
        x,y = [],[]
        for point in group:
            u,v,w = (int(point[k]) for k in ('original','reversed','same'))
            assert min(u,v,w)>=0 and u+v+w==int(point['n'])==512
            assert point['mode']!='shared' or v==0
            x.append(float(point['sd_equiv_mV']))
            y.append((u-v)/512)
        assert x[0]==0 and y[0]==1 and y[-1]<.5
        assert all(a<b for a,b in zip(x,x[1:]))
        intervals = [j for j in range(1,15) if y[j-1]>.5>=y[j]]
        assert len(intervals)==1
        j = intervals[0]
        sd = float(row['sd_equiv_mV'])
        slope = (y[j]-y[j-1])/(x[j]-x[j-1])
        assert abs(y[j]+slope*(sd-x[j])-.5)<1e-10
        assert float(row['low'])<sd<float(row['high'])
        assert math.isclose(float(row['sd_rate_mV_cycle']),rate*sd)
        if row['site']=='pH':
            assert math.isclose(float(row['sd_pH_cycle'])*61.5,rate*sd)
        assert sum(int(v['changed_of_128']) for v in group)==int(row['changed'])==0
        a,b,c = (int(row['confirm_'+k]) for k in ('original','reversed','same'))
        assert min(a,b,c)>=0 and a+b+c==256 and (a-b)/256==float(row['confirm_score'])
    return summary,curves


if __name__=='__main__':
    assert __debug__
    reference = check(ROOT)
    if len(sys.argv)==2:
        other = Path(sys.argv[1]).resolve()
        assert other!=ROOT
        for a,b in zip(reference,check(other)):
            for row,copy in zip(a,b):
                assert row.keys()==copy.keys()
                for field,value in row.items():
                    alt = copy[field]
                    assert value==alt or math.isclose(float(value),float(alt),rel_tol=1e-8,abs_tol=1e-10),(field,value,alt)
        print('Independent outputs agree with both reference tables.')
    print('18 crossings and 270 outcome counts verified.')
