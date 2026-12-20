"""Conditional direction checks under bounded reading errors. No sampling distribution assumed."""
import sys,csv
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'flux'))
from constraint import p,o,col,m,rho,bound

def range_J(x,b,h,err):
    endpoints=[x-err,x+err]
    if b>=rho:
        d=m.w*np.arccosh(np.sqrt(b/rho))
        endpoints.extend([z for z in (h-d,h+d) if x-err<=z<=x+err])
    v=np.array(endpoints)-h
    j=-rho*v+b*m.w*np.tanh(v/m.w)
    return min(j),max(j)

def evaluate(h,b,ep,eo):
    ranges=[range_J(x,b,h,ep) for x in p]
    result=[]
    for i in range(8):
        j=i+1
        lo=ranges[j][0]-ranges[i][1]
        hi=ranges[j][1]-ranges[i][0]
        result.append(dict(h=h,beta=b,dp_error=ep,ocr_error=eo,start_nM=75*i,end_nM=75*j,
            min_dJ_K=lo,max_dJ_K=hi,ocr_increase=int(o[j]-eo>o[i]+eo),
            sign='increase' if lo>0 else 'decrease' if hi<0 else 'uncertain',
            yield_ratio_threshold=(o[i]+eo)/(o[j]-eo),required_drive=max(0.,-hi)))
    return result

if __name__=='__main__':
    data=[]
    for h in (172.5,168.69946225490364,167.5,145.51):
        for b in (.75,1.,1.05,1.35):
            for ep,eo in [(0.,0.),(.5,.5),(1.,1.)]:
                r=evaluate(h,b,ep,eo)
                data.extend(r)
                if b==1.35:print(round(h,2),ep,''.join({'increase':'+','decrease':'-','uncertain':'?'}[q['sign']] if q['ocr_increase'] else 'x' for q in r))
    # A conservative all-centre check. At beta=1, the next lower-potential
    # point has the smallest possible increase penalty. For beta>1 every
    # difference J(low)-J(high) decreases. Maximise over potential errors
    # and allow 2*beta times the half-step for the derivative in h.
    for e in [.5,1.]:
        worst=-1e9
        for h in np.linspace(m.c-8,m.c+8,1601):
            r=evaluate(h,1.,e,e)
            worst=max(worst,min(q['max_dJ_K'] for q in r if q['ocr_increase']))
        print('error',e,'max min upper + 0.01',worst+.01)
        assert worst+.01<0
    with (here/'directions.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,list(data[0]),lineterminator='\n')
        w.writeheader();w.writerows(data)
