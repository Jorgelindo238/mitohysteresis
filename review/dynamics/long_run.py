"""Stroboscopic returns including relay, switch itinerary and timed events."""
from flow import trajectory
from reintegrate import CASES, save
from concurrent.futures import ProcessPoolExecutor
import numpy as np

def residual(data,p,tail):
    a=np.array([[r[k] for k in ('psi','chemical','q','contrast','switches')] for r in data[-tail-p:]])
    return np.max(abs(a[p:]-a[:-p]))

def detect(data):
    # Six or more repeats in the 768-cycle tail for the observed periods.
    a=np.array([[r[k] for k in ('psi','chemical','q','contrast','switches')] for r in data])
    for p in range(1,257):
        if np.max(abs(a[-768:]-a[-768-p:-p]))>=1e-7:continue
        ediff=max(abs(float(u)-float(v)) for j in range(-768,0)
                  for u,v in zip(data[j]['events'].split(),data[j-p]['events'].split()))
        if ediff<1e-8:return p
    return 0

def run(case):
    w,l=case
    n=12288 if case==(45,'nominal') else 2048
    first=list(trajectory(w,l,n))
    second=list(trajectory(w,l,n,step=.05,n=22))
    p=detect(first)
    print(w,l,'periods',p,detect(second),flush=True)
    assert p and p==detect(second)
    rows=[]
    for j in [256,512,1024,2048,4096,8192,12288]:
        if j>n:continue
        rows.append(dict(width=w,load=l,cycle=j,period=p,
            last128_error=residual(first[:j],p,128),fine_last128_error=residual(second[:j],p,128)))
    ref=first[-p:]
    alt=second[-p:]
    diff=[max(abs(r[k]-s[k]) for k in ('psi','chemical','q','contrast','switches'))
            for r,s in zip(first,second)]
    info=dict(width=w,load=l,cycles=n,period=p,
        tail_error=residual(first,p,768),fine_tail_error=residual(second,p,768),
        refinement_max=max(diff),refinement_final=max(diff[-p:]),
        refined_sign_differences=sum(r['contrast']*s['contrast']<0 for r,s in zip(first,second)),
        total_switches=sum(r['switches'] for r in ref),
        positive=sum(r['contrast']>0 for r in ref),
        mean_mV=np.mean([r['contrast'] for r in ref]),
        min_mV=min(r['contrast'] for r in ref),max_mV=max(r['contrast'] for r in ref),
        min_abs_contrast=min(abs(r['contrast']) for r in ref),
        min_crossing_speed=min(r['min_speed'] for r in ref),
        closest_edge_guard_mV=min(r['edge_margin'] for r in ref))
    return first,rows,info

if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=3) as pool:
        result=list(pool.map(run,CASES))
    save('long.csv',[r for data,_,_ in result for r in data])
    save('convergence.csv',[r for _,rows,_ in result for r in rows])
    save('periods.csv',[s for _,_,s in result])
    save('orbits.csv',[r for data,_,info in result for r in data[-info['period']:]])
