"""Compare both schedules with frozen references. Never write to the reference files."""
import csv,sys,argparse
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import numpy as np
from simulate import program,simulate_cycle,ElectrochemicalParameters,folder
def run(case):
    w,load,solver,src=case
    p=replace(ElectrochemicalParameters(),hysteresis_on_v=.1725-w/2000,hysteresis_off_v=.1725+w/2000)
    F=program(load=='reduced')
    # Change only early M, leaving the source in late M at 0.12.
    F=replace(F,source_start=F.source_start[:3]+(src,.12),source_end=F.source_end[:3]+(src,.12))
    rel,step=(1e-10,1/64) if solver=='default' else (1e-12,1/256)
    n=40 if src==.12 else 1
    v=simulate_cycle(p,forcing_program=F,cycles=n,steps_per_cycle=4000,
       initial_delta_psi=.1260748890975138,initial_delta_ph=.5999568054471845,initial_relay=1,
       relative_tolerance=rel,absolute_tolerance=rel*.01,max_internal_step=step)
    x=1000*v['delta_psi'][:-1].reshape(n,4000)
    return x[:,3200:3600].mean(1)-x[:,2800:3200].mean(1)

def load_csv(file):
    with file.open(encoding='utf8') as f:return list(csv.DictReader(f))
def verify(rows,reference):
    def index(data):
        return {(int(r['width']),r['load'],r['solver'],int(r['cycle'])):float(r['contrast_mV']) for r in data}
    x=index(rows);y=index(reference)
    assert len(x)==len(rows)==len(y)==len(reference) and x.keys()==y.keys()
    assert all(abs(x[k]-y[k])<1e-7 and np.sign(x[k])==np.sign(y[k]) for k in x)
    err=max(abs(x[w,l,'strict',i]-x[w,l,'default',i]) for w,l,s,i in x)
    assert err<1e-7
    return err
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--width',type=int,choices=[25,35,45])
    ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args()
    assert args.out.resolve()!=folder.resolve()
    args.out.mkdir(exist_ok=True,parents=True)
    cases=[(w,l,s,src) for w in ([args.width] if args.width else [25,35,45])
           for l in ['nominal','reduced'] for s in ['default','strict'] for src in [.12,.06,.18]]
    rows=[];extra=[]
    with ProcessPoolExecutor(max_workers=4) as pool:
        for (w,l,s,src),series in zip(cases,pool.map(run,cases)):
            for i,value in enumerate(series,1):
                r=dict(width=w,load=l,solver=s,cycle=i,contrast_mV=value,source=src)
                (rows if src==.12 else extra).append(r)
    def select(k):
        return [r for r in load_csv(folder/k) if not args.width or int(r['width'])==args.width]
    error=verify(rows,select('paired.csv'))
    for source in (.06,.18):
        sub=[r for r in extra if r['source']==source]
        verify(sub,[r for r in select('source.csv') if float(r['source'])==source])
    for file,data in [('paired.csv',rows),('source.csv',extra)]:
        with (args.out/file).open('w',newline='') as f:
            w=csv.DictWriter(f,list(data[0]),lineterminator='\n')
            w.writeheader()
            w.writerows(data)
    print(len(rows),'paired checks, max solver discrepancy',error)
