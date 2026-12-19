"""Run unmodified DOP853 implementation on both schedules with separate solver settings."""
from pathlib import Path
import csv
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import numpy as np
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from src.electrochemical_hysteresis import simulate_cycle, ElectrochemicalParameters
from revision_srep.mitosis.simulate import program

ROOT = Path(__file__).resolve().parent
X0=(.1260748890975138,.5999568054471845,1)
CASES=[(w,load) for w in (25,35,45) for load in ('nominal','reduced')]
SOLVERS={'default':(1e-10,1e-12,1/64),'strict':(1e-12,1e-14,1/256)}
def save(name,rows):
    with (ROOT/name).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def read(name):
    with (ROOT/name).open(encoding='utf8') as f:return list(csv.DictReader(f))
def run(arg):
    width,load,method=arg
    p=replace(ElectrochemicalParameters(),hysteresis_on_v=.1725-width/2000,hysteresis_off_v=.1725+width/2000)
    rtol,atol,h=SOLVERS[method]
    tr=simulate_cycle(p,forcing_program=program(load=='reduced'),cycles=40,steps_per_cycle=4000,
        initial_delta_psi=X0[0],initial_delta_ph=X0[1],initial_relay=X0[2],
        relative_tolerance=rtol,absolute_tolerance=atol,max_internal_step=h)
    psi=tr['delta_psi'][:-1].reshape(40,4000)*1000
    changes=psi[:,3200:3600].mean(1)-psi[:,2800:3200].mean(1)
    data=[]
    for j,v in enumerate(changes):
        idx=(j+1)*4000
        ts=[float(t-j) for t in tr['event_time'] if j<t<=j+1]
        data.append(dict(width=width,load=load,solver=method,cycle=j+1,contrast_mV=v,
            end_psi_mV=1000*tr['delta_psi'][idx],end_chemical_mV=p.z_t_v_per_ph*1000*tr['delta_pH'][idx],
            end_q=tr['relay'][idx],switches=len(ts),events=' '.join(map(str,ts))))
    print(arg,changes[0],sum(changes[20:]>0),min(changes[20:]),max(changes[20:]),flush=True)
    return data
if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=4) as pool:
        batches=list(pool.map(run,[(w,l,m) for w,l in CASES for m in SOLVERS]))
    save('dop853.csv',sum(batches,[]))
