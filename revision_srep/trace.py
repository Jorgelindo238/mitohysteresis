"""Dense common-start output for Supplementary Fig. S1 using the original voltage balances."""
from pathlib import Path
import json,csv,sys
import numpy as np
r=Path(__file__).resolve().parent
sys.path.insert(0,str(r/'three_models'))
from experiment import exact_free, PARAM, X0, Z
a,b,t=json.loads((r/'history/paired_protocols.json').read_text())['equal_two_inputs']
rows=[]
for arm,seq in enumerate((a,b)):
    z=X0.copy()
    clock=0.
    def record(time):
        rows.append(dict(pair="equal_two_inputs",family="relay",branch=arm,time=time,
            psi_mV=z[0],delta_pH=z[1]/Z,pmf_mV=z[0]+z[1],command=z[2]))
    record(clock)
    boundary=np.array(seq)[:,0].cumsum()
    times=np.concatenate([np.linspace(u-v,u,101)[1:] for v,u in zip(np.array(seq)[:,0],boundary)])
    j=0
    for dt,x,y,u,v,p in seq:
        s=np.linspace(x,y,101)
        d=np.linspace(u,v,101)
        for i in range(100):
            z,_=exact_free(z,PARAM['relay'],[dt/100,s[i],s[i+1],d[i],d[i+1],p])
            record(times[j])
            j+=1
        clock+=dt
with (r/'history/traces.csv').open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
