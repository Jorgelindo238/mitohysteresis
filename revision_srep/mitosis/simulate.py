"""Run from the repository or supplemental archive. No external data."""
from dataclasses import replace
import csv
from pathlib import Path
import numpy as np
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from src.electrochemical_hysteresis import ElectrochemicalParameters, NOMINAL_SYNTHETIC_FORCING as nominal, simulate_cycle

folder = Path(__file__).resolve().parent
def program(reduced):
    demand = (.41 if reduced else .82, .82)
    return replace(nominal, name="early_m_sensitivity",
        boundaries=(0.,.25,.4,.8,.9,1.),phase_indices=(0,1,2,3,3),
        source_start=nominal.source_start+(.12,), source_end=nominal.source_end+(.12,),
        demand_start=nominal.demand_start[:3]+demand, demand_end=nominal.demand_end[:3]+demand)

def metrics(width, reduced, n):
    p=replace(ElectrochemicalParameters(),hysteresis_on_v=.1725-width/2000,hysteresis_off_v=.1725+width/2000)
    def run(psi, ph, q):
        return simulate_cycle(p,forcing_program=program(reduced),cycles=1,steps_per_cycle=n,
            initial_delta_psi=psi,initial_delta_ph=ph,initial_relay=q,
            max_internal_step=1/128 if n>4000 else 1/64)
    r=run(.1260748890975138,.5999568054471845,1)
    def avg(key,k):
        return np.mean(r[key][k*n//10:(k+1)*n//10])
    j='atp_return_flux_equivalent'
    x,y=[run(.135,.0375/p.z_t_v_per_ph,q)['delta_p'] for q in [0,1]]
    return dict(return_ratio=avg(j,8)/avg(j,7),change_mV=1000*(avg('delta_psi',8)-avg('delta_psi',7)),
                peak_gap_mV=1000*np.max(np.abs(x-y)))
def save(name,rows):
    with (folder/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
if __name__=='__main__':
    rows=[]
    for width in [25,35,45]:
        for reduced in [False,True]:
            a,b=[metrics(width,reduced,n) for n in (4000,8000)]
            delta={f'abs_diff_{k}':abs(a[k]-b[k]) for k in a}
            assert delta['abs_diff_peak_gap_mV'] < .005 and delta['abs_diff_change_mV'] < .005
            assert delta['abs_diff_return_ratio'] < .0001
            row=dict(width_mV=width,load='Reduced' if reduced else 'Nominal',**a,**delta)
            rows.append(row)
            print(row,flush=True)
    save('metrics.csv',rows)
    loads=[]
    for reduced in [False,True]:
        p=program(reduced)
        for j in [2,3,4]:
            for t,v in [(p.boundaries[j],p.demand_start[j]),(p.boundaries[j+1],p.demand_end[j])]:
                if t < .7:
                    v+=(p.demand_end[j]-v)*(.7-t)/(p.boundaries[j+1]-t)
                    t=.7
                loads.append(dict(load='Reduced' if reduced else 'Nominal',phase=t,demand=v))
    save('loads.csv',loads)
