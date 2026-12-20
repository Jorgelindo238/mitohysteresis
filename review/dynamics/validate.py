"""Offline checks on all archived results and the source snapshot."""
from reintegrate import read,CASES
from analyse import subset
from long_run import detect
from flow import cycle
from pathlib import Path
import numpy as np
import inspect
from src.electrochemical_hysteresis import simulate_cycle
from revision_srep.mitosis.simulate import program
assert Path(inspect.getfile(simulate_cycle)).resolve()==Path('../../src/electrochemical_hysteresis.py').resolve()
assert program(True).demand_start[-2:]==(.41,.82) and program(False).demand_start[-2:]==(.82,.82)
tables=[read(k+'.csv') for k in ('windows','periods','stability','robustness')]
long=read('long.csv')
paired=read('paired.csv')
assert len(paired)==128 and len(read('dop853.csv'))==480
assert len(read('orbit_check.csv'))==len(read('orbits.csv'))==176
out=[]
for w,l in CASES:
    a,b,s,e=[subset(t,w,l)[0] for t in tables]
    k=int(b['period'])
    rows=subset(long,w,l)
    for row in rows[-1024:]:
        for key in ('psi','chemical','q','switches','contrast'):
            row[key]=float(row[key])
    assert detect(rows[-1024:])==k
    assert float(s['radius_1e5'])<1 and float(s['max_error_after_6periods_over_start'])<1
    assert max(abs(float(s[n])-float(s['direct_radius'])) for n in ['radius_1e4','radius_1e5','radius_1e6'])<1e-5
    assert float(s['closure_mV'])<1e-7 and float(b['refinement_max'])<1e-6
    assert int(b['refined_sign_differences'])==int(e['sign_changes'])==0
    assert float(e['max_contrast_diff_mV'])<1e-8
    assert all(float(r['reduced_period_max_error_after1024'])<1e-7 for r in paired if r['width']==str(w))
    if l=='reduced': assert float(e['archive_max_diff_mV'])<1e-8
    for r in rows[-k:]:
        z,c,ev,_,_=cycle((r['psi'],r['chemical'],int(r['q'])),w,l,step=.05,n=22)
        assert len(ev)==r['switches'] and abs(c-r['contrast'])<1e-7
    out.append(dict(**a,period=k,switches_per_period=b['total_switches'],positive_per_period=b['positive'],
                    orbit_mean_mV=b['mean_mV'],orbit_min_mV=b['min_mV'],orbit_max_mV=b['max_mV'],
                    spectral_radius=s['radius_1e5'],per_cycle_factor=s['radius_per_cycle']))
reference=read('Table_S3_proposed.csv')
assert len(reference)==len(out)
for expected,actual in zip(reference,out):
    assert expected.keys()==actual.keys()
    for key,value in expected.items():
        if key=='load':
            assert actual[key]==value
        else:
            assert np.isclose(float(actual[key]),float(value),rtol=1e-9,atol=1e-10),key
print('PASS: six periodic orbits, 240 paired solver contrasts, 176 orbit cycles and 128 phase-zero starts.')
