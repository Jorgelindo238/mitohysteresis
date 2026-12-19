"""Cross-check solver results and compute return-map stability on converged orbits."""
import numpy as np
from reintegrate import read,save,CASES
from flow import trajectory,cycle
def subset(rows,w,l):
    return [r for r in rows if int(r['width'])==w and r['load']==l]
def state(row):
    return float(row['psi']),float(row['chemical']),int(row['q'])
def dist(x,y):
    return max(abs(u-v) for u,v in zip(x,y))

def stability(orbit,w,l):
    # Product of local central differences of event-resolved one-cycle maps
    # in electrical and chemical mV, on the observed switching itinerary.
    seed=state(orbit[0])
    radii=[]
    for h in (1e-4,1e-5,1e-6):
        m=np.eye(2)
        for r in orbit:
            x,y,q=state(r)
            jac=[]
            for dx,dy in ((h,0),(0,h)):
                pts=[]
                for sign in (-1,1):
                    z,c,ev,_,_=cycle((x+sign*dx,y+sign*dy,q),w,l)
                    assert z[2]==int(r['end_q']) and len(ev)==int(r['switches'])
                    assert max(abs(t-float(e)) for t,e in zip(ev,r['events'].split()))<1e-4
                    pts.append(np.array(z[:2]))
                jac.append((pts[1]-pts[0])/(2*h))
            m=np.array(jac).T@m
        radii.append(max(abs(np.linalg.eigvals(m))))
    # Separate full-period central differences and perturbations at fixed phase.
    amps=[]; traj=[]
    for dx,dy in ((1e-5,0),(0,1e-5)):
        endpoints=[]
        for sign in (-1,1):
            u=(seed[0]+sign*dx,seed[1]+sign*dy,seed[2])
            for i in range(6*len(orbit)):
                u,_,ev,_,_=cycle(u,w,l)
                pt=orbit[i%len(orbit)]
                assert u[2]==int(pt['end_q']) and len(ev)==int(pt['switches'])
                if i==len(orbit)-1:endpoints.append(np.array(u[:2]))
            amps.append(dist(u,seed)/1e-5)
        traj.append((endpoints[1]-endpoints[0])/2e-5)
    rho=max(abs(np.linalg.eigvals(np.array(traj).T)))
    print('rho',w,l,radii,rho,'max after 6 periods',max(amps),flush=True)
    return dict(width=w,load=l,period=len(orbit),radius_1e4=radii[0],radius_1e5=radii[1],
                radius_1e6=radii[2],direct_radius=rho,max_error_after_6periods_over_start=max(amps),
                radius_per_cycle=radii[1]**(1/len(orbit)),
                closure_mV=dist(seed,(float(orbit[-1]['end_psi']),float(orbit[-1]['end_chemical']),int(orbit[-1]['end_q']))))

def compare(w,l,a,b):
    assert len(a)==len(b)==40
    peak=lambda key:max(abs(float(i[key])-float(j[key])) for i,j in zip(a,b))
    assert all(i['end_q']==j['end_q'] and i['switches']==j['switches'] for i,j in zip(a,b))
    t=max(abs(float(t1)-float(t2)) for i,j in zip(a,b) for t1,t2 in zip(i['events'].split(),j['events'].split()))
    return dict(width=w,load=l,max_contrast_diff_mV=peak('contrast_mV'),max_switch_time_diff_cycles=t,
                max_psi_diff_mV=peak('end_psi_mV'),max_chem_diff_mV=peak('end_chemical_mV'),
                sign_changes=sum(float(r['contrast_mV'])*float(s['contrast_mV'])<=0 for r,s in zip(a,b)))

def main():
    archive=read('../../revision_srep/persistence/repeat.csv')
    metrics=read('../../revision_srep/mitosis/metrics.csv')
    d=read('dop853.csv')
    long=read('long.csv')
    orbits=read('orbits.csv')
    checks=read('orbit_check.csv')
    stats=[]; errors=[]; st=[]
    for w,l in CASES:
        a,b=[[r for r in subset(d,w,l) if r['solver']==s] for s in ['default','strict']]
        first40=subset(long,w,l)[:40]
        ref=next(x for x in metrics if int(x['width_mV'])==w and x['load'].lower()==l)
        err=compare(w,l,a,b)
        err['archive_first_cycle_diff_mV']=abs(float(a[0]['contrast_mV'])-float(ref['change_mV']))
        err['archive_max_diff_mV']=''
        if l=='reduced':
            original=[r for r in archive if int(r['width_mV'])==w]
            assert len(original)==40
            err['archive_max_diff_mV']=max(abs(float(i['contrast_mV'])-float(j['early_minus_pre_mV'])) for i,j in zip(a,original))
        err['taylor_end_state_diff_mV']=max(abs(float(r[k])-float(s[k+'_mV'])) for r,s in zip(first40,b) for k in ['end_psi','end_chemical'])
        err['grid_vs_integral_mV']=max(abs(float(r['contrast'])-float(s['contrast_mV'])) for r,s in zip(first40,b))
        assert all(int(i['switches'])==int(j['switches']) and i['end_q']==j['end_q'] and float(i['contrast'])*float(j['contrast_mV'])>0 for i,j in zip(first40,b))
        orbit=subset(orbits,w,l)
        full=subset(checks,w,l)
        assert len(full)==len(orbit)
        err['max_orbit_contrast_diff_mV']=max(float(r['contrast_error_mV']) for r in full)
        err['max_orbit_state_diff_mV']=max(float(r['state_error_mV']) for r in full)
        errs=[v for k,v in err.items() if k.endswith(('_diff_mV','_diff_cycles')) and v!='']
        assert max(errs)<1e-6 and err['sign_changes']==0
        errors.append(err)
        window=np.array([float(r['contrast_mV']) for r in b[20:]])
        stats.append(dict(width=w,load=l,first_mV=float(b[0]['contrast_mV']),positive_21_40=sum(window>0),
                      mean_21_40=np.mean(window),minimum_21_40=min(window),maximum_21_40=max(window)))
        st.append(stability(orbit,w,l))
    save('robustness.csv',errors)
    save('windows.csv',stats)
    save('stability.csv',st)
if __name__=='__main__':main()
