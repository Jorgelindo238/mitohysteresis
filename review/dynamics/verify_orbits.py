"""Reintegrate each limiting orbit with the original SciPy hybrid segments."""
from reintegrate import read,save,CASES,ElectrochemicalParameters,program,replace,ProcessPoolExecutor,np
from src.electrochemical_hysteresis import _hybrid_segment

nodes,weights=np.polynomial.legendre.leggauss(4)
def run(case):
    w,l=case
    orbit=[r for r in read('orbits.csv') if (int(r['width']),r['load'])==case]
    p=replace(ElectrochemicalParameters(),hysteresis_on_v=.1725-w/2000,hysteresis_off_v=.1725+w/2000)
    forcing=program(l=='reduced')
    x=np.array([float(orbit[0]['psi'])*.001, float(orbit[0]['chemical'])*.001/p.z_t_v_per_ph])
    q=int(orbit[0]['q'])
    rows=[]
    for i,r in enumerate(orbit):
        times=[]
        contrast=0.
        for j,(t,end) in enumerate(zip(forcing.boundaries,forcing.boundaries[1:])):
            while t<end-1e-14:
                sol=_hybrid_segment(t,end,x,q,j,forcing,p,pump_scale=1.,leak_scale=1.,demand_scale=1.,
                                    maximum_step=1/128,relative_tolerance=2e-13,absolute_tolerance=2e-15)
                assert sol.success
                t=float(sol.t[-1])
                x=sol.y[:,-1]
                if j in (2,3) and t>.7:
                    a,b=np.maximum(.7,sol.t[:-1]),sol.t[1:]
                    use=b>a
                    mid,half=(a[use]+b[use])/2,(b[use]-a[use])/2
                    psi=sol.sol((mid[:,None]+half[:,None]*nodes).ravel())[0].reshape(-1,4)
                    contrast+=(1 if j==3 else -1)*1e4*np.sum((psi@weights)*half)
                if sol.t_events[0].size:
                    q=1-q
                    times.append(t)
        expected=[float(v) for v in r['events'].split()]
        assert len(expected)==len(times) and q==int(r['end_q'])
        rows.append(dict(width=w,load=l,index=i+1,period=len(orbit),contrast_mV=contrast,
                         state_error_mV=max(abs(x[0]*1000-float(r['end_psi'])),
                                            abs(x[1]*1000*p.z_t_v_per_ph-float(r['end_chemical']))),
                         contrast_error_mV=abs(contrast-float(r['contrast'])),
                         event_time_error=max(abs(u-v) for u,v in zip(times,expected))))
    print(case,len(rows),max(r['state_error_mV'] for r in rows),max(r['contrast_error_mV'] for r in rows),flush=True)
    return rows

if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=3) as pool:
        rows=sum(pool.map(run,CASES[::-1]),[])
    save('orbit_check.csv',rows)
    assert max(r['state_error_mV'] for r in rows)<1e-6 and max(r['contrast_error_mV'] for r in rows)<1e-6
    assert max(r['event_time_error'] for r in rows)<1e-7
