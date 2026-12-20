"""Apply both schedules to every phase-zero point of the nominal orbit."""
from flow import cycle
from analyse import subset,state,dist
from reintegrate import read,save
from concurrent.futures import ProcessPoolExecutor

def match(arg):
    i,r,refs=arg
    w=int(r['width'])
    seed=state(r)
    nominal,cn,_,_,_=cycle(seed,w,'nominal')
    z,cr,_,_,_=cycle(seed,w,'reduced')
    delta=cr-cn
    # Continue reduced demand for 1024 cycles; check a full subsequent period.
    for _ in range(1023):
        z=cycle(z,w,'reduced')[0]
    j=min(range(len(refs)),key=lambda k:dist(z,refs[k]))
    err=0.
    for k in range(len(refs)):
        err=max(err,dist(z,refs[(j+k)%len(refs)]))
        z=cycle(z,w,'reduced')[0]
    return dict(width=w,nominal_index=i+1,psi_mV=seed[0],chemical_mV=seed[1],q=seed[2],
        nominal_mV=cn,reduced_mV=cr,paired_difference_mV=delta,sign_flip=int(cn*cr<0),
        nearest_index=j+1,reduced_period_max_error_after1024=err)

if __name__=='__main__':
    a=read('orbits.csv')
    jobs=[]
    for w in (25,35,45):
        refs=list(map(state,subset(a,w,'reduced')))
        jobs.extend((i,r,refs) for i,r in enumerate(subset(a,w,'nominal')))
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows=list(pool.map(match,jobs,chunksize=4))
    save('paired.csv',rows)
    for w in (25,35,45):
        sub=[r for r in rows if r['width']==w]
        vals=[r['paired_difference_mV'] for r in sub]
        print(w,min(vals),sum(vals)/len(vals),max(vals),sum(r['sign_flip'] for r in sub),
              sum(v>0 for v in vals),max(r['reduced_period_max_error_after1024'] for r in sub))
