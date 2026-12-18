"""Sensitivity to differential clamp errors and to the unknown switching time."""
import csv
import numpy as np
from experiment import (HERE, Z, MID, PARAM, MODELS, SEED, PLANT, F_MATCH, gap, save,
                        pretreat, recover, schedule, clamp_step)


def read(name):
    with (HERE/(name+".csv")).open() as f:
        return list(csv.DictReader(f))


def mismatch():
    # Reuse the independent test draws. Differential offsets persist through the
    # shared hold and at release, with independent signs for each pattern.
    data = read("six_draws")
    def col(k):
        return np.array([float(r[k]) for r in data])
    rng = np.random.default_rng(SEED+2)
    base = col("offset")
    n = len(base)
    plant = np.array([col(k) for k in ("tx","ty","leak","atp","gain")])
    c = col("centre")
    pars = [(c,col("relay_half_width"),0.,0.),
            (c,6*col("scale_multiplier"),.4*col("tau_multiplier"),0.),
            (c,3*col("scale_multiplier"),.05*col("tau_multiplier"),42*col("feedback_multiplier"))]
    centres = np.array([float(r["dp_mV"]) for r in read("six_reference")]).reshape(4,2)[:3]
    records = []
    errors = rng.uniform(-1,1,(2,2,n))
    for i,name in enumerate(MODELS):
        par = pars[i]
        for max_dx in (0.,1.,2.,4.):
            result = []
            for split in [0,1]:
                halfdiff = np.array([[.5],[-.5]])
                x = 135+base+max_dx*halfdiff*errors[split,0]
                y = 37.5+.01*Z*max_dx*halfdiff*errors[split,1]
                q = 1.
                blocks = schedule(6,col("interval"),col("duration"),split,col("hold"))
                for active,dt in blocks[:-1]:
                    dp = MID+base-2*halfdiff*(col("amplitude") if active else 0.)
                    q = clamp_step(q,dp,dt,par,16)
                q = clamp_step(q,x+y,blocks[-1][1],par,16)
                z = recover(q,par,plant,x=x,y=y,steps=100)
                initial = x[0]+y[0]-x[1]-y[1]
                result.append([gap(z),gap(z)-initial])
            for j,label in enumerate(["endpoint","change"]):
                values = np.array(result)[:,j,:].T
                if not max_dx:
                    expected = [[float(r["single_mV"]),float(r["split_mV"])]
                                for r in read("six_sensitivity") if r["model"]==name]
                    np.testing.assert_allclose(values,expected,rtol=0,atol=1e-9)
                pred = np.argmin(np.sum((values[:,None,:]-centres[None,:,:])**2,axis=2),axis=1)
                records.append(dict(model=name,max_psi_difference=max_dx,
                    max_pH_difference=.01*max_dx,score=label,correct=int(sum(pred==i)),
                    **dict(zip(MODELS,np.bincount(pred,minlength=3)))))
    save("mismatch",records)


def durations():
    # Continuous time rescaling for a second-stage challenge. Recovery time fixed.
    data = []
    for scale in (.1,.3,1.,3.,10.):
        for m in MODELS:
            times = [.004,.01,.05,.15,.5] if m=="bistable" else [PARAM[m][2]]
            for tau in times:
                c,k,_,f = PARAM[m]
                par = c,k,tau,f
                out = []
                for split in [False,True]:
                    q = pretreat(6,.045*scale,.06*scale,split,par,hold=.4*scale,resolution=16)
                    out.append(float(gap(recover(q,par,steps=400))[0]))
                data.append(dict(model=m,tau=tau,scale=scale,clamp_time=.685*scale,
                                 single_mV=out[0],split_mV=out[1],fragmentation_mV=out[0]-out[1]))
    save("rescaling",data)


def grid():
    times = np.unique(np.r_[np.geomspace(.004,.5,61),.01,.05,.15])
    out = []
    for name in ("lag","bistable","fold_matched"):
        _,k,_,f = PARAM[name]
        par = MID,k,times,f
        for scale in (.1,.3,1.,3.,10.):
            a,b = [gap(recover(pretreat(6,.045*scale,.06*scale,split,par,
                                            hold=.4*scale,resolution=12),par,steps=400))
                   for split in (False,True)]
            for tau,x,y in zip(times,a,b):
                out.append(dict(model=name,tau=tau,scale=scale,single_mV=x,
                                split_mV=y,fragmentation_mV=x-y))
    save("speed_grid",out)
    for name in ("lag","bistable","fold_matched"):
        v = np.array([r["fragmentation_mV"] for r in out if r["model"]==name]).reshape(5,-1)
        print(name,len(times),v.max(axis=0).min(),v.max(),sum(v[2]>5),sum(v.max(axis=0)>5))


if __name__=="__main__":
    mismatch()
    durations()
    grid()
