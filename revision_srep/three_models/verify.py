"""Regression tests, high-accuracy speed checks and five-speed noise challenge."""
import numpy as np
from experiment import MID, PARAM, SEED, Z, gap, recover, pretreat, save
from stress import read


def check():
    assert len(read("search"))==105
    assert sum(int(r["selected"]) for r in read("search"))==1
    for prefix in ("","six_"):
        r = read(prefix+"reference")
        assert len(r)==8 and max(float(x["max_component_error_mV"]) for x in r)<2e-8
        assert all(abs(float(x["dp_mV"])-float(x["psi_mV"])-Z*float(x["pH"]))<1e-10 for x in r)
        z = read(prefix+"endpoints")
        assert len({round(float(x["excursion_mV_cycles"]),10) for x in z})==2
        assert len({round(float(x["clamp_time"]),10) for x in z})==1
        assert all(float(x["dp_mV"])>155 and float(x["dp_mV"])<190 for x in z)
    for p in ["","three_new_","six_"]:
        for row in read(p+"noise"):
            assert sum(int(row[k]) for k in ["relay","lag","bistable"])==1000
    for r in read("rescaling"):
        if r["model"]=="bistable":
            s, t = float(r["scale"]),float(r["tau"])
            other, = [x for x in read("speed_grid") if x["model"]=="bistable"
                      and float(x["scale"])==s and float(x["tau"])==t]
            for k in ("single_mV","split_mV"):
                assert abs(float(r[k])-float(other[k]))<1e-5
    print("Schedule, reference and rescaling checks passed.")


def speed_noise():
    # Each average uses fresh independent endpoint errors. No model fitting.
    # Threshold applies to the maximum across ALL five scales, including null cases.
    rng = np.random.default_rng(SEED+3)
    times = np.unique([float(x["tau"]) for x in read("speed_grid")])
    out = []
    for model in ["relay","lag","bistable","fold_matched"]:
        v = np.zeros((5,len(times))) if model=="relay" else np.array(
              [float(r["fragmentation_mV"]) for r in read("speed_grid") if r["model"]==model]
              ).reshape(5,-1)
        if model in ["bistable","fold_matched"]:
            assert np.all(v.max(axis=0)>7) and (v[2]>5).sum()==22
        else:
            assert abs(v).max()<.1
        for reps in [1,4,8,16,32]:
            trials = 1000
            noise = rng.normal(size=(trials,*v.shape))*2*np.hypot(2,.02*Z)/np.sqrt(reps)
            positive = ((v+noise).max(axis=1)>5).sum(axis=0)
            out.append(dict(model=model,pairs_per_pattern_per_speed=reps,tests=trials*len(times),
                            above_5_mV=sum(positive),fraction=positive.mean()/trials,
                            minimum_fraction=positive.min()/trials,maximum_fraction=positive.max()/trials))
    save("speed_noise",out)


def refine():
    out = []
    for name in ("bistable","fold_matched"):
        rows = [r for r in read("speed_grid") if r["model"]==name]
        for scale in (.1,.3,1.,3.,10.):
            sub = [r for r in rows if float(r["scale"])==scale]
            # Re-evaluate the closest transition to the decision level and two extremes.
            for row in [sub[0],min(sub,key=lambda x:abs(float(x["fragmentation_mV"])-5)),sub[-1]]:
                tau = float(row["tau"])
                par = (MID,3.,tau,PARAM[name][3])
                ref = []
                for split in [False,True]:
                    q = pretreat(6,.045*scale,.06*scale,split,par,hold=.4*scale,resolution=24)
                    ref.append(gap(recover(q,par,steps=800))[0])
                err = abs(ref[0]-ref[1]-float(row["fragmentation_mV"]))
                out.append(dict(model=name,scale=scale,tau=tau,error_mV=err))
    save("refinement",out)
    mx = max(r["error_mV"] for r in out)
    print("Maximum refinement error",mx)
    assert mx<.001


if __name__=="__main__":
    check()
    speed_noise()
    refine()
