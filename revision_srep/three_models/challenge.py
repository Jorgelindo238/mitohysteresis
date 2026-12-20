"""Post-selection tests and independent reintegration of the chosen waveform."""
from experiment import (HERE, PLANT, MID, HOLD, READ, MODELS, PARAM, SEED, Z, F_MATCH,
                        schedule, target, pretreat, recover, gap, exact_free, save)
import csv
import numpy as np
from scipy.integrate import solve_ivp


def selected():
    with (HERE/"search.csv").open() as f:
        r, = [row for row in csv.DictReader(f) if row["selected"]=="1"]
    return int(r["pulses"]),float(r["gap"]),float(r["total_on"])


def reference(design, model, split, sign, edge=0., q0=1.):
    """Each finite edge is inside its pulse. Both waveforms have equal integrated dose.
    edge is the fraction of each pulse spent on one linear edge."""
    par = PARAM[model]
    q = q0
    t = area = 0.
    points = []
    for active,dt in schedule(*design,split):
        amp = 32.5*sign if active else 0.
        legs = [(dt,amp,amp)]
        if active and edge:
            legs = [(dt*edge,0.,amp),(dt*(1-2*edge),amp,amp),(dt*edge,amp,0.)]
        for width,a,b in legs:
            area += (a+b)*width/2
            def rhs(u,v):
                return (target(v,MID+a+(b-a)*u/width,par)-v)/par[2]
            if model=="relay":
                if max(a,b)>=17.5: q=0.
                elif min(a,b)<=-17.5: q=1.
            else:
                s = solve_ivp(rhs,(0,width),[q],method="DOP853",rtol=1e-12,atol=1e-14,
                              max_step=min(.002,width/10))
                assert s.success
                q = float(s.y[0,-1])
            t += width
            points.append((t,q))
    z,events = exact_free([135.,37.5,q],par,[READ,.6,.6,.65,.65,1.],step=.0005)
    assert not events
    return t,area,q,z,points


def validate(design,prefix=""):
    raw,summary,controls,commands = [],[],[],[]
    for name,par in PARAM.items():
        for edge,initial in [(0.,1.),(.10,1.),(.25,1.),(0.,0.)]:
            contrasts = []
            for split in [False,True]:
                arms = []
                for sign in [-1,1]:
                    t,area,q,z,points = reference(design,name,split,sign,edge,initial)
                    assert abs(t-((design[0]-1)*design[1]+design[2]+HOLD))<1e-12
                    assert abs(area-sign*32.5*design[2]*(1-edge))<1e-12
                    arms.append(z)
                    if edge==0 and initial==1:
                        raw.append(dict(model=name,split=int(split),pulse_mV=MID+sign*32.5,
                                        clamp_time=t,excursion_mV_cycles=area,release_q=q,
                                        psi_mV=z[0],pH=z[1]/Z,dp_mV=z[0]+z[1],end_q=z[2]))
                        for time,v in points:
                            commands.append(dict(model=name,split=int(split),pulse_mV=MID+sign*32.5,
                                                 time=time,q=v))
                delta = arms[0]-arms[1]
                contrasts.append(delta[0]+delta[1])
                if edge==0 and initial==1:
                    qvec = pretreat(*design,split,par)
                    approx = recover(qvec,par)[:,:,0]
                    err = np.max(np.abs(approx[:2]-np.array(arms).T[:2]))
                    assert err < .0001, (name,split,err)
                    summary.append(dict(model=name,pattern="split" if split else "single",
                                        psi_mV=delta[0],pH=delta[1]/Z,dp_mV=contrasts[-1],
                                        max_component_error_mV=err))
            controls.append(dict(model=name,initial_q=initial,edge_fraction=edge,
                                 single_mV=contrasts[0],split_mV=contrasts[1],
                                 fragmentation_mV=contrasts[0]-contrasts[1]))
    save(prefix+"endpoints",raw)
    save(prefix+"command_log",commands)
    save(prefix+"reference",summary)
    save(prefix+"controls",controls)
    return np.array([r["dp_mV"] for r in summary]).reshape(-1,2)[:3]


def screen(design):
    n,g,t = design
    # Same 3-pulse designs over a range of kinetics, then more and shorter pulses.
    trials = [(n,g,t),(6,.045,t),(12,.035,t),(18,.025,t),(3,.09,.15)]
    records = []
    for label,F in [("bistable",42.),("fold_matched",F_MATCH)]:
        for lo,hi in [(.004,.02),(.02,.1),(.1,.5)]:
            tau = np.geomspace(lo,hi,19)
            if lo==.02: tau = np.unique(np.r_[tau,.05])
            if hi!=.5: tau = tau[:-1]
            par = (MID,3.,tau,F)
            for num,interval,duration in trials:
                out = []
                for split in [False,True]:
                    q = pretreat(num,interval,duration,split,par,resolution=18)
                    out.append(gap(recover(q,par,steps=max(100,int(.05/lo*25)))))
                for v,a,b in zip(tau,*out):
                    records.append(dict(model=label,tau=v,pulses=num,interval=interval,on_time=duration,
                                        single_mV=a,split_mV=b,fragmentation_mV=a-b))
    save("timescales",records)


def robustness(design,centres,prefix="",seed=SEED):
    rng = np.random.default_rng(seed)
    N = 1000
    def u(radius):
        return rng.uniform(-radius,radius,N)
    n,g,t = design
    plant = PLANT[:,None]*(1+rng.uniform(-.05,.05,(5,N)))
    amplitude,offset = 32.5+u(2),u(1.)
    interval,duration,hold = g*(1+u(.1)),t*(1+u(.1)),HOLD*(1+u(.1))
    c = MID+u(2.)
    tau_mult,scale_mult,feedback_mult = 1+u(.25),1+u(.1),1+u(.1)
    pars = dict(relay=(c,17.5+u(2.),0.,0.),lag=(c,6*scale_mult,.4*tau_mult,0.),
                bistable=(c,3*scale_mult,.05*tau_mult,42*feedback_mult))
    meta = []
    for i in range(N):
        meta.append(dict(draw=i,amplitude=amplitude[i],offset=offset[i],interval=interval[i],
                         duration=duration[i],hold=hold[i],centre=c[i],tau_multiplier=tau_mult[i],
                         scale_multiplier=scale_mult[i],feedback_multiplier=feedback_mult[i],
                         relay_half_width=pars["relay"][1][i],
                         **dict(zip(("tx","ty","leak","atp","gain"),plant[:,i]))))
    save(prefix+"draws",meta)
    rows,metrics = [],[]
    sd = np.hypot(2.,.02*Z)
    for truth,(name,par) in enumerate(pars.items()):
        contrasts = []
        for split in [False,True]:
            q = pretreat(n,interval,duration,split,par,amplitude,hold,offset,resolution=16)
            z = recover(q,par,plant,x=135.+offset,steps=100)
            contrasts.append(gap(z))
        v = np.column_stack(contrasts)
        for i,(a,b) in enumerate(v):
            rows.append(dict(draw=i,model=name,single_mV=a,split_mV=b,fragmentation_mV=a-b))
        for pairs in [0,1,4,8,16,32]:
            obs = v if not pairs else v+rng.normal(size=v.shape)*sd*np.sqrt(2/pairs)
            labels = np.argmin(np.sum((obs[:,None,:]-centres[None,:,:])**2,axis=2),axis=1)
            metrics.append(dict(truth=name,pairs_per_pattern=pairs,correct=int(sum(labels==truth)),
                                **dict(zip(MODELS,np.bincount(labels,minlength=3)))))
    save(prefix+"sensitivity",rows)
    save(prefix+"noise",metrics)
    print(prefix,"Correct over 1000 draws at 0, 1, 4, 8, 16, 32 pairs",
          [r["correct"] for r in metrics],flush=True)


if __name__=="__main__":
    d = selected()
    means = validate(d)
    print(means,flush=True)
    robustness(d,means)
    screen(d)
    revised = (6,.045,.06)
    revised_means = validate(revised,"six_")
    # Independent draws after the initial three-pulse design proved fragile.
    robustness(revised,revised_means,"six_",SEED+1)
    robustness(d,means,"three_new_",SEED+1)
