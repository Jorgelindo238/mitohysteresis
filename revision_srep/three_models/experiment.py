"""Synthetic common-start pulse fragmentation experiment. Voltages in mV."""
from pathlib import Path
import csv
import json
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import expit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from src.electrochemical_hysteresis import ElectrochemicalParameters, derivatives

P = ElectrochemicalParameters()
Z = 1000*P.z_t_v_per_ph
X0 = np.array([135., 37.5, 1.])
PLANT = np.array([2., 5.4, .22, .82, .5])
MID = 172.5
HOLD = .4
READ = .05
MODELS = ("relay", "lag", "bistable")
# Parameters in order: centre, sigmoid scale, time constant, feedback.
def folds(f, k):
    q = (1 + np.sqrt(1-4*k/f))/2
    return f*(q-.5) - k*np.log(q/(1-q))

F_MATCH = brentq(lambda f: folds(f, 3)-17.5, 13, 120)
PARAM = {"relay": (MID,17.5,0.,0.), "lag": (MID,6.,.4,0.),
         "bistable": (MID,3.,.05,42.), "fold_matched": (MID,3.,.05,F_MATCH)}
SEED = 260918


def save(name, rows):
    with (HERE / (name+".csv")).open("w", newline="", encoding="utf8") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def schedule(n, gap, duration, split, hold=HOLD):
    """Active flag and length. Both last pulses terminate at the same instant."""
    steps = []
    if split:
        for i in range(n):
            if i: steps.append((False,gap))
            steps.append((True,duration/n))
    else:
        steps.extend([(False,(n-1)*gap),(True,duration)])
    steps.append((False,hold))
    return steps


def target(q, dp, par):
    c,k,tau,f = par
    return expit((c+f*(q-.5)-dp)/k)


def clamp_step(q, dp, dt, par, resolution=10):
    """Vectorized RK4, with exact relay and exponential lag updates."""
    c,k,tau,f = par
    if np.all(tau == 0):
        return np.where(dp >= c+k, 0., np.where(dp <= c-k, 1., q))
    if np.all(f == 0):
        v = target(q,dp,par)
        return v+(q-v)*np.exp(-dt/tau)
    count = max(1,int(np.ceil(np.max(dt/tau)*resolution)))
    h = dt/tau/count
    def rhs(v):
        return target(v,dp,par)-v
    for _ in range(count):
        a = rhs(q)
        b = rhs(q+h*a/2)
        d = rhs(q+h*b/2)
        e = rhs(q+h*d)
        q = q+h*(a+2*b+2*d+e)/6
    return q


def pretreat(n,gap,duration,split,par,amp=32.5,hold=HOLD,offset=0.,q0=1.,resolution=10):
    # Axis 0 indexes low and high preparations. All other axes broadcast.
    q = q0
    for active,dt in schedule(n,gap,duration,split,hold):
        dp = MID+offset+np.array([[-1.],[1.]])*(amp if active else 0.)
        q = clamp_step(q,dp,dt,par,resolution)
    return q


def recover(q,par,plant=PLANT,x=135.,y=37.5,read=READ,steps=50):
    """Free voltage recovery under common forcing. Relay must remain inside band."""
    c,k,tau,f = par
    tx,ty,leak,atp,gain = plant
    g = leak+atp*.65
    relay = np.all(tau == 0)
    z = np.stack(np.broadcast_arrays(x,y,q))
    def rhs(v):
        a,b,u = v
        dp = a+b
        if relay:
            assert np.all(np.abs(dp-c)<k)
            dq = np.zeros_like(u)
        else:
            dq = (target(u,dp,par)-u)/tau
        pump = 1000*(.05+.95*u*(1+.6*gain))*(1-dp/240)
        return np.stack([(.78*pump-g*a)/tx,(.22*pump-g*b)/ty,dq])
    h = read/steps
    for _ in range(steps):
        a = rhs(z)
        b = rhs(z+h*a/2)
        d = rhs(z+h*b/2)
        e = rhs(z+h*d)
        z = z+h*(a+2*b+2*d+e)/6
    assert np.all(np.isfinite(z)) and np.all((z[2]>=0)&(z[2]<=1))
    return z


def gap(z):
    return z[0,0]+z[1,0]-z[0,1]-z[1,1]


def exact_free(state, par, row, step=.002):
    """Independent DOP853, original project balances, event localization."""
    duration,s0,s1,d0,d1,pump = row
    c,k,tau,f = par
    t = 0.
    state = np.array(state)
    events = []
    def rhs(t,z):
        x,y,q = z
        dx,dy,_ = derivatives(x/1000,y/Z,q,s0+(s1-s0)*t/duration,
                              d0+(d1-d0)*t/duration,P,pump_scale=pump)
        return [1000*dx,Z*dy,(target(q,x+y,par)-q)/tau if tau else 0.]
    while t < duration-1e-14:
        q = state[2]
        def guard(t,z):
            return z[0]+z[1]-(c+k if q==1 else c-k)
        guard.direction = 1 if q==1 else -1
        guard.terminal = True
        s = solve_ivp(rhs,(t,duration),state,method="DOP853",events=guard if not tau else None,
                      max_step=step,rtol=2e-12,atol=2e-13)
        assert s.success
        state = s.y[:,-1].copy()
        t = s.t[-1]
        if s.status==1:
            events.append(t)
            state[2] = 1-q
    return state,events


def common_replay():
    a,b,match = json.loads((HERE.parent/"history/paired_protocols.json").read_text())["equal_two_inputs"]
    records = []
    for name,par in PARAM.items():
        for arm,seq in zip("AB",[a,b]):
            z = X0.copy()
            t = 0.
            for row in seq:
                z,events = exact_free(z,par,row)
                t += row[0]
                records.append(dict(model=name,arm=arm,phase=round(t,10),psi_mV=z[0],
                                pH=z[1]/Z,dp_mV=z[0]+z[1],q=z[2],switches=" ".join(
                                    str(t-row[0]+e) for e in events)))
    save("free_replay",records)
    at = lambda m,a,t: next(r for r in records if r["arm"]==a and r["model"]==m and r["phase"]==t)
    results = []
    for m in PARAM:
        def diff(t,key):
            return at(m,"A",t)[key]-at(m,"B",t)[key]
        results.append(dict(model=m,psi_gap_at_match_mV=diff(match,"psi_mV"),
                            pH_gap_at_match=diff(match,"pH"),dp_gap_at_match_mV=diff(match,"dp_mV"),
                            dp_gap_at_080_mV=diff(.8,"dp_mV")))
    assert abs(results[0]["dp_gap_at_080_mV"]-6.165391)<1e-6
    save("free_summary",results)


def select():
    # Maximize separation across two smooth feedback strengths at nominal tau.
    # Pick the smallest pulse count with >= 95% of the best margin, then shortest protocol.
    trials = [(n,g,t) for n in (2,3,4,5,6,8,10,12) for g in (.015,.025,.04,.06,.08)
              for t in (.06,.08,.10) if (n-1)*g+t+HOLD+READ <= 1.0000001]
    data = []
    for n in sorted(set(a for a,b,c in trials)):
        choices = [(b,c) for a,b,c in trials if a==n]
        g,t = np.array(choices).T
        table = {}
        for m,par in PARAM.items():
            for split in [False,True]:
                q = pretreat(n,g,t,split,par)
                table[m,split] = np.broadcast_to(gap(recover(q,par)),g.shape)
        for i,(gi,ti) in enumerate(choices):
            r = dict(pulses=n,gap=gi,total_on=ti,total_time=(n-1)*gi+ti+HOLD+READ)
            for (m,split),v in table.items():
                r[m+("_split" if split else "_single")] = v[i]
            # Both relay and lag must be distinguishable from both smooth bistable examples.
            r["margin_mV"] = min(abs(r[m+"_single"]-r["lag_single"]) for m in ("relay","bistable","fold_matched"))
            for m in ("bistable","fold_matched"):
                r["margin_mV"] = min(r["margin_mV"],abs(r[m+"_split"]-r["relay_split"]),
                                      r[m+"_single"]-r[m+"_split"])
            data.append(r)
    mx = max(r["margin_mV"] for r in data)
    choice = min((r for r in data if r["margin_mV"]>=.95*mx),
                 key=lambda r:(r["pulses"],r["total_time"],-r["margin_mV"]))
    for r in data:
        r["selected"] = int(r is choice)
    save("search",data)
    print("Search",len(data),choice,flush=True)
    return choice["pulses"],choice["gap"],choice["total_on"]


if __name__ == "__main__":
    select()
    common_replay()
