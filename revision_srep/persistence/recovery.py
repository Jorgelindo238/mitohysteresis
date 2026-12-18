"""Pulse, hold and free-recovery tests. Run from the extracted archive root."""
from pathlib import Path
from dataclasses import replace
import csv,sys,copy,json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import expit,ndtr
root=Path(__file__).resolve().parent
R=root.parent
M=R/'three_models'
sys.path[:0]=[str(M),str(R),str(R.parent)]
import experiment as ex
import src.electrochemical_hysteresis as bm
def read(file):
    with file.open(encoding='utf8') as f:return list(csv.DictReader(f))
def save(file,rows):
    with (root/file).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
p=bm.ElectrochemicalParameters()
pair=[bm.simulate_cycle(p,cycles=6,steps_per_cycle=2000,initial_delta_psi=.135,initial_delta_ph=.0375/p.z_t_v_per_ph,initial_relay=q) for q in [0,1]]
gap=abs(pair[1]['delta_p']-pair[0]['delta_p'])*1000
print('Fig5b',max(gap[:2001]),np.argmax(gap[:2001])/2000,max(gap[10000:]))
assert abs(max(gap[:2001])-34.03)<.01
# Scale only the higher of the two prescribed loads, in both orders.
a,b,_=json.loads((R/"history/paired_protocols.json").read_text())["equal_two_inputs"]
rows=[]
for pct in [-2,-1,-.5,-.2,-.1,0,.1,.2,.5,1,2]:
    results=[]
    for hist in [a,b]:
        state=ex.X0.copy()
        seq=[]
        for block in copy.deepcopy(hist[:7]):
            if block[3]>1:
                block[3]*=1+pct/100
                block[4]*=1+pct/100
            state,_=ex.exact_free(state,ex.PARAM['relay'],block)
            seq.append(state.copy())
        results.append(np.array(seq))
    diff=results[0]-results[1]
    rows.append(dict(load_change_pct=pct,qA=results[0][-2,2],qB=results[1][-2,2],gap_psi75=diff[-2,0],gap_pH75=diff[-2,1]/ex.Z,gap_p75=sum(diff[-2,:2]),gap_p80=sum(diff[-1,:2])))
save('free_sensitivity.csv',rows)
print('Noise analytic',[(n,1-ndtr(5*np.sqrt(n)/(2*np.hypot(2,.02*ex.Z)))**5) for n in [1,4,8]])
# Independent piecewise integration. Last two models are illustrative reversible controls.
# Coordinates x=electrical voltage, y=pH contribution in mV, q=command, w=filtered input.
def simulate(kind,split,sign,hold,scale=1,step=.005,tau_relax=20):
    z=np.array([135.,37.5,1.,0.])
    plan=[(False,.225),(True,.060)] if not split else [(i%2==0,.010 if i%2==0 else .045) for i in range(11)]
    for active,duration in plan+[(False,hold),(None,.05)]:
        free=active is None
        imposed=172.5+sign*32.5*bool(active)
        if kind=='relay' and active:z[2]=float(sign<0)
        def rhs(t,z):
            x,y,q,w=z
            v=x+y if free else imposed
            pump=1000*(.05+.95*q*1.3)*max(0.,1-v/240.)
            dx,dy=((.78*pump-.753*x)/2,(.22*pump-.753*y)/5.4) if free else (0.,0.)
            a=(v-172.5)/32.5
            dw=0.
            if kind=='relay':dq=0.
            elif kind in ('lag','bistable','fold_matched'):
                _,k,tau,F=ex.PARAM[kind]
                dq=(expit((F*(q-.5)+172.5-v)/k)-q)/tau
            else:
                if kind=='filtered':
                    dw=(a-w)/.02
                    driver=w
                else: driver=a
                dq=(.5-q)/tau_relax+500*(expit(60*(-driver-.75))*(1-q)-expit(60*(driver-.75))*q)
            return dx,dy,dq,dw
        length=duration*(1 if free else scale)
        if length:
            sol=solve_ivp(rhs,(0,length),z,rtol=2e-10,atol=1e-12,max_step=step if length<2 else .05,method='DOP853')
            assert sol.success
            z=sol.y[:,-1].copy()
            if free and kind=='relay':assert np.max(abs(sol.y[0]+sol.y[1]-172.5))<17.5
    return z[0]+z[1]
def result(kind,h,s=1,step=.005):
    vals=[simulate(kind,sp,-1,h,s,step)-simulate(kind,sp,1,h,s,step) for sp in [False,True]]
    return dict(model=kind,hold_before_scaling=h,scale=s,single=vals[0],split=vals[1],D=vals[0]-vals[1])
out=[]
for kind in ['relay','lag','bistable','fold_matched','instant_driver','filtered']:
    for h in [.04,.1,.2,.4,1,2,4,10,20,40,100]:
        row=result(kind,h)
        if h==.4:
            print('Nominal clamp',row)
            if kind in ex.PARAM:
                ref=[float(x['dp_mV']) for x in read(M/'six_reference.csv') if x['model']==kind]
                assert np.allclose(ref,[row['single'],row['split']],rtol=0,atol=1e-7)
            test=result(kind,h,step=.001)
            assert max(abs(row[j]-test[j]) for j in ('single','split','D'))<1e-6
        out.append(row)
    for s in [.1,.3,3,10]:out.append(result(kind,.4,s))
save('hold_controls.csv',out)
sweep=[]
for tau in [.4,.5,1,2,4,20]:
    for kind in ('instant_driver','filtered'):
        a,b=[simulate(kind,sp,-1,.4,tau_relax=tau)-simulate(kind,sp,1,.4,tau_relax=tau) for sp in [False,True]]
        sweep.append(dict(model=kind,tau_relax=tau,single=a,split=b,D=a-b))
save('relaxation_sweep.csv',sweep)
