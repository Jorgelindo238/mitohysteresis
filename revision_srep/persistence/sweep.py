"""Open-loop triangular clamp. Area is integral q dp on the ascending minus descending branch."""
from pathlib import Path
import numpy as np
import csv
from scipy.special import expit
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import sys
d=Path(__file__).resolve().parent
sys.path.insert(0,str(d.parent/'three_models'))
from experiment import PARAM,F_MATCH
def run(model,L,tight=False):
    if model=='relay':return 35.
    def leg(z,start,end,dt):
        def rhs(s,z):
            q,w,_=z
            p=start+(end-start)*s
            a=(p-172.5)/32.5
            dw=0.
            if model in PARAM:
                _,k,tau,F=PARAM[model]
                dq=(expit((172.5+F*(q-.5)-p)/k)-q)/tau
            else:
                u=a
                if model=='filtered':
                    u=w
                    dw=(a-w)/.02
                dq=(.5-q)/20+500*(expit(-60*(u+.75))*(1-q)-expit(60*(u-.75))*q)
            return [dt*dq,dt*dw,q*(end-start)]
        def jac(s,z):
            q,w,_=z
            p=start+(end-start)*s
            a=(p-172.5)/32.5
            J=np.zeros((3,3))
            J[2,0]=end-start
            if model in PARAM:
                _,k,tau,F=PARAM[model]
                y=expit((172.5+F*(q-.5)-p)/k)
                J[0,0]=dt*(y*(1-y)*F/k-1)/tau
            else:
                u=w if model=='filtered' else a
                x,y=expit(-60*(u+.75)),expit(60*(u-.75))
                J[0,0]=-dt*(1/20+500*(x+y))
                if model=='filtered':
                    J[1,1]=-dt/.02
                    J[0,1]=-dt*30000*(x*(1-x)*(1-q)+y*(1-y)*q)
            return J
        sol=solve_ivp(rhs,(0,1),z,jac=jac,method='Radau',rtol=1e-10 if tight else 1e-8,atol=1e-12 if tight else 1e-10,max_step=.01 if tight else .02)
        assert sol.success and sol.y[0].min()>-1e-8 and sol.y[0].max()<1+1e-8
        return sol.y[:,-1]
    z=leg([1.,0.,0.],140,140,1)
    z=leg(z,140,205,L)
    return leg(z,205,140,L)[2]
def limit(F):
    k=3
    f=lambda q:F*(q-.5)-k*np.log(q/(1-q))
    qf=(1+np.sqrt(1-4*k/F))/2
    h=f(qf)
    # Symmetry: integral of upper minus lower stable q over the coexistence interval.
    qb=brentq(lambda q:f(q)+h,qf,1-1e-14,xtol=1e-15)
    H=lambda q:F*q*q/2+k*np.log(1-q)
    return 2*(H(qf)-H(qb))-2*h
rows=[]
for name in ('relay','lag','bistable','fold_matched','instant_driver','filtered'):
    ref=limit(PARAM[name][3]) if name in ('bistable','fold_matched') else 35. if name=='relay' else 0.
    for L in (1,3,10,30,100,300,1000,3000,10000):
        a=run(name,L)
        alt=run(name,L,True) if L in (1,100,10000) else None
        assert alt is None or abs(a-alt)<1e-5
        rows.append(dict(model=name,cycles_each_way=L,area_mV=a,static_limit_mV=ref,refinement_error_mV=abs(alt-a) if alt is not None else ''))
    print(name,rows[-9]['area_mV'],rows[-5]['area_mV'],rows[-1]['area_mV'],ref,flush=True)
with (d/'sweep.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
