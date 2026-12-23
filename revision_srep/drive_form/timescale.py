"""Rescale both storage times under cell-cycle forcing. One cycle is one forcing period.

(a) relay switches per cycle at a threshold width of 35 mV, using the shared source model
(b) the gap after 160 cycles between the two histories of Supplementary Fig. S7 at beta = 1.35 and u = 0
"""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.integrate import solve_ivp
from forms import m,g,J0,save
SCALES=[1.,.5,.2,.1,.05,.02,.01]
SEG=[(0,.25,.72,.72,.46,.46),(.25,.4,1.,1.,.72,.72),(.4,.8,.72,.32,.64,.74),(.8,1.,.12,.12,.82,.82)]
def relay(scale,cycles=30):
    """Event-resolved. Within a fixed command the balances are linear in the two coordinates."""
    z=np.array([126.074889,.599956805*61.522]);q=1;counts=[];duty=[]
    for n in range(cycles):
        k=0;on=0.
        for a,b,s0,s1,d0,d1 in SEG:
            t=a
            while t<b-1e-13:
                def rhs(x,v,q=q):
                    r=(x-a)/(b-a);s=s0+r*(s1-s0);G=g(d0+r*(d1-d0));p=v[0]+v[1]
                    j=1000*(.05+.95*q*(1+.5*s))*max(0.,1-p/240.)
                    return (.78*j-G*v[0])/(2*scale),(.22*j-G*v[1])/(5.4*scale)
                target=190. if q else 155.
                hit=lambda x,v:v[0]+v[1]-target
                hit.terminal=True;hit.direction=1 if q else -1
                sol=solve_ivp(rhs,(t,b),z,method='LSODA',rtol=1e-9,atol=1e-9,events=hit,max_step=.2*scale)
                assert sol.success
                on+=q*(sol.t[-1]-t);t=sol.t[-1];z=sol.y[:,-1]
                if sol.status==1:q=1-q;k+=1
        counts.append(k);duty.append(on)
    half=cycles//2
    return dict(test='relay',tau_psi=2*scale,tau_H=5.4*scale,value=np.mean(counts[half:]),duty=np.mean(duty[half:]),largest_coordinate_gap='')
def periodic(scale,ratio=2.7):
    te,tc=5.4*scale/ratio,5.4*scale
    def leg(z,T,d0,d1,u):
        def rhs(t,v):
            G=g(d0+(d1-d0)*t/T);j=J0(v[0]+v[1],1.35)+m.K*u
            return (m.f*j-G*v[0])/te,((1-m.f)*j-G*v[1])/tc
        return solve_ivp(rhs,(0,T),z,method='LSODA',rtol=2e-10,atol=2e-11).y[:,-1]
    z=[leg(leg(m.base,5*scale,.65,.65,s),5*scale,.65,.65,-s) for s in (-8.,8.)]
    for n in range(160):
        for a,b,_,_,d0,d1 in SEG:z=[leg(v,b-a,d0,d1,0.) for v in z]
    return dict(test='periodic',tau_psi=te,tau_H=tc,value=abs(z[0].sum()-z[1].sum()),duty='',largest_coordinate_gap=abs(z[0]-z[1]).max())
def job(x):return (relay if x[0]=='relay' else periodic)(*x[1:])
def tables():
    jobs=[('relay',s) for s in SCALES]+[('periodic',s) for s in sorted(SCALES+[.4,.3,.25],reverse=True)]
    # Derived storage ratios (72 and 137), at the reference chemical time, tenfold shorter, and for a 24 h cycle.
    jobs+=[('periodic',s,r) for r,h in ((72.2,64.6),(136.7,122.4)) for s in (1.,.1,.22*h/86400/5.4)]
    with ProcessPoolExecutor(6) as ex:rows=list(ex.map(job,jobs))
    save('timescale',rows)
    return rows
if __name__=='__main__':
    for r in tables():print(r)
