"""Seconds instead of forcing cycles, from published storage and conductance values.

Order-of-magnitude inputs (isolated mitochondria):
  electrical energy about 7 uJ/mg (Wojtczak et al. 1986), 180 mV assumed here
  proton conductance 0.3 nmol H+/min/mg/mV (Heaton and Nicholls 1976, rat liver)
  matrix buffering at pH 8.4 and 6.6 is 19 and 36 nmol H+/pH unit/mg (Beavis 1989)
  These bounds are pH-specific. Fixed external pH and common conductance are assumptions.
The model keeps its own law. Only the two storage times change.
"""
from forms import m,g,J0,save
import numpy as np
from scipy.integrate import solve_ivp
F=96485.33212
cap=2*7e-6/.18**2/F*1e9/1e3          # nmol H+ per mV per mg
cond=.3/60                           # nmol H+ per s per mV per mg
tau_e=cap/cond
tau_c=[b/58.8/cond for b in (19.,36.)]   # 58.8 mV per pH unit at 23 C, the temperature of the conductance
# The leak coefficient 0.22 is matched to the measured conductance, so tau = 0.22 * storage/conductance.
UNIT=.22
def switches(T,te,tc,beta,D,kick):
    """Start on one stable branch, apply kick for T, restore the midpoint. Did the branch change?"""
    G=g(D);mid=(G-m.g)*m.c/m.K
    def leg(z,u,t):
        def rhs(_,v):
            j=J0(v[0]+v[1],beta)+m.K*u
            return (m.f*j-G*v[0])/te,((1-m.f)*j-G*v[1])/tc
        sol=solve_ivp(rhs,(0,t),z,method='LSODA',rtol=1e-9,atol=1e-10)
        assert sol.success
        return sol.y[:,-1]
    lim=lambda q:m.bias(m.c+q,beta,G)-mid
    from scipy.optimize import brentq
    d=m.fold(beta,G)[0]
    p=m.c-np.sign(kick)*brentq(lim,d,60)
    z=leg(np.array([m.f*p,(1-m.f)*p]),mid+kick,T)
    return (leg(z,mid,4000*tc).sum()-m.c)*np.sign(kick)>0
def slowest(te,tc,beta,D):
    """Slow relaxation time at the two stable equilibria for the midpoint drive."""
    from scipy.optimize import brentq
    G=g(D);mid=(G-m.g)*m.c/m.K;d=m.fold(beta,G)[0]
    q=brentq(lambda x:m.bias(m.c+x,beta,G)-mid,d,60);out=[]
    for p in (m.c-q,m.c+q):
        s=(J0(p+1e-4,beta)-J0(p-1e-4,beta))/2e-4
        jac=np.array([[(m.f*s-G)/te,m.f*s/te],[(1-m.f)*s/tc,((1-m.f)*s-G)/tc]])
        out.append(-1/np.linalg.eigvals(jac).real.max())
    return max(out)
def shortest(te,tc,beta,D,kick):
    lo,hi=.01*te,200*tc
    assert switches(hi,te,tc,beta,D,kick) and not switches(lo,te,tc,beta,D,kick)
    while hi/lo>1.01:
        T=(lo*hi)**.5
        lo,hi=(lo,T) if switches(T,te,tc,beta,D,kick) else (T,hi)
    return hi
if __name__=='__main__':
    rows=[]
    for name,te,tc,unit in [('model',2.,5.4,'normalized')]+[(f'buffering {b}',UNIT*tau_e,UNIT*t,'s') for b,t in zip((19,36),tau_c)]:
        for beta in (1.05,1.35):
            for D in (.65,.75):
                rows.append(dict(case=name,unit=unit,storage_electrical=te/UNIT if unit=='s' else te,
                                 storage_chemical=tc/UNIT if unit=='s' else tc,ratio=tc/te,beta=beta,D=D,
                                 shortest_up=shortest(te,tc,beta,D,8.),shortest_down=shortest(te,tc,beta,D,-8.),
                                 slow_relaxation=slowest(te,tc,beta,D)))
    save('physical',rows)
