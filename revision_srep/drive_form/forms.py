"""How drive, load and feedback placement decide whether load removes bistability.

Extends convergence/two_state.py. Synthetic calculations only. Potentials in mV.

Equilibria of the two-coordinate model satisfy J(p) = R(p).
  additive drive u      J = J0(p) + K u   u(p) = [R(p) - J0(p)] / K
  capacity drive s      J = s J0(p)       s(p) = R(p) / J0(p)
Folds are interior extrema of these curves. With ohmic return R = g p the first
curve loses its folds at g = max J0'(p). The second scales with g, so its folds
stay at fixed p at every load.
"""
from pathlib import Path
import csv, sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'convergence'))
import two_state as m

LEAK,ATP=.22,.82
def g(D):return LEAK+ATP*D
def J0(p,b):return m.A*(1-p/m.V)+m.K*b*m.w*np.tanh((p-m.c)/m.w)
def dJ0(p,b):return -m.A/m.V+m.K*b/np.cosh((p-m.c)/m.w)**2
# ATP-linked return: ohmic, or a Hill curve matched to the ohmic flux at p = c for each D.
def atp(p,D,form):
    if form is None:return ATP*D*p
    half,n=form
    h=lambda x:x**n/(x**n+half**n)
    return ATP*D*m.c*h(p)/h(m.c)
def ret(p,D,form=None):return LEAK*p+atp(p,D,form)
def additive(p,b,D,form=None):return (ret(p,D,form)-J0(p,b))/m.K
def capacity(p,b,D,form=None):return ret(p,D,form)/J0(p,b)
def partial(p,b,D,form=None):
    """Capacity scaling the linear source term only. The feedback term stays fixed."""
    lin=m.A*(1-p/m.V)
    return (ret(p,D,form)-(J0(p,b)-lin))/lin
def return_capacity(p,b,D,form=None):
    """Capacity scaling the whole source when the feedback sits in the return pathway (u = 0)."""
    extra=m.K*b*m.w*(1-np.tanh((p-m.c)/m.w))
    return (ret(p,D,form)+extra)/(m.A*(1-p/m.V)+m.K*b*m.w)
GRID=np.linspace(100.,235.,270001)
def folds(curve,b,D,form=None,p=GRID):
    y=curve(p,b,D,form)
    s=np.sign(np.diff(y))
    i=np.flatnonzero(s[1:]*s[:-1]<0)+1
    return p[i],y[i]
def width(curve,b,D,form=None):
    q,y=folds(curve,b,D,form)
    if len(q)<2:return 0.
    assert len(q)==2
    return abs(y[0]-y[1])

# Dynamics. kind 'additive' and 'capacity' keep the feedback in the source.
# kind 'return' moves it to a conductance that opens on depolarisation.
def fluxes(p,b,D,v,kind):
    if kind=='additive':return J0(p,b)+m.K*v,g(D)*p
    if kind=='capacity':return v*J0(p,b),g(D)*p
    if kind=='return':
        return m.A*(1-p/m.V)+m.K*(v+b*m.w),g(D)*p+m.K*b*m.w*(1-np.tanh((p-m.c)/m.w))
    raise ValueError(kind)
def flow(z,b,D,v,T,kind,method='LSODA'):
    def rhs(t,q):
        p=q[0]+q[1]
        j,r=fluxes(p,b,D,v,kind)
        return (m.f*j-r*q[0]/p)/m.tau[0],((1-m.f)*j-r*q[1]/p)/m.tau[1]
    sol=solve_ivp(rhs,(0,T),z,method=method,rtol=2e-11,atol=2e-12)
    assert sol.success
    p=sol.y.sum(0)
    j,r=fluxes(p,b,D,v,kind)
    assert sol.y.min()>0 and p.max()<m.V and np.min(j)>0 and np.min(r)>0
    return sol.y[:,-1]
def pair(b,D,kind,method='LSODA',T=5000):
    """Opposite pulse orders around the load-specific centre, then a common hold there."""
    if kind=='capacity':
        mid=capacity(m.c,b,D)
        q=8*m.K/(m.g*m.c)              # same flux step at p = c, D = D0 as +/-8 mV
        lo,hi=mid*(1-q),mid*(1+q)
    else:
        mid=(g(D)-m.g)*m.c/m.K
        lo,hi=mid-8,mid+8
    ends=[]
    for a,c in [(lo,hi),(hi,lo)]:
        z=flow(m.base,b,D,a,5,kind,method)
        z=flow(z,b,D,c,5,kind,method)
        ends.append(flow(z,b,D,mid,T,kind,method))
    return mid,ends
def save(name,rows):
    with (here/(name+'.csv')).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)

SATURABLE=[(100.,4),(120.,6),(172.5,1),(140.,8),(172.5,6)]
def critical():
    """Largest load with folds, by bisection on D. An empty load means folds at every D up to 20."""
    rows=[]
    for name,curve in [('additive',additive),('capacity',capacity),('partial',partial),('return_capacity',return_capacity)]:
        for b in [1.05,1.15,1.35]:
            lo,hi=.3,20.
            if width(curve,b,hi)>0:D=''
            else:
                assert width(curve,b,lo)>0
                while hi-lo>1e-5:
                    mid=(lo+hi)/2
                    lo,hi=(mid,hi) if width(curve,b,mid)>0 else (lo,mid)
                D=lo
            rows.append(dict(drive=name,beta=b,critical_D=D))
    for form in [(172.5,1),(120.,6),(140.,8)]:
        lo,hi=.4,4.
        assert width(additive,1.05,lo,form)>0 and width(additive,1.05,hi,form)==0
        while hi-lo>1e-4:
            mid=(lo+hi)/2
            lo,hi=(mid,hi) if width(additive,1.05,mid,form)>0 else (lo,mid)
        rows.append(dict(drive=f'additive, Hill {form[1]} at {form[0]:g} mV',beta=1.05,critical_D=lo))
    return rows
def basins(n=19):
    """Final branch from a grid of starts under the two feedback placements, at the central drive."""
    rows=[]
    for b in [1.05,1.35]:
        changed=total=0
        for x in np.linspace(100,170,n):
            for y in np.linspace(5,65,n):
                if x+y>232:continue
                e=[flow([x,y],b,.65,0.,1000,k).sum() for k in ('additive','return')]
                total+=1;changed+=(e[0]-m.c)*(e[1]-m.c)<0
        rows.append(dict(beta=b,starts=total,changed_branch=changed))
    return rows
def tables():
    rows=[]
    for b in [1.05,1.35]:
        for D in [.5,.65,.75,.85,1.,1.5,2.]:
            q,y=folds(capacity,b,D)
            rows.append(dict(beta=b,D=D,additive_width_mV=width(additive,b,D),capacity_low=min(y),
                             capacity_high=max(y),capacity_relative_width=(max(y)-min(y))/np.mean(y),
                             partial_relative_width=width(partial,b,D)/partial(m.c,b,D),
                             fold_p_low=min(q),fold_p_high=max(q)))
    save('widths',rows)
    rows=[]
    for form in [None]+SATURABLE:
        for b in [1.05,1.35]:
            for D in [.45,.65,.85,1.2,2.]:
                rows.append(dict(half_mV='' if form is None else form[0],hill='' if form is None else form[1],
                                 beta=b,D=D,additive_width_mV=width(additive,b,D,form),
                                 capacity_relative_width=width(capacity,b,D,form)/capacity(m.c,b,D,form)))
    save('saturable',rows)
    rows=[]
    for kind in ['additive','capacity','return']:
        for b in [1.05,1.35]:
            for D in [.65,.75,.85]:
                mid,(x,y)=pair(b,D,kind)
                rows.append(dict(kind=kind,beta=b,D=D,input=mid,p_low=min(x.sum(),y.sum()),
                                 p_high=max(x.sum(),y.sum()),gap_mV=abs(x.sum()-y.sum()),
                                 electrical_fraction=x[0]/x.sum()))
    save('histories',rows)
    save('critical',critical())
    save('basins',basins())
if __name__=='__main__':tables()
