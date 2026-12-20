"""Vary only the common hold after identical, unshifted preparation pulses."""
from pathlib import Path
import csv, sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'convergence'))
import two_state as m
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

def trial(D,method):
    g=.22+.82*D
    beta=1.05
    mid=(g-m.g)*m.c/m.K
    d,r=m.fold(beta,g)
    def step(z,u,t):
        sol=solve_ivp(lambda t,y:m.rhs(y,beta,u,load=g),(0,t),z,method=method,
                      rtol=2e-11,atol=2e-12)
        assert sol.success
        m.physical(sol.y,beta,u)
        return sol.y[:,-1]
    prepared=np.array([step(step(m.base,u,5),-u,5) for u in [-8.,8.]])
    cases=[('zero',0.),('centre',mid),('below',mid-.020),('above',mid+.020)]
    for name,u in cases:
        ends=np.array([step(z,u,5000.) for z in prepared])
        gap=abs(np.diff(ends.sum(1)).item())
        cuts=[0,m.c-d,m.c+d,m.V] if d else [0,m.V]
        fun=lambda p:m.bias(p,beta,g)-u
        roots=np.array([brentq(fun,a,b) for a,b in zip(cuts,cuts[1:]) if fun(a)*fun(b)<0])
        assert len(roots)==(3 if abs(u-mid)<r else 1)
        assert np.max(abs(ends-roots[[-1,0],None]*m.a))<1e-6
        assert abs(gap-np.ptp(roots))<1e-6
        yield dict(D=D,method=method,hold=name,drive=u,centre=mid,width=2*r,
                   roots=len(roots),release_A=prepared[0].sum(),release_B=prepared[1].sum(),
                   end_A=ends[0].sum(),end_B=ends[1].sum(),gap=gap)

def main():
    rows=[r for D in [.65,.75,.85] for method in ['LSODA','Radau'] for r in trial(D,method)]
    for i in (0,8,16):
        for a,b in zip(rows[i:i+4],rows[i+4:i+8]):
            assert a['hold']==b['hold']
            for k in ['release_A','release_B','end_A','end_B','gap']:
                assert abs(a[k]-b[k])<1e-6
    assert 3.806<rows[9]['gap']<3.808 and rows[8]['gap']<1e-6
    assert all(r['gap']<1e-6 for r in rows[16:])
    with (here/'recovery.csv').open('w',encoding='utf8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print('24 comparisons passed. Critical load',.65+m.K*.05/.82)

if __name__=='__main__':main()
