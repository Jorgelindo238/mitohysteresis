"""Common periodic load following a common-start order challenge."""
from two_state import *
def follow(b,reduced,method,z0=None,N=160):
    # Replay the demand coordinate of the legacy schedule only, with u fixed at 0.
    schedule=[(.25,.46,.46),(.15,.72,.72),(.4,.64,.74),(.1,.41 if reduced else .82,.41 if reduced else .82),(.1,.82,.82)]
    rows=[]
    z=np.array(pair(b,method=method)) if z0 is None else z0.copy()
    for n in range(1,N+1):
        start=z.copy()
        for T,D0,D1 in schedule:
            def fun(t,v):
                load=.22+.82*(D0+(D1-D0)*t/T)
                return [*rhs(v[:2],b,0,load=load),*rhs(v[2:],b,0,load=load)]
            v=solve_ivp(fun,(0,T),z.ravel(),rtol=2e-10,atol=2e-11,method=method)
            assert v.success
            for t in (v.y[:2],v.y[2:]):physical(t,b,0)
            z=v.y[:,-1].reshape(2,2)
        rows.append(dict(beta=b,early_M=.41 if reduced else .82,method=method,n=n,
                    x1=z[0,0],x2=z[1,0],p1=sum(z[0]),p2=sum(z[1]),drift=np.max(abs(z-start)),**diagnostics(*z)))
    return rows
if __name__=='__main__':
    rows=[r for b in [.9,1.05,1.35] for red in [False,True] for method in ['LSODA','DOP853'] for r in follow(b,red,method)]
    save('cycle',rows)
    for row in rows[159::320]:print(row['beta'],row['early_M'],row['dp'],row['drift'])
