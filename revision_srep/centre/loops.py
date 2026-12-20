"""Continuous triangular drive. Quadrature is applied to solver outputs only."""
from test_centre import (here, np, m, source, drive, frozen, solve_ivp, write,
                         equilibria, brentq, intervals, o, col)
from scipy.integrate import simpson

def sweep(b,h,T,solver='LSODA'):
    u0=h-m.c
    # Initial point is the unique equilibrium at the lower end of the sweep.
    z=m.a*equilibria(b,h,-8)[0][0]
    rows=[]
    for cycle in range(1,4):
        start=z.copy()
        area=0.
        for sign in [1,-1]:
            def rhs(t,z):
                u=sign*(16*t/T-8)
                return (m.a*source(z.sum(),b,h,u)-m.g*z)/m.tau
            sol=solve_ivp(rhs,(0,T),z,rtol=2e-10,atol=2e-11,method=solver,max_step=T/150)
            assert sol.success and sol.y.shape[0]==2 and sol.y.min()>0
            v=sol.y.sum(axis=0)
            u=sign*(16*sol.t/T-8)
            assert v.max()<m.V and source(v,b,h,u).min()>0
            area+=simpson(v-h,x=u)
            z=sol.y[:,-1]
        rows.append(dict(beta=b,h=h,T=T,cycle=cycle,area=abs(area),closure=max(abs(start-z)),
             limit=m.limit(b) if abs(u0)+m.fold(b)[1]<8 else 0.))
    return rows

if __name__=='__main__':
    k,n=frozen('free')[-2:]
    target=m.c+drive(500.,8.,k,n)
    sd=col('sd_oxygen')
    for pairs in [[(i,i+1) for i in range(8)],[(i,i+1) for i in range(6)],
        [(i,j) for i in range(9) for j in range(i+1,9) if o[j]-o[i]>sd[i]+sd[j]]]:
        (l,r),=intervals(1.,pairs)
        assert l<m.c-8 and r>m.c+8
    rows=[]
    for b,h in [(.75,target),(1.35,target),(1.35,145.51)]:
        for T in [100.,1e3,1e4,1e5,1e6]:
            series=sweep(b,h,T)
            assert abs(series[-1]['area']-series[-2]['area'])<1e-4
            rows.extend(series)
            print(series[-1])
        assert abs(rows[-1]['area']-rows[-1]['limit'])<.25
    write('loops',rows)
    zones=[]
    for b in [1.05,1.35]:
        for h in [167.5,target]:
            def at(u):return brentq(lambda z:drive(z,8,k,n)-u,0,2000)
            r=m.fold(b)[1]
            zones.append(dict(beta=b,h=h,left_u=h-m.c-r,right_u=h-m.c+r,
                from_uM=at(h-m.c+r),to_uM=at(h-m.c-r)))
    write('zones',zones)
