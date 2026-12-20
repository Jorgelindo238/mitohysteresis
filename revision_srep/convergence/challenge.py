from two_state import *
def load_pair(D,centered,method='LSODA',times=tau,frac=f):
    b=1.05
    load=.22+.82*D
    adjust=(load-g)*c/K if centered else 0.
    def step(z,u,T):
        def field(t,q):
            return np.array(rhs(q,b,u+adjust,frac,load))*tau/times
        sol=solve_ivp(field,(0,T),z,rtol=2e-11,atol=2e-12,method=method)
        assert sol.success
        physical(sol.y,b,u+adjust)
        return sol.y[:,-1]
    start=c*np.array([frac,1-frac])
    q=[step(step(start,i,5),-i,5) for i in [-8.,8.]]
    ends=[step(z,0.,5000.) for z in q]
    return dict(D=D,centred=int(centered),bias=adjust,ratio=times[1]/times[0],f=frac,method=method,
                first=sum(ends[0]),second=sum(ends[1]),**diagnostics(*ends))
if __name__=='__main__':
    rows=[load_pair(D,k,method,tau*np.array([1.,t]),frac)
          for D in [.65,.75,.85] for k in [False,True] for method in ['LSODA','Radau']
          for t,frac in [(1.,f),(.37,.7),(2.,.9)]]
    save('challenge',rows)
    print([(r['D'],r['centred'],r['dp']) for r in rows[::6]])
