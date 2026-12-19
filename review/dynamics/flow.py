"""Independent phase-local Taylor propagator for the unclipped interior.
Time in cycles, x = positive electrical mV, y = chemical contribution in mV.
The two within-mode equations are affine in state with affine time coefficients.
"""
from math import isfinite
from reintegrate import X0, ElectrochemicalParameters
P=ElectrochemicalParameters()
Z=1000*P.z_t_v_per_ph
START=(1000*X0[0],Z*X0[1],X0[2])

def field(q,source,load):
    a=1000*(.05+.95*q*(1+.5*source))
    return a,.22+.82*load

def coefficients(x,y,a,g,da,dg,n):
    # Series in local time. State coefficients in mV, source in mV per cycle.
    X=[x];Y=[y]
    u=v=0.
    for k in range(n):
        pressure=(1. if k==0 else 0.)-(x+y)/240.
        pump=a*pressure+da*((1. if k==1 else 0.)-(u+v)/240.) if k else a*pressure
        u,x=x,(.78*pump-g*x-dg*u)/(2*(k+1))
        v,y=y,(.22*pump-g*y-dg*v)/(5.4*(k+1))
        X.append(x);Y.append(y)
    return X,Y

def value(A,h):
    s=0.
    for c in reversed(A):s=s*h+c
    return s

def root(X,Y,h,guard,direction):
    c=[x+y for x,y in zip(X,Y)]
    c[0]-=guard
    dc=[i*c[i] for i in range(1,len(c))]
    l,r=0.,h
    t=h/2
    for _ in range(60):
        f=value(c,t)
        if abs(f)<1.e-14 or r-l<1.e-15:break
        if f*direction>0:r=t
        else:l=t
        slope=value(dc,t)
        u=t-f/slope if slope else -1.
        t=u if l<u<r else (l+r)/2
    assert abs(value(c,t))<1e-10 and value(dc,t)*direction>0
    return t,value(dc,t)

def cycle(state,width,load,step=.1,n=18):
    x,y,q=state
    fraction = {'nominal': 1., 'reduced': .5}[load] if isinstance(load, str) else load
    early = .82 * fraction
    means=[0.,0.]
    ev=[]; slope=1.e6; margin=1.e6
    # Divide at both comparison windows and every forcing discontinuity.
    for left,right,S,D,s,d,window in (
        (0.,.25,.72,.46,0.,0.,-1),(.25,.4,1.,.72,0.,0.,-1),
        (.4,.7,.72,.64,-1.,.25,-1),(.7,.8,.42,.715,-1.,.25,0),
        (.8,.9,.12,early,0.,0.,1),(.9,1.,.12,.82,0.,0.,-1)):
        t=left
        while t<right-1.e-15:
            h=min(step,right-t)
            a,g=field(q,S+s*(t-left),D+d*(t-left))
            X,Y=coefficients(x,y,a,g,475*q*s,.82*d,n)
            sign=2*q-1
            guard=172.5+sign*width/2
            u,v=value(X,h),value(Y,h)
            # Bound the derivative variation on the entire Taylor step.
            # Halve until crossing is monotone or all points stay inside.
            while True:
                bound=sum(abs(X[i]+Y[i])*i*h**(i-1) for i in range(2,n+1))
                initial=sign*(X[1]+Y[1])
                if initial>bound or sign*(x+y-guard)+h*max(0,initial+bound)<-1e-11:break
                h*=.5
                assert h>1e-12
                u,v=value(X,h),value(Y,h)
            if sign*(u+v-guard)>=0:
                h,speed=root(X,Y,h,guard,sign)
                u,v=value(X,h),value(Y,h)
                slope=min(slope,abs(speed))
                ev.append(t+h)
                q=1-q
            if window>=0:
                means[window]+=sum(c*h**(k+1)/(k+1) for k,c in enumerate(X))
            x,y=u,v
            assert 0<x and 0<y and 0<x+y<240 and isfinite(x)
            t+=h
        margin=min(margin,abs(x+y-(172.5+(2*q-1)*width/2)))
    return (x,y,q),10*(means[1]-means[0]),ev,slope,margin

def trajectory(width,load,N=1024,start=START,**kw):
    state=start
    for j in range(N):
        nxt,c,ev,slope,margin=cycle(state,width,load,**kw)
        yield dict(width=width,load=load,cycle=j+1,psi=state[0],chemical=state[1],q=state[2],
                   contrast=c,switches=len(ev),events=' '.join(map(str,ev)),min_speed=slope,
                   edge_margin=margin,end_psi=nxt[0],end_chemical=nxt[1],end_q=nxt[2])
        state=nxt
