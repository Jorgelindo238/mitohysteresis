"""Two-state controls and blockwise drive perturbations. No added biological state."""
import sys,csv,argparse
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'convergence'))
import two_state as m
out=here
cases=[(1.05,.65),(1.05,.75),(1.35,.65),(1.35,.75),(.99,.65),(1.05,.85)]
levels=[0.,.01,.03,.1,.3,1.]
N=256
def save(name,rows):
    with (out/(name+'.csv')).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def fixed(b,D):
    g=.22+.82*D
    H=1+(g-m.g)/m.K
    mid=m.c*(H-1)
    r=m.fold(b,g)[1]
    d=brentq(lambda v:H*v-b*m.w*np.tanh(v/m.w),1e-6,30.) if b>H+1e-12 else 0.
    return g,H,mid,r,d

def prepare(b,D,shift):
    g,H,u,r,d=fixed(b,D)
    def step(z,v,t):
        sol=solve_ivp(lambda _,y:m.rhs(y,b,v,load=g),(0,t),z,method='LSODA',rtol=2e-11,atol=2e-12)
        assert sol.success
        m.physical(sol.y,b,v)
        return sol.y[:,-1]
    a=u if shift else 0.
    initial=[step(step(m.base,a+i,5),a-i,5) for i in (-8.,8.)]
    states=np.array([step(z,u,5000.) for z in initial])
    if shift:assert np.max(abs(states-(m.c+np.array([[d],[-d]]))*m.a))<1.e-6
    return initial,states

def geometry():
    rows=[]
    for b in np.round(np.arange(.9,1.401,.005),3):
        for D in np.round(np.arange(.5,1.001,.005),3):
            g,H,u,r,d=fixed(b,D)
            rows.append(dict(beta=b,D=D,H=H,centre=u,width=2*r,spacing=2*d,
                             zero_inside=int(abs(u)<r),Dcrit=.65+m.K*(b-1)/.82))
    save('map',rows)
    rows=[]
    for b in [.99,1.05,1.35]:
        for D in [.65,.75,.85]:
            g,H,u,r,d=fixed(b,D)
            for shift in [False,True]:
                initial,ends=prepare(b,D,shift)
                for spacing in [.01,.05,.1,.5,1.,2.]:
                    rows.append(dict(beta=b,D=D,shift_pulses=int(shift),centre=u,width=2*r,
                        release_A=sum(initial[0]),release_B=sum(initial[1]),settled_gap=abs(np.diff(ends.sum(1)).item()),
                        grid=spacing,intersection_fraction=min(1.,2*r/spacing)))
    save('accessibility',rows)

def simulate(block,sub):
    # Same pre-generated drive schedule across cases and arms. Separate RNG for readout.
    rng=np.random.default_rng(84100+int(10*block))
    obs=np.random.default_rng(38241)
    g,H,u,r,d=[np.array(v)[:,None,None] for v in zip(*(fixed(*case) for case in cases))]
    beta=np.array([v[0] for v in cases])[:,None,None]
    x=np.broadcast_to(m.f*(m.c+np.array([1.,-1.])[:,None,None,None]*d),(2,len(cases),len(levels),N)).copy()
    y=x*(1-m.f)/m.f
    # Monostable controls start at release, allowing direct measurement of slow transients.
    for i,(b,D) in enumerate(cases):
        if d[i,0,0]==0:
            z=np.array(prepare(b,D,True)[0])
            x[:,i]=z[:,0,None,None]
            y[:,i]=z[:,1,None,None]
    first=np.full(x.shape[1:],np.inf)
    rows=[];reads=[]
    def rhs(x,y,v):
        p=x+y
        J=m.A*(1-p/m.V)+m.K*(v+beta*m.w*np.tanh((p-m.c)/m.w))
        return (m.f*J-g*x)/2.,((1-m.f)*J-g*y)/5.4
    # RK4 with steps exactly aligned to all drive changes.
    def advance(t,steps,v):
        nonlocal x,y
        h=t/steps
        for _ in range(steps):
            a,b=rhs(x,y,v)
            c,e=rhs(x+h*.5*a,y+h*.5*b,v)
            f,j=rhs(x+h*.5*c,y+h*.5*e,v)
            k,l=rhs(x+h*f,y+h*j,v)
            x+=h/6*(a+2*c+2*f+k)
            y+=h/6*(b+2*e+2*j+l)
        assert x.min()>0 and y.min()>0 and (x+y).max()<m.V
        assert (rhs(x,y,v)[0]*2+g*x).min()>0
    for i in range(1,int(500/block)+1):
        t=i*block
        v=u+np.array(levels)[:,None]*rng.standard_normal(N)
        advance(block,round(block*sub),v)
        p=x+y
        # First sampled inward crossing of the unperturbed midpoint is not a basin label.
        first=np.where((p[0]<=m.c)|(p[1]>=m.c),np.minimum(t,first),first)
        if t not in [5.,25.,100.,500.]:continue
        gaps=p[0]-p[1]
        for sd in [0.,.5,2.]:
            measured=gaps+obs.normal(size=gaps.shape)*sd*np.sqrt(2.)
            for j,(b,D) in enumerate(cases):
                for k,amp in enumerate(levels):
                    z=gaps[j,k]
                    count=int(np.sum(measured[j,k]>2.))
                    base=dict(beta=b,D=D,block=block,step=1/sub,sd_drive=amp,T=t,N=N)
                    reads.append(dict(**base,sd_readout=sd,above2=count))
                    if sd:continue
                    f=first[j,k]
                    risk=int(np.sum(f>t))
                    q=risk/N
                    centre=(q+1.96**2/(2*N))/(1+1.96**2/N)
                    radius=1.96*np.sqrt(q*(1-q)/N+1.96**2/(4*N**2))/(1+1.96**2/N)
                    rows.append(dict(**base,gap_median=np.median(z),gap_p05=np.quantile(z,.05),gap_p95=np.quantile(z,.95),
                        retained=risk if d[j,0,0] else '',lower95=centre-radius if d[j,0,0] else '',
                        upper95=centre+radius if d[j,0,0] else '',first50=np.sort(f)[N//2-1] if d[j,0,0] and risk<=N//2 else ''))
    # Determine final basins after removing the drive fluctuations.
    advance(2000.,8000,u)
    ends=x+y-m.c
    assert np.max(abs(abs(ends)-d))<1e-5
    for row in rows:
        row['distinct_after_washout']=''
        if row['T']==500:
            j=cases.index((row['beta'],row['D']))
            k=levels.index(row['sd_drive'])
            row['distinct_after_washout']=int(np.sum(ends[0,j,k]-ends[1,j,k]>1e-4))
    return rows,reads
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,default=here)
    out=parser.parse_args().out
    out.mkdir(exist_ok=True,parents=True)
    geometry()
    rows=[]; reads=[]
    for block in [.5,5.]:
        for sub in [4,8]:
            a,b=simulate(block,sub)
            rows.extend(a);reads.extend(b)
            print(block,sub,'done',flush=True)
    half=len(rows)//4
    for offset in [0,2*half]:
        for q,r in zip(rows[offset:offset+half],rows[offset+half:offset+2*half]):
            assert q['retained']==r['retained'] and q['distinct_after_washout']==r['distinct_after_washout']
    save('retention',rows)
    save('readout',reads)
    print('max count difference',max(abs(x['above2']-y['above2']) for x,y in zip(
         [r for r in reads if r['step']==.25],[r for r in reads if r['step']==.125])))
