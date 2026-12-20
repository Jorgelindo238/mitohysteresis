"""Two-coordinate local normal form. All tables contain synthetic data only."""
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
from math import acosh,sqrt,tanh
here=Path(__file__).resolve().parent
c,V,Z,w=172.5,240.,61.5,8.
f=.78
a=np.array([f,1-f])
tau=np.array([2.,5.4])
g=.22+.82*.65
A=g*c/(1-c/V)
K=g+A/V
base=c*a
betas=[0.,.9,1.,1.35]
def save(name,rows):
    with (here/(name+'.csv')).open('w',newline='',encoding='utf8') as file:
        writer=csv.DictWriter(file,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
def read(name):
    with (here/(name+'.csv')).open(encoding='utf8') as file:return list(csv.DictReader(file))
def source(p,b,u):return A*(1-p/V)+K*(u+b*w*tanh((p-c)/w))
def rhs(z,b,u,part=f,load=g):
    x,y=z
    j=source(x+y,b,u)
    return ((part*j-load*x)/tau[0],((1-part)*j-load*y)/tau[1])
def physical(values,b,u):
    assert np.min(values)>0 and np.max(values.sum(axis=0))<V
    assert min(source(p,b,u) for p in values.sum(axis=0))>0
def run(z,b,u,T,part=f,method='LSODA',ts=None):
    v=solve_ivp(lambda t,v:rhs(v,b,u,part),(0,T),z,method=method,rtol=2e-11,atol=2e-12,t_eval=ts)
    assert v.success
    physical(v.y,b,u)
    return v.y.T if ts is not None else v.y[:,-1]
def bias(p,b,load=g):
    return (p-c)+(load-g)*p/K-b*w*np.tanh((p-c)/w)
def fold(b,load=g):
    h=1+(load-g)/K
    if b<=h:return (0.,0.)
    d=w*acosh(sqrt(b/h))
    return d,b*w*tanh(d/w)-h*d
def span(b):
    if b<=1:return 0.
    return 2*brentq(lambda d:b*w*tanh(d/w)-d,1.e-6,80.)
def limit(b,load=g):
    """Quasistatic area for a sweep spanning both folds at fixed load."""
    h=1+(load-g)/K
    if b<=h:return 0.
    d,r=fold(b,load)
    t=brentq(lambda x:h*x-b*w*tanh(x/w)-r,d,80.)
    return 2*quad(lambda x:x*(h-b/np.cosh(x/w)**2),d,t,epsabs=1.e-11)[0]
def pair(b,T=5,method='LSODA'):
    return [run(run(base,b,i,T,method=method),b,-i,T,method=method) for i in [-8.,8.]]
def diagnostics(z1,z2):
    dx,dy=z1-z2
    return dict(dx=dx,dy=dy,dph=dy/Z,dp=dx+dy,distance=np.hypot(dx,dy))
def hold(b,method='LSODA'):
    ts=np.r_[0.,np.geomspace(.001,1.e5,401)]
    x,y=[run(z,b,0.,ts[-1],method=method,ts=ts) for z in pair(b,method=method)]
    return [dict(beta=b,t=t,x1=i[0],y1=i[1],x2=j[0],y2=j[1],**diagnostics(i,j)) for t,i,j in zip(ts,x,y)]
def ramp(b,T,method='LSODA'):
    # p in mV against u in mV. Integrate (p-c) du as an auxiliary coordinate.
    z=run(base,b,-8.,1000,method=method)
    rows=[]
    for n in range(-7 if T<=10 else 1,4):
        start=z.copy()
        area=0.
        for sign in [1.,-1.]:
            rate=sign*16/T
            def field(t,v):return *rhs(v[:2],b,-sign*8+rate*t),rate*(v[0]+v[1]-c)
            v=solve_ivp(field,(0,T),np.r_[z,0.],method=method,rtol=2e-10,atol=2e-12,max_step=T/200)
            assert v.success
            assert np.min(v.y[:2])>0 and np.max(v.y[:2].sum(axis=0))<V
            assert min(source(i,b,-sign*8+rate*t) for i,t in zip(v.y[:2].sum(axis=0),v.t))>0
            z=v.y[:2,-1]
            area+=v.y[2,-1]
        if n>0:rows.append(dict(beta=b,T=T,n=n,area=abs(area),closure=max(abs(start-z)),limit=limit(b)))
    return rows
def redistribution(method='LSODA'):
    # Change the allocation for one cycle and tune the bias to match total p at release.
    def pulse(u):return run(base,0,u,1.,.88,method)
    u=brentq(lambda u:sum(pulse(u))-c,-16.,16.)
    t=np.linspace(0,40,801)
    zs=run(pulse(u),0,0,40,method=method,ts=t)
    return [dict(t=j,u_pulse=u,**diagnostics(z,base)) for j,z in zip(t,zs)]
def repeat():
    z=base.copy()
    rows=[]
    for block,b in enumerate([1.35,.9,1.35]):
        for n in range(1,7):
            r=[run(run(z,b,i,5),b,-i,5) for i in [-8.,8.]]
            x,y=[run(h,b,0,1000) for h in r]
            end=run(r[0],b,0,40)
            rows.append(dict(block=block,n=n,beta=b,x0=z[0],y0=z[1],xend=end[0],yend=end[1],**diagnostics(x,y)))
            z=end
    return rows
if __name__=='__main__':
    save('hold',[r for b in betas for r in hold(b)])
    save('ramps',[r for b in betas for t in [10.,100.,1000.,1e4,1e5,1e6] for r in ramp(b,t)])
    save('redistribution',redistribution())
    save('repeat',repeat())
    save('load',[dict(D=D,beta=b,g=.22+.82*D,shift=(D-.65)*.82*c/K,halfwidth=fold(b,.22+.82*D)[1])
                 for b in [1.05,1.35] for D in [.5,.65,.7,.75,.80,.85,.9]])
    for b in betas:print(b,span(b),fold(b),limit(b))
    print(g,K,A,.65+K*.05/.82)
