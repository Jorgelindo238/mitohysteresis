"""Branch contrasts and linear relaxation at the midpoint drive. Uses physical.csv for a cross-check."""
from pathlib import Path
import csv, math
from scipy.optimize import brentq
import numpy as np
here=Path(__file__).resolve().parent
c,V,w,f=172.5,240.,8.,.78
g0=.22+.82*.65
A=g0*c/(1-c/V)
L=A/V
K=g0+L
tau_x=.22*2*7e-6/(.18**2*96485.33212)*1e6/(.3/60)
a=np.array([f,1-f])
def model(b,D):
    g=.22+.82*D
    h=(g+L)/K
    dv=brentq(lambda x:h*x-b*w*math.tanh(x/w),1e-5,60.)
    return g,(g-g0)*c/K,np.array([c-dv,c+dv])
def flux(p,b,D,theta):
    g,u,_=model(b,D)
    F=K*b*w*math.tanh((p-c)/w)
    extra=theta*(K*b*w-F)
    return A-L*p+K*u+F+extra,g*p+extra
def check(b,D,theta,p,tc):
    G=.22+.82*D
    j,r=flux(p,b,D,theta)
    assert abs(j-r)<1e-9
    z=a*p
    tau=np.array([tau_x,tc])
    def rhs(q):
        x=sum(q)
        J,R=flux(x,b,D,theta)
        return (a*J-R*q/x)/tau
    fd=np.column_stack([(rhs(z+v)-rhs(z-v))/2e-4 for v in 1e-4*np.eye(2)])
    netprime=-L-G+K*b/math.cosh((p-c)/w)**2
    jac=(np.outer(a,np.ones(2))*(netprime+r/p)-np.eye(2)*r/p)/tau[:,None]
    assert np.max(abs(jac-fd))<1e-7
    ev=np.linalg.eigvals(jac)
    assert np.max(ev.real)<0
    return -1/max(ev.real)
def save(name,rows):
    with (here/name).open('w',encoding='utf8',newline='') as out:
        writer=csv.DictWriter(out,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
if __name__=='__main__':
    with (here/'physical.csv').open(encoding='utf8') as source:
        ref=list(csv.DictReader(source))
    contrasts=[];times=[]
    for b in (1.05,1.35):
        for D in (.65,.75):
            g,u,ps=model(b,D)
            for theta in (0,.25,g/(g+L),.5,1):
                jlo,jhi=[flux(p,b,D,theta)[0] for p in ps]
                expected=(g-theta*(g+L))*np.ptp(ps)
                assert abs(jhi-jlo-expected)<1e-9
                contrasts.append(dict(beta=b,D=D,theta=theta,u=u,p_low=ps[0],p_high=ps[1],J_low=jlo,J_high=jhi,delta_J=jhi-jlo,ratio=jhi/jlo))
                if theta in (0,1):
                    for buffer in [19,36]:
                        tc=.22*buffer/58.8/(.3/60)
                        lo,hi=[check(b,D,theta,p,tc) for p in ps]
                        if theta==0:
                            row=next(x for x in ref if float(x['beta'])==b and float(x['D'])==D and x['case']==f'buffering {buffer}')
                            assert abs(max(lo,hi)-float(row['slow_relaxation']))<1e-5
                        times.append(dict(beta=b,D=D,theta=theta,buffer=buffer,low_s=lo,high_s=hi))
    save('mixed_contrasts.csv',contrasts)
    save('local_times.csv',times)
    for theta in (0,1):
        both=[x[k] for x in times if x['theta']==theta for k in ('low_s','high_s')]
        print('theta',theta,min(both),max(both))
    print([r for r in contrasts if r['D']==.65 and r['theta'] in (0,1)])
