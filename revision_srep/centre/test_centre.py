"""Only the tanh midpoint moves. Keep the passive source, load and both yeast maps fixed."""
from pathlib import Path
import csv, sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'flux'))
from constraint import m, p, o, col, rho, np, read
from transfer import C, Y, drive, obs, dose, recovery
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

def write(name,rows):
    with (here/(name+'.csv')).open('w',newline='',encoding='utf8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def source(z,b,h,u=0.):
    return m.A*(1-z/m.V)+m.K*(u+b*m.w*np.tanh((z-h)/m.w))

def intervals(b,pairs):
    # For each pair solve J(p_low)<=J(p_high) for the forbidden centre h.
    low,high=[],[]
    for i,j in pairs:
        d=(p[i]-p[j])/m.w
        arg=2*b*np.sinh(d)/(rho*d)-np.cosh(d)
        if arg<1:continue
        r=m.w*np.arccosh(arg)/2
        mid=(p[i]+p[j])/2
        low.append(mid-r)
        high.append(mid+r)
    merged=[]
    for l,r in sorted(zip(low,high)):
        if merged and l<=merged[-1][1]:merged[-1][1]=max(merged[-1][1],r)
        else:merged.append([l,r])
    return merged

def kim():
    sd=col('sd_oxygen')
    select={'all':[(i,i+1) for i in range(8)],'first7':[(i,i+1) for i in range(6)],
        'separated':[(i,j) for i in range(9) for j in range(i+1,9) if o[j]-o[i]>sd[i]+sd[j]],
        'central':[(3,5)]}
    rows=[]
    gains=[.75,.79,1.,1.01,1.05,1.1,1.2,1.35,1.5,2.,3.]
    assert np.all(np.diff(o)>0)
    for b in gains:
        for name,pairs in select.items():
            spans=intervals(b,pairs)
            if b>=1 and name=='all':
                assert len(spans)==1 and spans[0][0]<164.5 and spans[0][1]>180.5
            for i,(l,r) in enumerate(spans):
                rows.append(dict(beta=b,selection=name,pairs=len(pairs),segment=i+1,left=l,right=r))
    write('excluded',rows)
    h=np.arange(13000,21501)[:,None]/100.
    fits=[]
    for b in gains:
        j=source(p,b,h)/m.K
        x=j-j.mean(1,keepdims=True)
        scale=(x@o)/(x*x).sum(1)
        u=o.mean()/np.where(scale>0,scale,np.nan)-j.mean(1)
        est=o.mean()+scale[:,None]*x
        rmse=np.sqrt(np.mean((est-o)**2,axis=1))
        n=(np.diff(j)>0).sum(1)
        mask=(n==8)&(scale>0)&(est.min(1)>0)
        for case,i in [('profile',np.argmin(np.where(mask,rmse,np.inf))),('reference',4250),('minus5',3750)]:
            fits.append(dict(beta=b,case=case,centre=h[i,0],signs=n[i],scale=scale[i],drive=u[i],
                RMSE=rmse[i] if scale[i]>0 else None,min_g=np.min(m.K*o/(scale[i]*p)) if scale[i]>0 else None,
                width=2*m.fold(b)[1],mid_drive=h[i,0]-m.c))
        assert mask.any()
        if b>=1:
            (l,r),=intervals(b,select['all'])
            assert np.array_equal(n==8,((h[:,0]<l)|(h[:,0]>r)))
    write('kim_profile',fits)
    return {r['beta']:r['centre'] for r in fits if r['case']=='profile'}

def integrate(b,h,inputs,ts,solver='LSODA'):
    # Two columns for the histories. State order is electrical, chemical (mV).
    def rhs(t,z):
        z=z.reshape(2,-1)
        return ((m.a[:,None]*source(z.sum(0),b,h,u)-m.g*z)/m.tau[:,None]).ravel()
    z=np.repeat(m.base[:,None],2,axis=1)
    for u in [np.array([8.,-8.]),np.array(inputs)]:
        v=solve_ivp(rhs,(0.,ts[-1]),z.ravel(),method=solver,rtol=2e-10,atol=2e-11,dense_output=True)
        assert v.success and v.y.min()>0
        pm=v.y.reshape(2,2,-1).sum(0)
        assert pm.max()<m.V and np.min(source(pm,b,h,u[:,None]))>0
        z=v.y[:,-1].reshape(2,2)
    return v.sol(ts).reshape(2,2,-1).transpose(2,1,0)

def equilibria(b,h,u):
    d,r=m.fold(b)
    cuts=[0,h-d,h+d,m.V] if b>1 else [0,m.V]
    def fun(z):return z-m.c-u-b*m.w*np.tanh((z-h)/m.w)
    roots=[brentq(fun,l,k) for l,k in zip(cuts,cuts[1:]) if fun(l)*fun(k)<0]
    assert len(roots)==(3 if abs(u-h+m.c)<r else 1)
    slopes=[m.K*(b/np.cosh((z-h)/m.w)**2-rho) for z in roots]
    eig=[np.real(np.linalg.eigvals((m.a[:,None]*s-m.g*np.eye(2))/m.tau[:,None])).max() for s in slopes]
    assert eig[0]<0 and eig[-1]<0 and (len(roots)==1 or eig[1]>0)
    return np.array(roots),eig

def frozen(mode):
    r,=[r for r in read(here.parent/'flux/transfer.csv') if float(r['beta'])==.75 and
        float(r['U'])==8 and float(r['T'])==1 and r['map']==mode and r['omit500']=='0']
    return np.array([float(r[q]) for q in ('lo','hi','width','k','n')])

def histories(best):
    ts=np.array([0.,1.,3.,6.,24.,180.,2000.,20000.])
    rows=[];scores=[];folds=[]
    for mode in ['free','OCR']:
        lo,hi,width,k,n=frozen(mode)
        def R(z):return obs(z-m.c,lo,hi,width)
        u500=drive(500.,8.,k,n)
        for b in [.75,1.05,1.35]:
            for case,h in [('original',m.c),('minus5',167.5),('aligned500',m.c+u500),('kim',best[b])]:
                y=[]
                for dose_i in np.r_[C,512.]:
                    u=drive(dose_i,8.,k,n)
                    roots,eig=equilibria(b,h,u)
                    states=integrate(b,h,[u,u],ts)
                    if dose_i==500.:
                        assert np.max(abs(states-integrate(b,h,[u,u],ts,'Radau')))<1.e-5
                    stable=roots[[-1,0]]
                    dist=abs(states[-1,:,None,:]-stable[None,:,None]*m.a).max(2)
                    assert dist.min(1).max()<1.e-5
                    if len(roots)==3 and np.all(dist.argmin(1)==dist.argmin(1)[0]):
                        print('Shared basin',mode,b,case,dose_i,stable,states[-1].sum(1))
                        assert abs(h-m.c)+m.fold(b)[1]>8
                        assert np.max(abs(states-integrate(b,h,[u,u],ts,'Radau')))<1.e-5
                    pm=states.sum(2)
                    predictions=R(pm)
                    y.append(predictions)
                    for T,v,z in zip(ts,predictions,pm):
                        rows.append(dict(mode=mode,beta=b,case=case,h=h,dose=dose_i,u=u,T=T,
                            stable=1+(len(roots)==3),up_p=z[0],down_p=z[1],up=v[0],down=v[1],gap=v[0]-v[1],
                            lambda_low=eig[0],lambda_high=eig[-1],lambda_saddle=eig[1] if len(eig)==3 else None))
                train=np.array([R(equilibria(b,h,drive(c,8.,k,n))[0][[-1,0]]) for c in dose])
                for T,v in zip(ts,np.array(y).transpose(1,0,2)):
                    err=v[:-1]-Y
                    scores.append(dict(mode=mode,beta=b,case=case,h=h,T=T,
                        signs=sum(np.diff(source(p,b,h))>0),rmse=np.mean(err**2)**.5,
                        gap_rmse=np.mean((err[:,0]-err[:,1])**2)**.5,
                        gap500=v[3,0]-v[3,1],gap125=v[1,0]-v[1,1],gap512=v[-1,0]-v[-1,1],
                        train_high=np.mean((train[:,0]-recovery)**2)**.5,
                        train_low=np.mean((train[:,1]-recovery)**2)**.5))
                # Positive controls with the whole input sequence translated to the new centre.
                d=h-m.c
                final=integrate_shifted(b,h,d)
                assert abs(final-m.span(b))<1.e-5
                r=m.fold(b)[1]
                folds.append(dict(mode=mode,beta=b,case=case,h=h,mid_drive=d,half_width=r,
                    area_limit=m.limit(b),translated_gap=final,overlap=abs(d)<8+r and b>1,
                    straddled=abs(d)+r<8 and b>1))
    write('histories',rows);write('scores',scores);write('folds',folds)

def integrate_shifted(b,h,d):
    # Exact affine translation checked against the shifted field at off-equilibrium states.
    def move(z):return z+d*m.a
    for z in [m.base,m.base+[5,-2],m.base+[-15,3]]:
        for u in [-8.,0.,8.]:
            v=move(z)
            assert np.allclose(m.rhs(z,b,u),(m.a*source(v.sum(),b,h,u+d)-m.g*v)/m.tau,atol=1e-12)
    ends=[move(m.run(m.run(m.base-d*m.a,b,u,2000.),b,0.,20000.)) for u in [8.,-8.]]
    return np.sum(ends[0]-ends[1])

if __name__=='__main__':
    best=kim()
    histories(best)
    print('All shift checks passed',best)
