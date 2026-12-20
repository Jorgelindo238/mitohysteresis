"""Use Fig. 3D alone for maps, then score Fig. 4A. No history data enter the fits."""
from constraint import here, m, np, save, read, bound, p
from scipy.special import expit
from scipy.optimize import least_squares

def array(rows,col):return np.array([float(row[col]) for row in rows])
ref=read(here.parent/'nanda/independent.csv')
dose=array(ref,'fig3D_uM')
recovery=array(ref,'recovery')
tests=read(here.parent/'nanda/contrasts.csv')
C=array(tests,'uM')[[1,3,4,5,6,7]]
Y=np.column_stack([array(tests,k)[[1,3,4,5,6,7]] for k in ['up','down']])
times=np.array([0.,1.,3.,6.,12.,24.,54.,180.,2000.])
def drive(C,U,k,n):return U*(1-2*C**n/(k**n+C**n)*(1+(k/2000.)**n))
def obs(x,lo,hi,width):return lo+(hi-lo)*expit(x/width)

def train(b,U,mode,mask):
    assert b<1.
    grid=np.linspace(-25,25,50001)
    bias=m.bias(m.c+grid,b)
    assert bias[0]<-U<U<bias[-1]
    def decode(q):
        if mode=='free':return q
        return np.r_[q,229.5732902,3.6673829]
    def residual(q):
        lo,hi,width,k,n=decode(q)
        x=np.interp(drive(dose,U,k,n),bias,grid)
        return (obs(x,lo,hi,width)-recovery)[mask]
    lower=[0,.4,.05,50,.25]
    upper=[.25,1.,100.,1500,8.]
    dim=5 if mode=='free' else 3
    starts=[[.06,.5,w,k,n] for k,n,w in [(350,3,1.),(500,2,2.),(350,6,4.),(250,1,.5)]]
    opts=[least_squares(residual,s[:dim],bounds=(lower[:dim],upper[:dim]),max_nfev=1600) for s in starts]
    best=min((r for r in opts if r.success),key=lambda r:r.cost)
    return decode(best.x),np.mean(best.fun**2)**.5

def predict(b,U,params,method='LSODA'):
    lo,hi,width,k,n=params
    starts=[m.run(m.base,b,v,2000.,method=method) for v in (U,-U)]
    vals=[]
    for u in drive(np.r_[C,512.],U,k,n):
        paths=np.array([m.run(z,b,u,times[-1],method=method,ts=times) for z in starts])
        assert np.max(abs(paths[0,-1]-paths[1,-1]))<1.e-6
        vals.append(obs(paths.sum(axis=-1)-m.c,lo,hi,width))
    return np.stack(vals).transpose(2,0,1)

if __name__=='__main__':
    rows=[]
    for b in [0.,.25,.5,.70,.75,.79]:
        assert b<bound(p[3],p[5])
        for U in [2.,8.]:
            for mode in ['free','OCR']:
                for omit in [False,True]:
                    pars,rmse=train(b,U,mode,dose!=500 if omit else dose>=0)
                    fr=predict(b,U,pars)
                    if b==.75 and U==8 and mode=='free' and not omit:
                        assert np.max(abs(fr-predict(b,U,pars,'Radau')))<1e-6
                    for t,a in zip(times,fr):
                        dif=a[:,0]-a[:,1]
                        assert min(dif)>-1e-7
                        rows.append(dict(beta=b,U=U,map=mode,omit500=int(omit),T=t,train_rmse=rmse,
                            test_rmse=np.mean((a[:-1]-Y)**2)**.5,up500=a[3,0],down500=a[3,1],
                            gap500=dif[3],gap512=dif[-1],gap125=dif[1],gap250=dif[2],gap1000=dif[4],
                            **dict(zip(['lo','hi','width','k','n'],pars))))
    save('transfer',rows)
    assert len(rows)==432
    print('Passed 48 settings with nine readout times and a Radau cross-check')
