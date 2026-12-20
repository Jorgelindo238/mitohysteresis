"""Evaluate the source law against published summary points. No parameters from yeast."""
from pathlib import Path
import csv, sys
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'convergence'))
import two_state as m

def save(name,rows):
    with (here/(name+'.csv')).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def read(path):
    with path.open(encoding='utf8') as f:return list(csv.DictReader(f))

data=read(here/'kim.csv')
def col(name):return np.array([float(r[name]) for r in data[1:]])
p=col('p_mV')
o=col('oxygen_uM_min')
rho=m.A/m.V/m.K
def bound(hi,lo,c=m.c,w=m.w):
    return rho*(hi-lo)/(w*(np.tanh((hi-c)/w)-np.tanh((lo-c)/w)))

def fit(x,y,b):
    # Allow an unknown constant drive and a positive conversion from source to OCR.
    basis=-rho*(x-m.c)+b*m.w*np.tanh((x-m.c)/m.w)
    s,q=np.polyfit(basis,y,1)
    assert s>0
    u=q/s-m.g*m.c/m.K
    fitted=q+s*basis
    assert np.allclose(fitted,[s*m.source(px,b,u)/m.K for px in x])
    return s,u,fitted

if __name__=='__main__':
    assert np.max(abs(p-col('psi_mV')-col('chemical_mV')))<.51
    rows=[]
    for c in [167.5,170,172.5,175,177.5]:
        for w in [4.,6.,8.,10.,12.]:
            for i,j in [(3,5),(4,5),(2,6)]:
                h,l=np.meshgrid(np.linspace(p[i]-.5,p[i]+.5,101),np.linspace(p[j]-.5,p[j]+.5,101))
                limits=bound(h,l,c,w)
                rows.append(dict(c=c,w=w,hi=p[i],lo=p[j],upper=bound(p[i],p[j],c,w),
                    raster_low=limits.min(),raster_high=limits.max(),min_coupling_ratio=o[i]/o[j]))
    save('bounds',rows)
    components=[]
    for key,x in [('total',p),('sum',col('psi_mV')+col('chemical_mV')),('electrical_only',col('psi_mV'))]:
        for i,j in [(3,5)]+[(i,i+1) for i in range(8)]:
            components.append(dict(x=key,from_nM=75*i,to_nM=75*j,hi=x[i],lo=x[j],
                delta_oxygen=o[j]-o[i],upper=bound(x[i],x[j])))
    save('components',components)
    assert .79<components[9]['upper']<.8 and 8<components[18]['upper']<8.1
    # Extra drive at the lower potential needed to reverse the predicted sign.
    save('drive_test',[dict(beta=b,critical_delta_u_mV=(m.source(p[3],b,0)-m.source(p[5],b,0))/m.K)
                       for b in [0,.5,.75,.79,1.,1.05,1.35]])
    upper=bound(p[3],p[5])
    assert .793<upper<.794
    for b in [0,.5,.75,upper,1.,1.05,1.35]:
        v=m.source(p[5],b,0)-m.source(p[3],b,0)
        assert np.isclose(v,0,atol=1e-10) if b==upper else ((v>0)==(b<upper))
    profiles=[]
    for key,x in [('total',p),('sum',col('psi_mV')+col('chemical_mV')),('electrical_only',col('psi_mV'))]:
        for variable in ['oxygen_uM_min','turnover_s']:
            for count in [9,7]:
                y=col(variable)[:count]
                for b in [0.,.25,.5,.70,.75,upper,.9,1.,1.05,1.35]:
                    scale,u,pred=fit(x[:count],y,b)
                    implied=m.K*y/scale/x[:count]
                    profiles.append(dict(x=key,flux=variable,n=count,beta=b,scale=scale,drive=u,
                        rmse=np.mean((pred-y)**2)**.5,min_fitted=pred.min(),
                        min_g_required=implied.min(),max_g_required=implied.max()))
    save('fit',profiles)
    print('primary bound',upper,'required relative H/O',o[3]/o[5])
    for r in profiles[:10]:print(round(r['beta'],4),round(r['rmse'],3),round(r['drive'],3),round(r['min_g_required'],3),round(r['max_g_required'],3))
