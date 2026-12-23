"""Main Figure 3. Reads the tables written by forms.py and timescale.py."""
from forms import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Arial','font.size':8,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.linewidth':.65,'axes.labelpad':3,'xtick.major.size':2.5,'ytick.major.size':2.5,
                     'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'fig3drive','legend.frameon':False,
                     'legend.handlelength':1.9,'legend.labelspacing':.26,'legend.borderaxespad':.3})
grey,green,orange,blue='#515B6A','#007560','#BC5000','#005C9F'
def read(path):
    with path.open(encoding='utf8') as f:return list(csv.DictReader(f))
fig,ax=plt.subplots(2,3,figsize=(180/25.4,118/25.4))
fig.subplots_adjust(left=.078,right=.985,top=.945,bottom=.105,hspace=.46,wspace=.40)
for letter,x in zip('abcdef',ax.flat):x.text(-.23,1.05,letter,weight='bold',transform=x.transAxes)
a,b,c,d,e,f=ax.flat
load=np.linspace(.4,1.2,81)
for beta,col in [(1.05,orange),(1.35,blue)]:
    base=width(additive,beta,.65)
    a.plot(load,[width(additive,beta,D)/base for D in load],color=col,lw=1.5,label=f'Additive, β = {beta}')
rel=lambda beta,D:width(capacity,beta,D)/capacity(m.c,beta,D)
a.plot(load,[rel(1.05,D)/rel(1.05,.65) for D in load],color=green,lw=1.5,ls='--',label='Capacity, both β')
assert max(abs(rel(q,D)/rel(q,.65)-1) for q in (1.05,1.35) for D in load)<1e-6
a.set(xlabel='ATP-linked load D',ylabel='Width relative to D = 0.65',ylim=(0,3.9),xlim=(.4,1.2))
a.legend(loc='upper right',fontsize=7)
p=np.linspace(160,185,4001)
for D,col in [(.65,blue),(.75,orange),(.85,green)]:
    s=capacity(p,1.35,D);ok=np.gradient(s)>0
    b.plot(s,np.where(ok,p,np.nan),color=col,lw=1.4,label=f'D = {D:.2f}')
    b.plot(s,np.where(~ok,p,np.nan),color=col,lw=1.2,ls=':')
b.set(xlabel='Source capacity s',ylabel='Equilibrium Δp (mV)',xlim=(.93,1.5),ylim=(160,185))
b.legend(loc='center right',fontsize=7)
for form,col,ls,name in [(None,grey,'-','Ohmic'),((172.5,1),green,'--','Hill 1, 172.5 mV'),((120.,6),orange,'-.','Hill 6, 120 mV'),((140.,8),blue,':','Hill 8, 140 mV')]:
    x=np.linspace(.4,2.,81)
    c.plot(x,[width(additive,1.05,D,form) for D in x],color=col,ls=ls,lw=1.5,label=name)
c.set(xlabel='ATP-linked load D',ylabel='Additive width (mV)',xlim=(.4,2),ylim=(0,1.0))
c.legend(loc='upper right',fontsize=7,title='ATP-linked return',title_fontsize=7)
q=np.linspace(157,188,501)
ps=m.c+np.array([-1,1])*m.span(1.35)/2
for x in ps:d.axvline(x,color='#8496a2',ls=':',lw=.75,ymax=.73,zorder=-1)
for kind,col,ls,name,mark,ratio in [('additive',orange,'-','Feedback in supply','o',1.10354),('return',blue,'--','Feedback in return','s',.81343)]:
    j0=fluxes(m.c,1.35,.65,0.,kind)[0]
    jeq,req=fluxes(ps,1.35,.65,0.,kind)
    assert np.allclose(jeq,req) and abs(jeq[1]/jeq[0]-ratio)<5e-6
    d.plot(q,fluxes(q,1.35,.65,0.,kind)[0]/j0,color=col,ls=ls,lw=1.5,label=name)
    d.plot(ps,jeq/j0,marker=mark,ls='none',ms=5.2,color=col,mec='white',mew=.65)
d.set(xlabel='Δp (mV)',ylabel='J(p) / J(172.5 mV)',xlim=(157,188),ylim=(.76,1.39),xticks=[160,170,180],yticks=[.8,.9,1,1.1,1.2])
d.legend(loc='upper center',fontsize=7)
t=read(here/'timescale.csv')
for axis,key,label in [(e,'relay','Relay switches per cycle'),(f,'periodic','Gap between histories (mV)')]:
    r=[x for x in t if x['test']==key and abs(float(x['tau_H'])/float(x['tau_psi'])-2.7)<.01]
    axis.plot([float(x['tau_psi']) for x in r],[float(x['value']) for x in r],'o-',color=blue,ms=3.4,lw=1.3)
    axis.set_xscale('log');axis.axvline(2,color=grey,lw=.8,ls=':')
    axis.set(xlabel='Electrical storage time (forcing cycles)',ylabel=label,xlim=(.015,2.7))
    axis.set_xticks([.02,.1,.5,2],['0.02','0.1','0.5','2']);axis.minorticks_off()
e.set_yscale('log');e.set_yticks([2,10,50,200],['2','10','50','200']);e.minorticks_off()
for ext in ['svg','pdf','png','tiff']:
    kw={'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}
    if ext in('svg','pdf'):kw['metadata']={'Date' if ext=='svg' else 'CreationDate':None}
    fig.savefig(here/('Fig3_drive.'+ext),dpi=600 if ext=='tiff' else 300,**kw)
