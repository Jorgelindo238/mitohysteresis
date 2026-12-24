from two_state import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator
plt.rcParams.update({'font.family':'Arial','font.size':8,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.linewidth':.65,'axes.labelpad':3,'xtick.major.size':2.5,'ytick.major.size':2.5,
                     'pdf.fonttype':42,'svg.fonttype':'none','legend.frameon':False,'legend.handlelength':1.8,
                     'legend.labelspacing':.26,'legend.borderaxespad':.3,'legend.handletextpad':.45,
                     'mathtext.fontset':'custom','mathtext.rm':'Arial','mathtext.it':'Arial:italic'})
colors=['#515B6A','#007560','#BC5000','#005C9F']
fig,ax=plt.subplots(2,2,figsize=(180/25.4,127/25.4))
fig.subplots_adjust(left=.102,right=.968,top=.947,bottom=.112,hspace=.47,wspace=.37)
for letter,axis in zip('abcd',ax.flat):axis.text(-.205,1.054,letter,weight='bold',transform=axis.transAxes)
aa,bb,cc,dd=ax.flat
p=np.linspace(c-5,c+5,3001)
for i,D in enumerate([.65,.75,.85]):
    load=.22+.82*D
    u=bias(p,1.05,load)-bias(c,1.05,load)
    stable=np.gradient(u)>0
    co=colors[3-i]
    aa.plot(u,np.where(stable,p,np.nan),color=co,lw=1.35,label='D = %.2f'%D)
    aa.plot(u,np.where(~stable,p,np.nan),color=co,lw=1.2,ls=':')
aa.set(xlabel='Drive relative to centre (mV)',ylabel='Equilibrium Δp (mV)',xlim=(-.12,.12),ylim=(167.9,177.1))
aa.legend(loc='upper left',fontsize=7)
def col(r,k):return np.array([float(x[k]) for x in r])
for i,b in enumerate(betas):
    label='β = '+str(b)
    q=[r for r in read('hold') if float(r['beta'])==b]
    bb.semilogx(col(q,'t')[1:],np.abs(col(q,'dp'))[1:],color=colors[i],ls=[':', '-.', '--','-'][i],label=label,lw=1.4)
    r=[v for v in read('ramps') if int(v['n'])==3 and float(v['beta'])==b]
    cc.loglog(col(r,'T'),col(r,'area'),color=colors[i],ls=[':', '-.', '--','-'][i],marker='os^D'[i],ms=3.2,lw=1.25,label=label)
bb.set(xlabel='Common hold (cycles)',ylabel='Absolute Δp gap (mV)',xlim=(.01,1e5),ylim=(-1.5,37))
bb.set_xticks([.01,1,100,1e4,1e5])
bb.legend(loc='upper right',fontsize=7,ncol=2,columnspacing=.9)
cc.set(xlabel='Duration per ramp (cycles)',ylabel='Loop area (mV²)',ylim=(1e-4,600))
cc.xaxis.set_major_locator(LogLocator(numticks=7))
cc.legend(loc='lower left',fontsize=7)
r=read('redistribution')
for i,(name,lab) in enumerate([('dx','ΔΨm'),('dy','$Z_T$ΔpH'),('dp','Δp')]):
    dd.plot(col(r,'t'),col(r,name),color=colors[[3,2,0][i]],ls=['-','--','-.'][i],lw=1.5,label=lab)
dd.set(xlabel='Time since release (cycles)',ylabel='Signed gap (mV)',xlim=(0,20),ylim=(-2.7,2.7))
dd.legend(loc='upper right')
for ext in ['png','pdf','svg','tiff']:
    fig.savefig(here/('Fig2.'+ext),dpi=600 if ext=='tiff' else 240,**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}))
