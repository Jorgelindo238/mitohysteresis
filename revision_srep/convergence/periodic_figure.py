import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from two_state import *
plt.rcParams.update({'font.family':'Arial','font.size':8,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.linewidth':.65,'axes.labelpad':3,'xtick.major.size':2.5,'ytick.major.size':2.5,
                     'pdf.fonttype':42,'svg.fonttype':'none','legend.frameon':False,'legend.handlelength':1.8})
fig,axes=plt.subplots(1,3,figsize=(180/25.4,64/25.4))
fig.subplots_adjust(left=.09,right=.973,top=.87,bottom=.20,wspace=.27)
for i,ax in enumerate(axes):
    ax.text(-.17,1.064,'abc'[i],weight='bold',transform=ax.transAxes)
    ax.set(xlabel='Cycle',xlim=(0,80),ylim=(157,186),xticks=[0,20,40,60,80])
    if i==0:ax.set_ylabel('End-of-cycle Δp (mV)')
    else:ax.tick_params(labelleft=False)
    if i<2:
        r=[x for x in read('cycle') if float(x['beta'])==1.35 and x['method']=='DOP853' and float(x['early_M'])==[.82,.41][i]]
        for j,k in enumerate(['p1','p2']):
            ax.plot([float(x['n']) for x in r],[float(x[k]) for x in r],['-','--'][j],color=['#005C9F','#BC5000'][j],label=['Order A','Order B'][j])
    else:
        for phase,key,style,col,lab in [('restore','p1',':','#505663','Restored'),('rechallenge','p1','-','#005C9F','New A'),('rechallenge','p2','--','#BC5000','New B')]:
            r=[x for x in read('return') if x['phase']==phase]
            ax.plot([float(x['n']) for x in r],[float(x[key]) for x in r],style,color=col,lw=1.25,label=lab)
    if i!=1:ax.legend(loc='center right',fontsize=7)
for ext in ['png','pdf','tiff']:
    fig.savefig(here/('FigS7.'+ext),dpi=600 if ext=='tiff' else 250,**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}))
