"""Model-only Supplementary Figure S10."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
root=Path(__file__).resolve().parent
def read(name):
    with (root/(name+'.csv')).open() as f:return list(csv.DictReader(f))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.3,'axes.spines.right':False,
    'axes.spines.top':False,'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'s10'})
fig,ax=plt.subplots(2,2,figsize=(7.05,4.95))
fig.subplots_adjust(left=.105,right=.975,bottom=.13,top=.94,wspace=.38,hspace=.50)
for a,l in zip(ax.flat,'abcd'):
    a.text(-.21,1.05,l,transform=a.transAxes,weight='bold',fontsize=11)
    a.set_axisbelow(True)
    a.grid(axis='y',color='#dde5ec',lw=.55)
data=read('map')
a,b,c,d=ax.flat
cols=['#b04b1e','#00647d']
for plot,name,label in [(a,'width','Drive width (mV)'),(b,'spacing','Equilibrium gap (mV)')]:
    for beta,color in [(1.05,cols[0]),(1.35,cols[1])]:
        q=[r for r in data if float(r['beta'])==beta]
        plot.plot([float(r['D']) for r in q],[float(r[name]) for r in q],color=color,lw=2,label=f'β = {beta}')
    plot.axvline(.813252,ls=':',lw=1,color='#5a6472')
    plot.set(xlabel='ATP-linked load D',ylabel=label,xlim=(.5,1.))
    if plot is a:plot.legend(loc='center left',bbox_to_anchor=(.04,.48),frameon=False,fontsize=7.5)
data=read('retention')
for beta,color in [(1.05,cols[0]),(1.35,cols[1])]:
    for block,ls,marker in [(.5,'-','o'),(5.,'--','s')]:
        q=[r for r in data if float(r['beta'])==beta and float(r['D'])==.75 and float(r['block'])==block and
           float(r['step'])==.125 and float(r['T'])==500 and float(r['sd_drive'])>0]
        c.semilogx([float(r['sd_drive']) for r in q],[int(r['distinct_after_washout'])/256 for r in q],
          color=color,ls=ls,marker=marker,ms=4,mfc='white' if block==5 else color,lw=1.5)
c.set(xlabel='Drive SD (mV)',ylabel='Fraction still separated',yticks=[0,.25,.5,.75,1],ylim=(-.06,1.06))
c.set_xticks([.01,.03,.1,.3,1],['0.01','0.03','0.1','0.3','1'])
c.legend(handles=[Line2D([],[],color='#404852',marker=s,ls=l,ms=3,label=t)
    for s,l,t in [('o','-','0.5 cycle'),('s','--','5 cycles')]],frameon=False,loc='center left',fontsize=7)
data=read('readout')
for beta,D,color in [(1.05,.75,cols[0]),(.99,.65,'#555d6a')]:
    q=[r for r in data if float(r['beta'])==beta and float(r['D'])==D and float(r['block'])==5. and
       float(r['step'])==.125 and float(r['T'])==500 and float(r['sd_drive'])==0]
    d.plot([float(r['sd_readout']) for r in q],[int(r['above2'])/256 for r in q],
            marker='o',color=color,lw=1.8,ms=4,label='Bistable' if beta>1 else 'Slow relaxation')
d.set(xlabel='Readout SD per arm (mV)',ylabel='Fraction with gap > 2 mV',ylim=(-.06,1.06),yticks=[0,.25,.5,.75,1])
d.legend(frameon=False,loc='center left',fontsize=7.5)
fig.savefig(root/'FigS10.png',dpi=300)
fig.savefig(root/'FigS10.pdf')
fig.savefig(root/'FigS10.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
