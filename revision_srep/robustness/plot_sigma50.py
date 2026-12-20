"""Supplementary Fig. S11. Only simulated input and response data."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

root = Path(__file__).resolve().parent
def read(file):
    with (root/file).open(encoding='utf8') as f:
        return [{k: (v if k=='metric' else float(v)) for k,v in row.items()}
                for row in csv.DictReader(f)]

rows = read('sigma50.csv')
curves = read('sigma50_curves.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.4,'axes.spines.right':False,
                     'axes.spines.top':False,'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'sigma50'})
fig, axs = plt.subplots(2,2,figsize=(7.05,5.3))
fig.subplots_adjust(left=.115,right=.973,bottom=.113,top=.895,wspace=.345,hspace=.445)
colors = ['#b04b1e','#674c96','#00647d']
betas = [1.05,1.15,1.35]
for ax,label in zip(axs.flat,'abcd'):
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#dde5ec',lw=.55)
    ax.text(-.22,1.04,label,transform=ax.transAxes,weight='bold',fontsize=11)
a,b,c,d = axs.flat
for i,(beta,color) in enumerate(zip(betas,colors)):
    marker = 'os^'[i]
    def select(data,**kw):
        return [r for r in data if r['metric']=='recovered' and r['beta']==beta
                and all(r[k]==v for k,v in kw.items())]
    q = select(curves,D=.75,block=5,T=500)
    a.plot([r['sd_mV'] for r in q],[r['success']/r['n'] for r in q],color=color,
           marker=marker,ms=2.7,lw=1.35,label=f'β = {beta:.2f}')
    root50 = select(rows,D=.75,block=5,T=500)[0]
    a.scatter(root50['sd50'],.5,color=color,s=23,ec='white',lw=.65,zorder=5)
    for ax,key,args in [(b,'block',dict(T=500,D=.75)),(c,'D',dict(T=500,block=5)),
                        (d,'T',dict(D=.75,block=5))]:
        points = select(rows,**args)
        y = np.array([v['sd50'] for v in points])
        err = [y-[v['low'] for v in points],[v['high'] for v in points]-y]
        ax.errorbar([v[key] for v in points],y,yerr=err,marker=marker,ms=4,
                    lw=1.5,elinewidth=.95,capsize=3,color=color)
a.set(xscale='log',xlabel='Drive SD (mV)',ylabel='Fraction recovered separately',
      ylim=(-.04,1.05),yticks=[0,.25,.5,.75,1])
a.axhline(.5,color='#4e596e',lw=.9,ls=':',zorder=0)
a.set_xticks([.03,.1,.3,1],['0.03','0.1','0.3','1'])
b.set(xlabel='Block duration (cycles)',xticks=[.5,2,5],xticklabels=['0.5','2','5'],xlim=(.2,5.3),ylim=(.04,2.6))
c.set(xlabel='ATP-linked load D',xticks=[.65,.75,.85],xlim=(.63,.87))
d.set(xlabel='Exposure (cycles)',xticks=[100,500],xlim=(65,535))
for ax in [b,c,d]:
    ax.set_yscale('log')
    ax.set_ylabel(r'$\sigma_{50}$ (mV)')
    ticks = [.05,.1,.2,.5,1,2] if ax is b else [.05,.1,.2,.5,1]
    ax.set_yticks(ticks,[str(t) for t in ticks])
    if ax is not b:
        ax.set_ylim(.04,1.3)
fig.legend(*a.get_legend_handles_labels(),loc='upper center',ncol=3,frameon=False,
           fontsize=8.8,markerscale=1.6,handlelength=2.6)
fig.savefig(root/'FigS11.svg',metadata={'Date':None})
fig.savefig(root/'FigS11.pdf')
fig.savefig(root/'FigS11.png',dpi=170)
fig.savefig(root/'FigS11.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
