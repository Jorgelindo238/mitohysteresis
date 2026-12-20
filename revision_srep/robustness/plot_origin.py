"""Supplementary Figure S12, using only archived synthetic outcomes."""
from pathlib import Path
import csv

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

here = Path(__file__).resolve().parent
def rows(name):
    with (here/(name+'.csv')).open(encoding='utf8') as f:
        return list(csv.DictReader(f))

tab = rows('noise_origin')
curves = rows('noise_origin_curves')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.right':False,
                     'axes.spines.top':False,'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'s12'})
fig,(a,b) = plt.subplots(1,2,figsize=(7.05,2.98))
fig.subplots_adjust(left=.108,right=.972,bottom=.208,top=.80,wspace=.365)
for ax,label in zip((a,b),'ab'):
    ax.set_axisbelow(True)
    ax.grid(axis='y',lw=.55,color='#dde5ec')
    ax.text(-.244,1.17,label,transform=ax.transAxes,fontweight='bold',fontsize=11)
for site,label,color,marker in [('voltage','ΔΨm','#ad4717','o'),('drive','Drive','#584581','s'),('pH','ΔpH','#006781','^')]:
    r = [v for v in tab if v['site']==site and v['mode']=='shared']
    x = [float(v['beta']) for v in r]
    y = np.array([float(v['sd_rate_mV_cycle']) for v in r])
    scale = y/np.array([float(v['sd_equiv_mV']) for v in r])
    limits = np.array([[float(v[k]) for v in r] for k in ('low','high')])*scale
    a.errorbar(x,y,yerr=abs(limits-y),color=color,marker=marker,lw=1.5,ms=4,capsize=3,label=label)
a.set(xlabel='Feedback gain β',ylabel='Rate SD at R = 0.5 (mV/cycle)',yscale='log',
      xticks=[1.05,1.15,1.25,1.35],xlim=(1.025,1.375),ylim=(.025,1.15))
a.set_yticks([.03,.05,.1,.2,.5,1],['0.03','0.05','0.1','0.2','0.5','1'])
a.legend(frameon=False,ncol=3,fontsize=7.5,loc='lower center',bbox_to_anchor=(.5,1.03),
         handlelength=1.45,columnspacing=1.25,handletextpad=.48)
sel = [v for v in curves if v['site']=='pH' and v['beta']=='1.15' and v['mode']=='independent']
ref = next(v for v in tab if v['site']=='pH' and v['beta']=='1.15' and v['mode']=='independent')
dx = float(ref['sd_rate_mV_cycle'])/float(ref['sd_equiv_mV'])
x = np.array([float(v['sd_equiv_mV'])*dx for v in sel])
a0,a1 = [np.array([int(v[k])/int(v['n']) for v in sel]) for k in ('original','reversed')]
b.axhline(0,color='#566575',lw=.7)
b.plot(x,a0+a1,color='#71528a',marker='s',ms=4,lw=1.6,label='Separated')
b.plot(x,a0-a1,color='#006781',marker='o',ms=3.3,ls='--',lw=1.6,label='Signed R')
b.set(xlabel='Rate SD (mV/cycle)',ylabel='Fraction or signed score',xlim=(-.01,.297),ylim=(-.09,1.06),
      xticks=[0,.05,.10,.15,.20,.25],yticks=[0,.25,.5,.75,1])
b.legend(frameon=False,ncol=2,fontsize=7.5,loc='lower center',bbox_to_anchor=(.5,1.03),handlelength=2,columnspacing=1.1)
fig.savefig(here/'FigS12.svg',metadata={'Date':None})
svg = here/'FigS12.svg'
svg.write_text('\n'.join(line.rstrip() for line in svg.read_text(encoding='utf8').splitlines())+'\n',
               encoding='utf8',newline='\n')
fig.savefig(here/'FigS12.pdf',metadata={'CreationDate': None})
fig.savefig(here/'FigS12.png',dpi=160)
fig.savefig(here/'FigS12.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
