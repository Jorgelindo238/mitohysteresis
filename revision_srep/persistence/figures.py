"""Vector panels generated entirely from the simulation tables."""
from pathlib import Path
import csv
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator,FixedFormatter
d=Path(__file__).resolve().parent
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.right':False,
'axes.spines.top':False,'axes.edgecolor':'#a8b7bf','axes.labelcolor':'#132c40',
'axes.titlecolor':'#132c40','xtick.color':'#384c5b','ytick.color':'#384c5b',
'axes.titleweight':'bold','svg.fonttype':'none','svg.hashsalt':'persistence'})
def read(name):
    with (d/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def export(fig,n):
    file=d/('FigS'+str(n)+'.svg')
    fig.savefig(file,metadata={'Date':None})
    plt.close(fig)
    s=file.read_text(encoding='utf8')
    s=s[s.index('<svg'):].replace('id="','id="s'+str(n)+'_').replace('url(#','url(#s'+str(n)+'_').replace('href="#','href="#s'+str(n)+'_')
    file.write_text('\n'.join(line.rstrip() for line in s.splitlines())+'\n',encoding='utf8',newline='\n')
def axes(ax,title):
    ax.grid(axis='y',color='#d8e1e5',linewidth=.6)
    ax.set_axisbelow(True)
    ax.tick_params(length=3)
    ax.set_title(title,loc='left',fontsize=10,pad=9)
fig,axs=plt.subplots(1,2,figsize=(7.9,3.65))
fig.subplots_adjust(left=.08,right=.975,top=.86,bottom=.32,wspace=.32)
for ax,i in zip(axs,[0,1]):
    axes(ax,['a   Recovery after one pulse','b   Command loop area'][i])
    data=read(['hold_controls','sweep'][i])
    for name,label,col,m,ls in [('relay','Relay','#174975','o','-'),('bistable','Bistable','#00756c','s','--'),('lag','Simple relaxation','#ac5314','D',':'),('filtered','Filtered relaxation','#803e90','^','-.')]:
        subset=[r for r in data if r['model']==name and float(r.get('scale',1))==1]
        x=[float(r[['hold_before_scaling','cycles_each_way'][i]]) for r in subset]
        y=[float(r[['single','area_mV'][i]]) for r in subset]
        ax.plot(x,y,color=col,marker=m,markersize=4.5,markerfacecolor='white',markeredgewidth=1.1,linestyle=ls,linewidth=1.65,label=label,clip_on=False)
    ax.set(xscale='log',ylabel=['Recovery gap (mV)','Area (mV)'][i],xlabel=['Common hold (cycles)','Duration per ramp (cycles)'][i])
    ax.set_ylim([(-.32,7.95),(-2,52)][i])
    ax.set_xticks([[.04,.2,1,10,100],[1,10,100,1000,10000]][i],[['0.04','0.2','1','10','100'],['1','10','100','1,000','10,000']][i])
    ax.minorticks_off()
fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.02),ncol=4,frameon=False,columnspacing=1.4)
export(fig,4)
fig,axs=plt.subplots(3,1,figsize=(7.85,4.9),sharex=True,sharey=True)
fig.subplots_adjust(left=.09,right=.975,bottom=.115,top=.9,hspace=.53)
for ax,width,letter in zip(axs,[25,35,45],'abc'):
    r=[v for v in read('repeat') if int(v['width_mV'])==width]
    y=[float(v['early_minus_pre_mV']) for v in r]
    x=range(1,41)
    axes(ax,f'{letter}   {width} mV threshold interval')
    ax.axvspan(20.5,40.5,color='#e8f0f5',zorder=-1)
    ax.bar(x,y,width=.72,color=['#077869' if v>0 else '#b04b1e' for v in y])
    ax.axhline(0,color='#344757',lw=.8)
    ax.set(xlim=(.5,40.5),ylim=(-5.5,10.5),yticks=[-5,0,5,10],xticks=[1,5,10,15,20,25,30,35,40])
    ax.text(.995,1.12,f'{sum(v>0 for v in y[20:])}/20 positive in shaded interval',color='#364e61',ha='right',transform=ax.transAxes)
fig.supylabel('Early M minus late S/G2    ΔΨm (mV)',x=.008,fontsize=10)
axs[-1].set_xlabel('Simulated cycle')
export(fig,5)
