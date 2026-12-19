"""English review figure. All inputs are simulation outputs."""
from reintegrate import read
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

plt.rcParams.update({"font.size":9,"font.family":"DejaVu Sans","text.color":"#13304a",
    "axes.labelcolor":"#13304a","axes.spines.top":False,"axes.spines.right":False,
    "axes.spines.left":False,"axes.edgecolor":"#acbac5","xtick.color":"#2e4760",
    "ytick.color":"#2e4760","pdf.fonttype":42})
fig,axes=plt.subplots(3,3,figsize=(13,8.5),gridspec_kw={'width_ratios':[1.65,1,1]})
fig.subplots_adjust(left=.083,right=.98,bottom=.157,top=.80,wspace=.22,hspace=.46)
colors=['#0a617b','#b64619']
fig.text(.025,.938,'Mitotic polarization under repeated forcing',size=19,weight='bold')
fig.text(.025,.89,'Early M minus late S/G2    ·    Positive values indicate an increase in membrane potential magnitude.',size=10)
fig.legend([Line2D([],[],color=c,marker=m,lw=1.3,markersize=5) for c,m in zip(colors,['o','s'])],
           ['Nominal','Reduced'],loc='upper right',bbox_to_anchor=(.985,.98),ncol=2,frameon=False,fontsize=10)
d=read('dop853.csv')
orb=read('orbits.csv')
for col,title in enumerate(['a    First 40 cycles from a common start','b    Nominal demand','c    Reduced demand']):
    fig.text(axes[0,col].get_position().x0,.842,title,weight='bold',size=11)
for i,w in enumerate([25,35,45]):
    for j,ax in enumerate(axes[i]):
        ax.set(ylim=(-7,11),yticks=[-5,0,5,10])
        ax.axhline(0,color='#899aa7',lw=.9)
        ax.tick_params(length=0,pad=4)
        ax.grid(axis='y',color='#d6e0e6',lw=.55)
        ax.set_axisbelow(True)
        if j==0:
            ax.set_ylabel(f'{w} mV band\nChange (mV)',weight='bold',labelpad=6)
            ax.axvspan(20.5,40.5,color='#f0f4f6',zorder=-5)
            ax.set(xlim=(.3,40.7),xticks=[1,5,10,15,20,25,30,35,40])
            if i==2:ax.set_xlabel('Simulated cycle')
        else:
            if i==2:ax.set_xlabel('Cycle within one period')
    for j,load in enumerate(['nominal','reduced']):
        color=colors[j]
        v=[float(x['contrast_mV']) for x in d if x['solver']=='strict' and x['load']==load and int(x['width'])==w]
        axes[i,0].plot(range(1,41),v,marker=['o','s'][j],ms=3.2,lw=1.05,color=color,mec='white',mew=.28,alpha=.93)
        ax=axes[i,j+1]
        y=np.array([float(x['contrast']) for x in orb if x['load']==load and int(x['width'])==w])
        n=len(y)
        x=np.arange(1,n+1)
        ax.vlines(x,0,y,color=color,lw=1 if n>40 else 2)
        ax.scatter(x,y,color=color,s=5 if n>40 else 19,marker=['o','s'][j],zorder=3)
        ticks={1:[1],4:[1,2,3,4],16:[1,4,8,12,16],28:[1,7,14,21,28],123:[1,30,60,90,123]}[n]
        pad=max(.55,n*.025)
        ax.set(xlim=(1-pad,n+pad),xticks=ticks)
        ax.set_title(f'Period {n}    /    {sum(y>0)} positive',loc='left',color=color,fontsize=9.5,weight='bold',pad=4)
fig.text(.025,.063,'Shading marks cycles 21–40. Columns b and c show one complete period after convergence. Their horizontal scales differ.',fontsize=9)
fig.text(.025,.033,'Demand is 0.82 throughout M in the nominal schedule and 0.41 in early M only in the reduced schedule. Simulations have no empirical time calibration.',fontsize=9)
fig.savefig('Attractors.png',dpi=180)
fig.savefig('Attractors.pdf')
plt.close(fig)
