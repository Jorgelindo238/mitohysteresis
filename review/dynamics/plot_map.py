"""Render the paired period map and the three local parameter grids."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.colors import ListedColormap
import numpy as np
from check_map import paired, summary, GRID, local

grid = paired('grid', GRID)[2]
rows = summary(*paired('local', local()))
assert -1 not in grid.values() and not any(r['discordant'] for r in rows)
ink = '#153047'
mpl.rcParams.update({'font.size':10, 'text.color':ink, 'axes.labelcolor':ink,
                     'xtick.color':ink, 'ytick.color':ink, 'pdf.fonttype':42,
                     'axes.spines.top':False, 'axes.spines.right':False,
                     'axes.spines.left':False, 'axes.spines.bottom':False})
fig = plt.figure(figsize=(12,9.5))
fig.text(.045,.95,'Response period under repeated mitotic forcing',size=20,weight='bold')
fig.text(.045,.915,'A    Period in forcing cycles',weight='bold',size=13)
palette = ['#e5e7ea','#163f64','#226e92','#2e999b','#85c499','#f4d67a','#e79549','#bd5043','#742b51']
labels = ['Unresolved','1','2–4','5–8','9–16','17–32','33–64','65–128','129–256']
def key(ax, colors, names, **kw):
    ax.legend(handles=[Patch(facecolor=c,label=l) for c,l in zip(colors,names)],
              frameon=False,handlelength=1.2,handletextpad=.45,borderaxespad=0,**kw)
ax = fig.add_axes([.106,.523,.854,.323])
values = np.array([grid[k] for k in GRID]).reshape(101,61).T
colors = np.searchsorted([0,1,4,8,16,32,64,128,256],values)
ax.imshow(colors,origin='lower',extent=(22.375,47.625,44.5,105.5),
          interpolation='nearest',aspect='auto',cmap=ListedColormap(palette),vmin=0,vmax=8)
ax.set_xticks(np.arange(22.5,48,2.5))
ax.set_yticks([45,50,60,70,80,90,100,105])
ax.set_ylabel('Early M demand (% of nominal)',labelpad=9)
ax.set_xlabel('Threshold width (mV)',labelpad=6)
key(ax,palette,labels,ncol=9,loc='lower center',bbox_to_anchor=(.5,1.04),columnspacing=1.7)
for r in rows[::3]:
    x,y = r['width_mV'],100*r['demand_fraction']
    ax.plot(x,y,'o',ms=7,mfc='white',mec=ink,mew=1.4)
    ax.annotate('P'+str(r['period']),(x,y),xytext=(8,0),textcoords='offset points',
                va='center',weight='bold',size=9,bbox=dict(boxstyle='round,pad=.24',fc='white',ec=ink,lw=.5))
fig.text(.045,.43,'B    Sensitivity to small changes in both parameters',weight='bold',size=13)
fig.text(.045,.398,'Each bar covers 121 grid points including the centre. Numbers give the count matching the centre period.',size=10)
bars = ['#086e7d','#dc8e43','#e5e7ea']
for j in range(3):
    ax = fig.add_axes([.20+.262*j,.134,.211,.198])
    subset = sorted(rows[j::3], key=lambda r:(r['width_mV'],-r['demand_fraction']))
    r = subset[0]
    ax.set_title(f"±{r['half_width_mV']:g} mV,  ±{r['half_demand_pp']:g} pp",size=11,weight='bold',color=ink,pad=9)
    for i,r in enumerate(subset):
        left = 0
        for k,c in zip(('same_period','other_period','unresolved'),bars):
            ax.barh(i,r[k],height=.7,left=left,color=c)
            left += r[k]
        ax.text(126,i,str(r['same_period']),va='center',weight='bold')
        if j==0:
            ax.text(-5,i,f"{r['width_mV']} mV   {100*r['demand_fraction']:3.0f}%    P{r['period']}",
                    ha='right',va='center',size=10)
    ax.set(xlim=(0,139),ylim=(5.5,-.5),xticks=[],yticks=[])
    if j==1:
        key(ax,bars,['Same period','Other period','Unresolved'],loc='upper center',ncol=3,
            bbox_to_anchor=(.43,-.08),columnspacing=2.5)
fig.text(.045,.045,'pp = percentage points of nominal demand. Unresolved points did not meet the recurrence criterion for periods 1–256',size=9)
fig.text(.045,.024,'within 16,384 cycles. All simulations began from the same state. The map shows sampled periods without interpolation.',size=9)
fig.savefig('Bifurcation.pdf')
fig.savefig('Bifurcation.png',dpi=200)
