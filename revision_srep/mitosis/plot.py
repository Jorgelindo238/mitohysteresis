"""Plot simulation outputs only."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
D=Path(__file__).resolve().parent
def read(name):
    with (D/name).open() as f:return list(csv.DictReader(f))
rows=read('metrics.csv')
loads=read('loads.csv')
blue,orange='#126480','#ac470f'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.spines.right':False,
    'axes.spines.top':False,'axes.labelcolor':'#172e40','axes.edgecolor':'#8899a4',
    'xtick.color':'#273747','ytick.color':'#273747','axes.titlepad':10,'pdf.fonttype':42})
fig,axs=plt.subplots(2,2,figsize=(7.05,5.45))
fig.subplots_adjust(left=.11,right=.97,bottom=.10,top=.84,wspace=.37,hspace=.68)
for ax,letter in zip(axs.flat,'abcd'):
    ax.text(-.20,1.06,letter,transform=ax.transAxes,fontweight='bold',fontsize=11)
    ax.grid(axis='y',color='#e4ebed',lw=.6)
    ax.set_axisbelow(True)
a=axs[0,0]
a.axvspan(.8,.9,color='#eff1f4')
for i,(kind,col,lin,m) in enumerate([('Nominal',blue,'-','o'),('Reduced',orange,'--','s')]):
    v=[r for r in loads if r['load']==kind]
    a.plot([float(r['phase']) for r in v],[float(r['demand']) for r in v],lw=2 if not i else 1.5,c=col,ls=lin)
    dat=[r for r in rows if r['load']==kind]
    assert [int(r['width_mV']) for r in dat]==[25,35,45]
    for ax,key in zip(list(axs.flat)[1:],['return_ratio','change_mV','peak_gap_mV']):
        ax.scatter([j+(.08 if i else -.08) for j in range(3)],[float(r[key]) for r in dat],color=col,marker=m,s=27,zorder=3)
a.set(xlim=(.7,1.),ylim=(.35,1.02),xticks=[.7,.8,.9,1.],yticks=[.4,.6,.8,1],xlabel='Cell-cycle phase',ylabel='Relative demand')
for x,label in [(.75,'Late S/G2'),(.85,'Early M'),(.95,'Late M')]:
    a.text(x,.94,label,ha='center',va='center',fontsize=7.5,color='#354f62')
for ax,y,lim,base in zip(list(axs.flat)[1:],['Early M to late S/G2 ratio','Change in ΔΨm (mV)','Peak Δp gap (mV)'],[(0,1.35),(-7,10),(0,38)],[1,0,None]):
    if base is not None:ax.axhline(base,color='#8c9398',ls=':',lw=1)
    ax.set(xticks=[0,1,2],xticklabels=['25','35','45'],xlabel='Threshold width (mV)',ylabel=y,xlim=(-.55,2.55),ylim=lim)
from matplotlib.lines import Line2D
fig.legend([Line2D([],[],color=blue,marker='o',lw=1.8,ms=5),Line2D([],[],color=orange,marker='s',lw=1.5,ls='--',ms=5)],
           ['Nominal demand','50% lower demand in early M'],loc='upper center',ncol=2,frameon=False,bbox_to_anchor=(.53,.985))
fig.savefig(D/'Fig7_simulated.pdf')
fig.savefig(D/'Fig7_simulated.png',dpi=180)
fig.savefig(D/'Fig7_simulated.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
# Publication TIFF without an alpha channel.
with Image.open(D/'Fig7_simulated.tiff') as im:
    flat=im.convert('RGB')
    dpi=im.info['dpi']
flat.save(D/'Fig7_simulated.tiff',dpi=dpi,compression='tiff_lzw')
plt.close(fig)
