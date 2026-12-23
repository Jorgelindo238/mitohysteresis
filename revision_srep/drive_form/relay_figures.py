"""Main Figures 4 and 5. Redrawn from the archived nominal orbit, with no new simulation.

Reads artifacts/Fig3_source_data.csv and artifacts/Fig3_event_source_data.csv, which keep the earlier figure number.
"""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,FancyArrowPatch,Rectangle
here=Path(__file__).resolve().parent
root=here.parents[1]
plt.rcParams.update({'font.family':'Arial','mathtext.fontset':'custom','mathtext.rm':'Arial','mathtext.it':'Arial:italic',
                     'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'axes.labelpad':3,
                     'xtick.major.size':2.5,'ytick.major.size':2.5,'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'relay'})
# One colour per quantity in both figures. Gradient colours match Figure 2d.
INK,SLATE,PALE='#1F2A33','#515B6A','#F1F3F5'
SUPPLY,PSI,CHEM='#007A55','#005C9F','#BC5000'
DASH=(0,(2.6,1.3))
G_ATP,G_LEAK=.82,.22
ZT=2.303*8.314462618*310/96485.33212*1000      # mV per pH unit, as in the relay model
PHASES=[('G1',0,.25),('G1/S',.25,.4),('S/G2',.4,.8),('M',.8,1)]
def read(name):
    with (root/'artifacts'/name).open(encoding='utf8') as f:return list(csv.DictReader(f))
rows=read('Fig3_source_data.csv')[:-1]         # the last row repeats phase zero
col=lambda k:np.array([float(r[k]) for r in rows])
t,gain,load=col('cycle_coordinate'),col('etc_source_gain'),col('atp_return_load')
psi,chem,p=col('delta_psi_mV'),ZT*col('delta_pH'),col('delta_p_mV')
pump=col('pump_flux_equivalent')
back=(G_LEAK+G_ATP*load)*p/1000                # return in the normalized units of supply
events=[(float(e['time_cycles']),1000*float(e['threshold_v'])) for e in read('Fig3_event_source_data.csv')]
(off,p_off),(on,p_on)=events
assert abs(psi+chem-p).max()<1e-6
def save(fig,name):
    for ext in ('svg','pdf','png','tiff'):
        kw={'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}
        if ext in ('svg','pdf'):kw['metadata']={'Date' if ext=='svg' else 'CreationDate':None}
        fig.savefig(here/f'{name}.{ext}',dpi=600 if ext=='tiff' else 300,**kw)
    plt.close(fig)

def schematic():
    W,H=180,104
    fig=plt.figure(figsize=(W/25.4,H/25.4));ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,W),ylim=(0,H));ax.axis('off')
    def box(x,y,w,h,edge=SLATE,face='white',ls='-',lw=1.):
        ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=1.8',ec=edge,fc=face,lw=lw,ls=ls))
    def say(x,y,text,size=7.2,ha='center',color=INK,**k):ax.text(x,y,text,fontsize=size,ha=ha,va='center',color=color,**k)
    def arrow(a,b,color=SLATE,lw=1.5):
        ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=9,shrinkA=0,shrinkB=0,color=color,lw=lw))
    def imposed(x,y,w,h,v,name,color,ls):
        box(x,y,w,h,ls=(0,(3,2)))
        say(x+w/2,y+h-4,name,8,weight='bold')
        i=ax.inset_axes([x+4,y+6.5,w-8,h-14.5],transform=ax.transData);i.plot(t,v,color=color,lw=1.4,ls=ls)
        i.set(xlim=(0,1),ylim=(0,1.1));i.axis('off');i.axhline(0,color=SLATE,lw=.6)
        say(x+w/2,y+3.3,'one forcing cycle',7,color=SLATE)
    imposed(3,60,34,28,gain,'Imposed source gain',SUPPLY,'-')
    box(48,63,31,22,edge=SUPPLY,lw=1.4);say(63.5,79.5,'Proton supply',8,weight='bold');say(63.5,73.5,'regulated + residual');say(63.5,68.7,'falls as Δp rises')
    box(92,49,42,50,face=PALE,lw=.9);say(113,94.3,'$\\Delta p=\\Delta\\Psi_m+Z_T\\Delta$pH',8)
    box(95,72.5,36,17,edge=PSI,lw=1.4);say(113,84.3,'Electrical part, $\\Delta\\Psi_m$',7.6,weight='bold');say(113,77.8,'storage time 2 cycles')
    box(95,52,36,17,edge=CHEM,lw=1.4);say(113,63.8,'Chemical part, $Z_T\\Delta$pH',7.6,weight='bold');say(113,57.3,'storage time 5.4 cycles')
    box(145,50,32,21);say(161,65.8,'Proton return',8,weight='bold');say(161,60,'ATP-linked + leak');say(161,55.2,'rises with Δp')
    imposed(145,78,32,24,load,'Imposed ATP load',SLATE,DASH)
    arrow((37,74),(48,74));arrow((79,77),(95,81));arrow((79,71),(95,61))
    say(86,82.2,'78%',7,color=SLATE);say(85.5,62.5,'22%',7,color=SLATE)
    arrow((134,60.5),(145,60.5));arrow((161,78),(161,71))
    # The relay reads the sum and commands the supply
    box(72,4,64,36,edge=INK,lw=1.4);say(104,36,'Relay keeps the last threshold crossed',7.8,weight='bold')
    i=ax.inset_axes([85,13,43,19],transform=ax.transData);i.set_facecolor('none');i.axvspan(p_on,p_off,color='#E3E7EB',lw=0)
    i.plot([140,p_off],[1,1],color=INK,lw=1.6);i.plot([p_on,205],[0,0],color=INK,lw=1.6)
    for x,a,b in ((p_off,1,0),(p_on,0,1)):
        i.annotate('',xy=(x,b),xytext=(x,a),arrowprops=dict(arrowstyle='-|>',color=INK,lw=1.3,shrinkA=0,shrinkB=0,mutation_scale=8))
    i.text((p_on+p_off)/2,.5,'on or off,\nset by history',ha='center',va='center',fontsize=7,color=INK,linespacing=1.15)
    i.set(xlim=(140,205),ylim=(-.18,1.18),xticks=[p_on,p_off],yticks=[0,1]);i.set_yticklabels(['off','on'])
    i.tick_params(labelsize=7,pad=1.5);i.set_xlabel('Δp (mV)',fontsize=7,labelpad=0)
    arrow((113,49),(113,40),INK,1.7)
    ax.plot([72,63.5,63.5],[22,22,60],color=INK,lw=1.7,solid_joinstyle='round',solid_capstyle='butt');ax.add_patch(FancyArrowPatch((63.5,22),(63.5,63),arrowstyle='-|>',mutation_scale=9,shrinkA=0,shrinkB=0,color=INK,lw=1.7))
    say(60.5,45,'Command $q$',8,ha='right',weight='bold');say(60.5,39.8,'on: regulated + residual supply',ha='right');say(60.5,35.2,'off: residual supply only',ha='right')
    save(fig,'Fig4_relay')

def orbit():
    fig,ax=plt.subplots(4,1,figsize=(180/25.4,140/25.4),sharex=True,gridspec_kw={'height_ratios':[.8,1.3,1.05,1.05]})
    fig.subplots_adjust(left=.092,right=.835,top=.947,bottom=.082,hspace=.2)
    a,b,c,d=ax
    for letter,x in zip('abcd',ax):
        x.text(-.115,1.03,letter,weight='bold',transform=x.transAxes)
        for k,(n,lo,hi) in enumerate(PHASES):
            if k%2==0:x.axvspan(lo,hi,color=PALE,lw=0,zorder=0)
        for v in (off,on):x.axvline(v,color=SLATE,lw=.7,ls=(0,(2,2)),zorder=1)
    for n,lo,hi in PHASES:a.text((lo+hi)/2,1.06,n,ha='center',va='bottom',weight='bold',color=INK,transform=a.get_xaxis_transform())
    def label(x,y,text,color=None,ls='-',lw=1.6):
        k=x.get_yaxis_transform()
        if color:x.plot([1.012,1.04],[y,y],color=color,lw=lw,ls=ls,transform=k,clip_on=False)
        x.text(1.048 if color else 1.012,y,text,transform=k,va='center',fontsize=7.4,color=INK)
    a.plot(t,gain,color=SUPPLY,lw=1.6);a.plot(t,load,color=SLATE,lw=1.6,ls=DASH)
    label(a,load[-1],'ATP-linked load',SLATE,DASH);label(a,gain[-1],'Source gain',SUPPLY)
    a.set(ylabel='Imposed input',ylim=(0,1.12),yticks=[0,.5,1])
    b.plot(t,p,color=INK,lw=1.7)
    for v in (p_off,p_on):b.axhline(v,color=SLATE,lw=1,ls=DASH)
    label(b,p_off,'Switches off',SLATE,DASH,1);label(b,p_on,'Switches on',SLATE,DASH,1);label(b,p[-1],'Δp',INK)
    b.plot([off,on],[p_off,p_on],'o',ms=4.6,mfc='white',mec=INK,mew=1.2,zorder=5)
    for lo,hi,state in ((0,off,1),(off,on,0),(on,1,1)):
        b.add_patch(Rectangle((lo,197),hi-lo,6,fc=INK if state else 'white',ec=INK,lw=.8,zorder=3))
        b.text((lo+hi)/2,199.8,'on' if state else 'off',ha='center',va='center',fontsize=7.2,color='white' if state else INK,zorder=4)
    label(b,199.8,'Command q')
    b.set(ylabel='Δp (mV)',ylim=(150,204.5),yticks=[155,165,175,190])
    e,h=psi-psi.mean(),chem-chem.mean()
    c.axhline(0,color=SLATE,lw=.6);c.plot(t,e,color=PSI,lw=1.6);c.plot(t,h,color=CHEM,lw=1.6,ls=DASH)
    label(c,e[-1],'$\\Delta\\Psi_m$',PSI);label(c,h[-1],'$Z_T\\Delta$pH',CHEM,DASH)
    c.set(ylabel='Deviation (mV)',ylim=(-19,19),yticks=[-15,0,15])
    d.plot(t,pump,color=SUPPLY,lw=1.6);d.plot(t,back,color=SLATE,lw=1.6,ls=DASH)
    label(d,pump[-1],'Proton supply',SUPPLY);label(d,back[-1],'Proton return',SLATE,DASH)
    d.set(ylabel='Normalized flux',ylim=(0,.47),yticks=[0,.2,.4],xlabel='Position in forcing cycle',xlim=(0,1))
    fig.align_ylabels(ax);save(fig,'Fig5_orbit')
if __name__=='__main__':
    schematic();orbit()
    print('peak to peak mV: psi %.2f, chemical %.2f, dp %.2f'%(np.ptp(psi),np.ptp(chem),np.ptp(p)))
