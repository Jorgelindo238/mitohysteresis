"""Supplementary Figure S9. Only model predictions and analytical limits are shown."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from test_centre import here, read, m, np, frozen, drive, equilibria

def draw():
    plt.rcParams.update({'font.size':8.5,'axes.spines.right':False,'axes.spines.top':False,
                         'axes.linewidth':.8,'pdf.fonttype':42})
    fig,(a,b)=plt.subplots(1,2,figsize=(7.1,2.85))
    fig.subplots_adjust(left=.093,bottom=.21,top=.91,right=.965,wspace=.39)
    for ax,letter in zip((a,b),'ab'):
        ax.text(-.215,1.035,letter,transform=ax.transAxes,fontsize=12,fontweight='bold')
        ax.grid(axis='y',color='#e1e7e8',lw=.65)
        ax.set_axisbelow(True)
    k,n=frozen('free')[-2:]
    target=m.c+drive(500.,8.,k,n)
    zone,=[r for r in read(here/'zones.csv') if float(r['beta'])==1.35 and float(r['h'])>168.]
    l,r=[float(zone[key]) for key in ['from_uM','to_uM']]
    a.axvspan(l,r,alpha=.09,color='#007a84',lw=0)
    lines=[]
    for start,end,index,color,ls,name in [(360,r-.00001,-1,'#006a9b','-','Upper stable'),
                          (l+.00001,680,0,'#be5200','-','Lower stable'),
                          (l+.00001,r-.00001,1,'#525563','--','Unstable')]:
        x=np.linspace(start,end,451)
        y=[equilibria(1.35,target,drive(z,8.,k,n))[0][index] for z in x]
        lines+=a.plot(x,y,ls,lw=1.75,color=color,label=name)
    a.set(xlim=(360,680),ylim=(152,187),xticks=[400,500,600],
          xlabel='Chloramphenicol (µM)',ylabel='Equilibrium Δp (mV)')
    a.legend(frameon=False,fontsize=7.2,loc='upper right',handlelength=1.6)
    data=read(here/'loops.csv')
    for gain,h,color,ls,marker in [(1.35,target,'#006a9b','-','o'),(.75,target,'#525563',':','s'),
                                   (1.35,145.51,'#be5200','--','^')]:
        series=[(float(q['T']),float(q['area'])) for q in data if float(q['beta'])==gain and
                abs(float(q['h'])-h)<1e-6 and int(q['cycle'])==3]
        b.loglog(*zip(*series),ls,marker=marker,lw=1.55,ms=4,color=color,label=f'β = {gain}, h = {h:.1f} mV')
    b.axhline(m.limit(1.35),ls=':',color='#006a9b',lw=.9)
    b.set(xlim=(70,1.5e6),ylim=(.00012,250),xlabel='Cycles per sweep leg',ylabel='Loop area (mV²)')
    b.legend(frameon=False,fontsize=7.1,loc='lower left',handlelength=1.5,borderaxespad=.3)
    fig.savefig(here/'FigS9.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
    fig.savefig(here/'FigS9.png',dpi=300)
    fig.savefig(here/'FigS9.pdf')
    plt.close(fig)

if __name__=='__main__':draw()
