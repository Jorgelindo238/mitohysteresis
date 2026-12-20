"""Model curves only. Render Supplementary Fig. S8 from the two original states."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import transfer as t
from constraint import m, np, here, read

def draw():
    row, = [r for r in read(here/'transfer.csv') if (float(r['beta']),float(r['U']),r['map'],
                 r['omit500'],float(r['T'])) == (.75,8.,'free','0',1.)]
    params=[float(row[k]) for k in ('lo','hi','width','k','n')]
    saved=t.times
    try:
        t.times=np.r_[np.linspace(0,12,241),2000.]
        y=t.predict(.75,8.,params)
        gap=100*(y[:-1,:,0]-y[:-1,:,1])
        times=t.times[:-1]
    finally:
        t.times=saved
    assert abs(gap[20,3]-100*float(row['gap500']))<1.e-5
    plt.rcParams.update({'font.size':8.5,'axes.spines.right':False,'axes.spines.top':False,
                         'axes.linewidth':.8,'pdf.fonttype':42})
    fig,(a,b)=plt.subplots(1,2,figsize=(7.1,2.75))
    fig.subplots_adjust(left=.105,bottom=.2,top=.91,right=.973,wspace=.36)
    for ax,letter in zip((a,b),'ab'):
        ax.text(-.22,1.03,letter,transform=ax.transAxes,fontsize=12,fontweight='bold')
        ax.grid(axis='y',color='#e1e7e8',lw=.65)
        ax.set_axisbelow(True)
    x=np.linspace(160.,185.,501)
    for beta,color,style in [(0,'#555965',':'),(.75,'#006a9b','-'),(1.05,'#cb5b07','--'),(1.35,'#782c79','-.')]:
        v=[(m.source(p,beta,0)-m.source(m.c,beta,0))/m.K for p in x]
        a.plot(x,v,style,lw=1.8,color=color,label=f'β = {beta:g}')
    a.set(xlim=(160,185),ylim=(-10,10),xlabel='Protonmotive force (mV)',ylabel='[J(p) − J(c)] / K (mV)')
    a.legend(frameon=False,ncol=2,fontsize=7.3,loc='upper right',columnspacing=1.)
    for i,color,ls in [(3,'#006a9b','-'),(1,'#cb5b07','--')]:
        b.plot(times,gap[:,i],ls,lw=2,color=color,label=f'{t.C[i]:g} µM')
    b.set(xlim=(0,12),ylim=(-1,42),xlabel='Common hold (normalized cycles)',ylabel='Recovery gap (percentage points)')
    b.legend(frameon=False,loc='upper right')
    fig.savefig(here/'FigS8.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
    fig.savefig(here/'FigS8.png',dpi=300)
    fig.savefig(here/'FigS8.pdf')
    plt.close(fig)

if __name__=='__main__':draw()
