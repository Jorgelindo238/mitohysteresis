"""Estimate finite-exposure noise tolerance of the two established branches.

Run from a clean extraction with python -B revision_srep/robustness/sigma50.py
--out PATH. No model changes or digitized inputs. Times are normalized cycles.
"""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from stress import fixed, m

GRID = [(b, D) for b in (1.05, 1.15, 1.35) for D in (.65, .75, .85)]
PAIRS = [(b, D) for b, D in GRID if fixed(b, D)[4] > 0]
BLOCKS = (.5, 2., 5.)
TIMES = (100, 500)


def simulate(block, levels, n, seed, step=.25, times=TIMES, full=False):
    """Same Gaussian innovations across cases and amplitudes, independent columns."""
    beta = np.array([b for b, _ in PAIRS])[:, None, None]
    g, _, u, _, d = [np.array(a)[:, None, None] for a in zip(*(fixed(*p) for p in PAIRS))]
    assert levels.shape[0] == len(PAIRS) and np.all(levels >= 0)
    rng = np.random.default_rng(seed)
    shape = (2, *levels.shape, n)
    x = np.broadcast_to(m.f*(m.c + np.array([1., -1.])[:, None, None, None]*d), shape).copy()
    y = x*((1-m.f)/m.f)
    first = np.full(shape[1:], np.inf)

    def rhs(x, y, v):
        p = x+y
        j = m.A*(1-p/m.V) + m.K*(v + beta*m.w*np.tanh((p-m.c)/m.w))
        return (m.f*j-g*x)/2., ((1-m.f)*j-g*y)/5.4

    def advance(x, y, v, t):
        steps = round(t/step)
        assert steps*step == t
        for _ in range(steps):
            a,b = rhs(x,y,v)
            c,e = rhs(x+step/2*a,y+step/2*b,v)
            f,j = rhs(x+step/2*c,y+step/2*e,v)
            k,l = rhs(x+step*f,y+step*j,v)
            x += step/6*(a+2*c+2*f+k)
            y += step/6*(b+2*e+2*j+l)
        assert x.min()>0 and y.min()>0 and (x+y).max()<m.V
        assert (rhs(x,y,v)[0]*2+g*x).min()>0

    def settle(x, y):
        # At the unperturbed midpoint the saddle energy is zero. Once
        # strictly below it, a gradient trajectory cannot cross p=c.
        # Only integrate unresolved endpoints further, using the same law.
        X, Y = x-m.f*m.c, y-(1-m.f)*m.c
        G, B = (np.broadcast_to(a,x.shape) for a in (g,beta))
        def energy(X,Y,G,B):
            z = (X+Y)/m.w
            return (G*(X**2/m.f+Y**2/(1-m.f)) + m.A/m.V*(X+Y)**2)/2 - m.K*B*m.w**2*np.log(np.cosh(z))
        side = np.sign(X+Y)
        mask = energy(X,Y,G,B) >= -1.e-10
        a,b,h,q = (r[mask] for r in (X,Y,G,B))
        index = np.flatnonzero(mask)
        def centered(x,y):
            j = -m.A/m.V*(x+y) + m.K*q*m.w*np.tanh((x+y)/m.w)
            return (m.f*j-h*x)/2, ((1-m.f)*j-h*y)/5.4
        for i in range(round(2000/step)):
            if not len(a):
                break
            r,s = centered(a,b)
            c,e = centered(a+step/2*r,b+step/2*s)
            f,j = centered(a+step/2*c,b+step/2*e)
            k,l = centered(a+step*f,b+step*j)
            a += step/6*(r+2*c+2*f+k)
            b += step/6*(s+2*e+2*j+l)
            if (i+1)%4 == 0:
                done = energy(a,b,h,q)<-1.e-10
                side.flat[index[done]] = np.sign(a[done]+b[done])
                a,b,h,q,index = [v[~done] for v in (a,b,h,q,index)]
        assert not len(a), "Undecided basin at quiet horizon"
        if full:
            xc,yc = x.copy(),y.copy()
            advance(xc,yc,u,2000.)
            assert np.array_equal(np.sign(xc+yc-m.c),side)
            assert np.max(abs(abs(xc+yc-m.c)-d)) < 1.e-5
        assert np.all(side[0]>=side[1])
        return side[0] > side[1]

    results = {}
    for i in range(1,round(max(times)/block)+1):
        t = i*block
        v = u + levels[...,None]*rng.standard_normal(n)
        advance(x,y,v,block)
        p = x+y
        first = np.where((p[0]<=m.c)|(p[1]>=m.c),np.minimum(t,first),first)
        if t in times:
            results[t] = (settle(x,y),first>t)
    assert len(results)==len(times)
    return results


def pilot(block):
    lo = np.full((len(PAIRS),2),.005)
    hi = np.full_like(lo,4.)
    for _ in range(9):
        levels = np.sqrt(lo*hi)
        sims = simulate(block,levels,96,62219+int(block*10))
        for j,t in enumerate(TIMES):
            remain = sims[t][0][:,j].mean(-1)>.5
            lo[:,j] = np.where(remain,levels[:,j],lo[:,j])
            hi[:,j] = np.where(remain,hi[:,j],levels[:,j])
    centers = np.sqrt(lo*hi)
    print(block, centers.tolist(),flush=True)
    return centers

def crossing(grid, probability):
    """First downward 50% crossing, linear in SD, no extrapolation."""
    assert probability[0] > .5 and probability[-1] < .5
    i = np.flatnonzero(probability<=.5)[0]
    return grid[i-1] + (grid[i]-grid[i-1])*(probability[i-1]-.5)/(probability[i-1]-probability[i])


def run(block):
    centers = pilot(block)
    factors = np.array([.35,.60,.78,.86,.92,.96,1.,1.04,1.08,1.15,1.30,1.55])
    levels = np.sort((centers[:,:,None]*factors).reshape(len(PAIRS),-1),axis=1)
    n = 512
    seed = 39180+int(10*block)
    # Four independent batches of 128, with identical within-batch paths across amplitudes.
    batches = [simulate(block,levels,128,seed+100*j) for j in range(4)]
    strict = simulate(block,levels,128,seed,.125)
    boot = np.random.default_rng(seed+4000).multinomial(n,np.ones(n)/n,size=1000)
    curves,summary = [],[]
    for t in TIMES:
        for metric,key in enumerate(('recovered','uninterrupted')):
            x = np.concatenate([b[t][metric] for b in batches],axis=-1)
            for j,(beta,D) in enumerate(PAIRS):
                y = x[j]
                p = y.mean(axis=1)
                grid = levels[j]
                change = np.sum(strict[t][metric][j]!=y[:,:128],axis=1)
                for s,k,delta in zip(grid,y.sum(axis=1),change):
                    curves.append(dict(beta=beta,D=D,block=block,T=t,metric=key,sd_mV=s,n=n,success=k,changed_of_128=delta))
                estimate = crossing(grid,p)
                # Paired bootstrap resamples whole Gaussian schedules across all SDs.
                probs = (boot @ y.T)/n
                roots = [crossing(grid,r) for r in probs]
                l,h = np.quantile(roots,[.025,.975])
                summary.append(dict(beta=beta,D=D,block=block,T=t,metric=key,sd50=estimate,
                    low=l,high=h,max_up=max(0.,max(np.diff(p))),changes=change.sum()))
    # Out-of-sample check of both fitted endpoints with fresh Gaussian schedules.
    probe = np.array([s['sd50'] for s in summary]).reshape(4,-1).T
    test = simulate(block,probe,256,seed+7000)
    for col in range(4):
        for j in range(len(PAIRS)):
            s = summary[col*len(PAIRS)+j]
            s['confirmed_of_256'] = test[s['T']][col%2][j,col].sum()
    # Compare the energy check with an explicit 2000-cycle washout for the primary cases.
    simulate(block,probe[:,2:3],32,seed+8000,times=(500,),full=True)
    print('completed',block,flush=True)
    return summary,curves


def save(file,rows):
    with file.open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


if __name__ == '__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--jobs',type=int,default=3)
    args=ap.parse_args()
    assert __debug__ and args.out.resolve()!=Path(__file__).resolve().parent
    args.out.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        results=list(pool.map(run,BLOCKS))
    for j,name in enumerate(('sigma50','sigma50_curves')):
        save(args.out/(name+'.csv'),[r for task in results for r in task[j]])
