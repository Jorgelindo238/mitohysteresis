"""Finite exposure to blockwise additive forcing of one gradient at a time.

Run python -B revision_srep/robustness/noise_origin.py --out PATH.
All comparisons use the same three gains, load and midpoint as Table S8.
"""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from stress import fixed, m

ROOT = Path(__file__).resolve().parent
BETA = (1.05, 1.15, 1.35)
LOAD = .75
BLOCK = 5
T = 500
RATE = m.K * (m.f / m.tau[0] + (1-m.f) / m.tau[1])
WEIGHTS = {
    'drive': m.K * m.a / m.tau,
    'voltage': np.array([RATE, 0.]),
    'pH': np.array([0., RATE])
}
# Scaling is for grid placement only. The outcome is determined by simulation.
GRID = np.array([0., .4, .6, .75, .85, .92, .96, 1., 1.04, 1.08, 1.15, 1.25, 1.4, 1.6, 2.])
SEEDS = (72001, 72002, 72003, 72004)


def base_grid(site):
    with (ROOT/'sigma50.csv').open(encoding='utf8') as f:
        refs = {float(r['beta']):float(r['sd50']) for r in csv.DictReader(f)
                if r['metric']=='recovered' and float(r['D'])==LOAD and
                int(r['T'])==T and float(r['block'])==BLOCK}
    scale = m.K / (WEIGHTS[site] @ m.tau)
    return np.array([refs[b] for b in BETA])[:,None]*scale*GRID


def simulate(site, levels, seed, n=128, step=.25, full=False):
    # Centered coordinates X = psi - fc, Y = Z_T delta_pH - (1-f)c.
    # Rows 0,1 receive the same schedule, rows 0,2 independent schedules.
    assert levels.shape[0]==len(BETA) and (levels>=0).all()
    g,_,mid,_,d = [np.array(a)[:,None,None] for a in zip(*(fixed(b,LOAD) for b in BETA))]
    beta = np.array(BETA)[:,None,None]
    coeff = WEIGHTS[site]
    assert np.isclose(coeff.sum(),RATE)
    rng = np.random.default_rng(seed)
    gap = d*np.array([1.,-1.,-1.])[:,None,None,None]
    x = np.broadcast_to(m.f*gap,(3,*levels.shape,n)).copy()
    y = x*((1-m.f)/m.f)
    rate_x, rate_y = coeff
    def source(p):
        return -m.A/m.V*p + m.K*beta*m.w*np.tanh(p/m.w)
    def rhs(x,y,z):
        j = source(x+y)
        return ((m.f*j-g*x)/m.tau[0]+rate_x*z,
                ((1-m.f)*j-g*y)/m.tau[1]+rate_y*z)

    def advance(z,steps):
        nonlocal x,y
        for _ in range(steps):
            a,b = rhs(x,y,z)
            c,e = rhs(x+step/2*a,y+step/2*b,z)
            h,j = rhs(x+step/2*c,y+step/2*e,z)
            k,l = rhs(x+step*h,y+step*j,z)
            x += step/6*(a+2*c+2*h+k)
            y += step/6*(b+2*e+2*j+l)
        assert x.min()>-m.f*m.c and y.min()>-(1-m.f)*m.c and (x+y).max()<m.V-m.c
        assert np.min(g*m.c+source(x+y)+(m.K*z if site=='drive' else 0.))>0

    assert BLOCK%step==0 and T%BLOCK==0
    for _ in range(T//BLOCK):
        draws = rng.standard_normal((2,n))
        advance(levels[...,None]*draws[[0,0,1],None,None,:], round(BLOCK/step))

    # At the quiet midpoint, negative potential relative to the saddle
    # prevents a trajectory from crossing X+Y=0. Continue until certified.
    def energy():
        return (g*(x*x/m.f+y*y/(1-m.f)) + m.A/m.V*(x+y)**2)/2 - (
            m.K*beta*m.w**2*np.log(np.cosh((x+y)/m.w)))
    elapsed = 0
    while energy().max()>=-1e-10 and elapsed<2000:
        advance(0.,round(10/step))
        elapsed += 10
    assert energy().max() < -1e-10
    high = x+y>0
    if full:
        advance(0.,round((2000-elapsed)/step))
        assert np.max(abs(abs(x+y)-d))<1e-5
        assert np.array_equal(high,x+y>0)
    # +1 retains orientation, -1 reverses it, 0 denotes the same basin.
    return high[0].astype(np.int8)-high[1:].astype(np.int8)


def crossing(grid, score):
    assert score[0]>.5 and score[-1]<.5
    k = np.flatnonzero(score<=.5)[0]
    weight = (score[k-1]-.5)/(score[k-1]-score[k])
    return grid[k-1]+weight*(grid[k]-grid[k-1])


def run(site):
    grid = base_grid(site)
    batches = [simulate(site,grid,seed) for seed in SEEDS]
    sample = np.concatenate(batches,axis=-1)
    refined = simulate(site,grid,SEEDS[0],step=.125)
    change = (refined!=batches[0]).sum(axis=-1)
    assert (sample[:,:,0,:]==1).all()
    n = sample.shape[-1]
    bootstrap = np.random.default_rng(82031).multinomial(n,np.ones(n)/n,size=1000)
    curves,summary = [],[]
    estimates = np.empty((len(BETA),2))
    for j,beta in enumerate(BETA):
        for arm,mode in enumerate(('shared','independent')):
            scores = sample[arm,j]
            means = scores.mean(axis=1)
            for a,values,delta in zip(grid[j],scores,change[arm,j]):
                curves.append(dict(site=site,beta=beta,mode=mode,sd_equiv_mV=a,
                    n=n,original=(values==1).sum(),reversed=(values==-1).sum(),
                    same=(values==0).sum(),changed_of_128=delta))
            root = crossing(grid[j],means)
            estimates[j,arm] = root
            roots = [crossing(grid[j],r) for r in (bootstrap @ scores.T)/n]
            low,high = np.quantile(roots,[.025,.975])
            summary.append(dict(site=site,beta=beta,mode=mode,sd_equiv_mV=root,
                low=low,high=high,sd_rate_mV_cycle=root*RATE,
                sd_pH_cycle=root*RATE/m.Z if site=='pH' else '',
                changed=change[arm,j].sum(),max_up=max(0.,max(np.diff(means)))))
    fresh = simulate(site,estimates,92003,n=256)
    for i,row in enumerate(summary):
        v = fresh[i%2,i//2,i%2]
        row.update(confirm_original=(v==1).sum(),confirm_reversed=(v==-1).sum(),
                   confirm_same=(v==0).sum(),confirm_score=v.mean())
    simulate(site,estimates,92004,n=32,full=True)
    print(site,estimates.tolist(),'changed',change.sum(),flush=True)
    return summary,curves


def write(path,rows):
    with path.open('w',encoding='utf8',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--jobs',type=int,default=3)
    args = parser.parse_args()
    assert __debug__ and args.out.resolve()!=ROOT
    args.out.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        result = list(pool.map(run,WEIGHTS))
    for j,name in enumerate(('noise_origin','noise_origin_curves')):
        write(args.out/(name+'.csv'),[r for site in result for r in site[j]])
