import numpy as np, pytest
import forms as F
m=F.m
@pytest.mark.parametrize('b',[1.05,1.35])
def test_additive_matches_published_folds(b):
    for D in [.5,.65,.75,.85]:
        assert abs(F.width(F.additive,b,D)-2*m.fold(b,F.g(D))[1])<1e-6
@pytest.mark.parametrize('b',[1.05,1.15,1.35])
def test_ohmic_criteria(b):
    top=F.dJ0(m.c,b)                       # steepest source slope
    crit=(top-F.LEAK)/F.ATP
    assert abs(crit-(.65+m.K*(b-1)/.82))<1e-12
    assert F.width(F.additive,b,crit-.02)>0 and F.width(F.additive,b,crit+.001)==0
    ref=None
    for D in np.linspace(0,4,9):           # capacity folds never move in p
        q,y=F.folds(F.capacity,b,D)
        assert len(q)==2
        rel=(max(y)-min(y))/np.mean(y)
        ref=ref or (q.copy(),rel)
        assert np.max(abs(q-ref[0]))<2e-3 and abs(rel-ref[1])<1e-7
def test_no_feedback_no_folds():
    for curve in [F.additive,F.capacity]:
        for b in [0.,.9,.99]:assert F.width(curve,b,.65)==0
@pytest.mark.parametrize('method',['LSODA','Radau'])
def test_histories(method):
    want={.65:6.2279,.75:3.8066,.85:0.}
    for D,gap in want.items():
        for kind in ['additive','return']:
            x,y=F.pair(1.05,D,kind,method)[1]
            assert abs(abs(x.sum()-y.sum())-gap)<1e-3
            assert abs(x[0]/x.sum()-m.f)<1e-7
        x,y=F.pair(1.05,D,'capacity',method)[1]
        assert abs(x.sum()-y.sum())>5       # bistability survives load under a capacity drive
def test_respiration_direction():
    p=np.linspace(140,200,2001)
    for b in [1.05,1.35]:
        j,r=F.fluxes(p,b,.65,0.,'return')
        assert np.all(np.diff(j)<0)
        s,q=F.fluxes(p,b,.65,0.,'additive')
        assert np.any(np.diff(s)>0)
        assert np.allclose(j-r,s-q,atol=1e-9)  # identical net flux
def test_partial_capacity_restores_a_critical_load():
    r={(x['drive'],x['beta']):x['critical_D'] for x in F.critical()}
    assert all(r['capacity',b]=='' for b in [1.05,1.15,1.35])
    assert abs(r['additive',1.05]-.81325)<1e-3 and abs(r['additive',1.35]-1.79276)<1e-3
    assert all(isinstance(r['partial',b],float) for b in [1.05,1.15,1.35])
def test_capacity_invariance_needs_a_separable_return():
    w=[F.width(F.capacity,1.35,D,(172.5,6)) for D in (.02,.2,.65)]
    assert w[0]>w[1]>w[2]==0
def test_macrophage_pair_is_not_a_stable_uncoupling_sequence():
    need=[F.J0(p,1.35)/p for p in (177.5,168.7)]
    slope=[F.dJ0(p,1.35)-F.J0(p,1.35)/p for p in (177.5,168.7)]
    assert need[1]<need[0] and slope[0]<0<slope[1]
