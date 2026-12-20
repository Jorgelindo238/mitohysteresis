"""Numerical and reporting contracts for the simulated mitosis revision."""
import csv
from pathlib import Path

import numpy as np
import pytest
from revision_srep.mitosis.simulate import metrics, program
from revision_srep.supplement import build

R = Path(__file__).resolve().parents[1] / 'revision_srep'

def read(name):
    with (R/name).open(encoding='utf8') as f:
        return list(csv.DictReader(f))

def test_s1_lag_control():
    from revision_srep.three_models.lag_control import replay

    rows = {r['cycles_since_match']: r for r in replay()}
    assert abs(rows[0]['psi_gap_mV']) < 1e-8
    assert abs(rows[0]['pH_gap']) < 1e-10
    assert rows[0]['command_gap'] == pytest.approx(.0058950217)
    page = build().split('</article>', 1)[0]
    for t, expected in [(.05, .02903951274), (.20, .08836739904)]:
        gap = rows[t]['pmf_gap_mV']
        assert gap == pytest.approx(expected, abs=1e-8)
        assert f'{gap:.4f} mV' in page
    assert abs(rows[40]['pmf_gap_mV']) < 1e-6
    assert abs(rows[40]['command_gap']) < 1e-8

def test_only_early_m_demand_changes():
    a, b = program(False), program(True)
    assert a.source_start == b.source_start and a.source_end == b.source_end
    assert a.boundaries == b.boundaries == (0.,.25,.4,.8,.9,1.)
    assert a.demand_start[-2:] == (.82,.82)
    assert b.demand_start[-2:] == (.41,.82)
    for u,v in [(a.demand_start,b.demand_start),(a.demand_end,b.demand_end)]:
        assert u[:3] == v[:3] and u[4] == v[4] and v[3] == u[3]/2

def test_nominal_width_recomputed():
    rows = read('mitosis/metrics.csv')
    assert len(rows)==6
    for reduced in (False,True):
        label = 'Reduced' if reduced else 'Nominal'
        r, = [a for a in rows if a['width_mV']=='35' and a['load']==label]
        for key, val in metrics(35,reduced,4000).items():
            assert val == pytest.approx(float(r[key]),abs=1e-7)
    assert max(float(r['abs_diff_peak_gap_mV']) for r in rows)<.002

def test_repeated_forcing_and_supplement():
    rows = read('persistence/repeat.csv')
    assert len(rows)==120
    si=build()
    assert '{{' not in si and si.count('<svg')==7
    assert 'Supplementary Fig. S11.' in si and 'Supplementary Table S9.' in si
    for w,n in ((25,10),(35,3),(45,8)):
        group=[r for r in rows if int(r['width_mV'])==w]
        x=np.array([float(r['early_minus_pre_mV']) for r in group])
        y=np.array([float(r['coarse_mV']) for r in group])
        first,=[r for r in read('mitosis/metrics.csv') if int(r['width_mV'])==w and r['load']=='Reduced']
        assert x[0]==pytest.approx(float(first['change_mV']),abs=1e-8)
        assert sum(x[20:]>0)==n and f'>{n} of 20<' in si
        assert np.array_equal(np.sign(x),np.sign(y))
        assert max(abs(x-y))<.051


def test_noise_thresholds_and_table():
    from revision_srep.robustness.check_sigma50 import check

    summary, _ = check(R/'robustness')
    html = build()
    for (beta, load, block, time, metric), row in summary.items():
        if metric=='recovered' and time=='500':
            cell = '{:.4f} ({:.4f}–{:.4f})'.format(*(float(row[k]) for k in ('sd50','low','high')))
            assert cell in html
            assert float(row['sd50']) < float(summary[beta,load,block,'100',metric]['sd50'])
            assert float(row['sd50']) >= float(summary[beta,load,block,time,'uninterrupted']['sd50'])


def test_noise_origin_scores_and_table():
    from revision_srep.robustness.check_origin import check

    results, counts = check(R/'robustness')
    si = build()
    assert 'Supplementary Fig. S12.' in si and 'Supplementary Table S10.' in si
    for row in results:
        assert f"{float(row['sd_rate_mV_cycle']):.4f} (" in si
    for mode in ('shared','independent'):
        for site in ('drive','voltage','pH'):
            series = [float(r['sd_rate_mV_cycle']) for r in results
                      if r['site']==site and r['mode']==mode]
            assert np.all(np.diff(series)>0)
    point = [r for r in counts if (r['site'],r['mode'],r['beta'])==('pH','independent','1.15')][-1]
    assert (int(point['original']),int(point['reversed'])) == (131,139)
