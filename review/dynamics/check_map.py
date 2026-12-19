"""Check archived scans, replay selected points and tabulate local period retention."""
from math import isfinite
from map_grid import ANCHORS, GRID, SCALES, box, local, solve
from reintegrate import read, save
from flow import trajectory
from long_run import detect


def load_rows(name, points):
    rows = read(name + '.csv')
    keys = [(float(r['width_mV']), float(r['demand_fraction'])) for r in rows]
    assert keys == points and len(set(keys)) == len(keys)
    for r in rows:
        assert all(isfinite(float(v)) for v in r.values())
        p, n = int(r['period']), int(r['cycles'])
        assert n in (1024, 2048, 4096, 8192, 16384)
        assert 0 <= p <= 256 and (p or n == 16384)
        assert 0 <= int(r['positive']) <= (p or 768)
        assert float(r['min_mV']) <= float(r['mean_mV']) <= float(r['max_mV'])
    return dict(zip(keys, rows))


def classify(a, b):
    if a['period'] != b['period']:
        return -1
    if a['period'] == '0':
        return 0
    if any(a[k] != b[k] for k in ('positive', 'switches')):
        return -1
    if any(abs(float(a[k])-float(b[k])) >= 1e-6 for k in ('mean_mV','min_mV','max_mV')):
        return -1
    return int(a['period'])


def paired(name, points):
    a, b = [load_rows(name + suffix, points) for suffix in ('', '_fine')]
    labels = {k: classify(a[k], b[k]) for k in points}
    return a, b, labels


def summary(a, b, labels):
    rows = []
    for w, f in ANCHORS:
        p = labels[w, f]
        assert p > 0
        for dw, df in SCALES:
            keys = box(w, f, dw, df)
            values = [labels[k] for k in keys]
            resolved = [k for k in keys if labels[k] > 0]
            assert all((float(a[k]['mean_mV']) > 0) == (float(b[k]['mean_mV']) > 0) for k in resolved)
            rows.append(dict(width_mV=w, demand_fraction=f, period=p,
                             half_width_mV=5*dw, half_demand_pp=500*df,
                             points=len(values), same_period=values.count(p),
                             other_period=sum(v > 0 and v != p for v in values),
                             unresolved=values.count(0), discordant=values.count(-1),
                             resolved=len(resolved),
                             any_positive=sum(int(a[k]['positive']) > 0 for k in resolved),
                             mean_positive=sum(float(a[k]['mean_mV']) > 0 for k in resolved),
                             same_period_and_positive_count=sum(
                                 labels[k] == p and a[k]['positive'] == a[w,f]['positive'] for k in resolved)))
    return rows


if __name__ == '__main__':
    grid = paired('grid', GRID)
    zoom = paired('local', local())
    for name, (a, b, labels) in [('grid', grid), ('local', zoom)]:
        print(name, len(labels), 'unresolved', list(labels.values()).count(0),
              'discordant', list(labels.values()).count(-1))
        assert -1 not in labels.values(), 'Review discordances before reporting'
        for k in set(grid[0]) & set(zoom[0]):
            assert a[k] == grid[0][k] and b[k] == grid[1][k]
    for r in read('periods.csv'):
        key = (int(r['width']), 1.0 if r['load']=='nominal' else .5)
        assert classify(grid[0][key], dict(r, switches=r['total_switches'])) > 0
    probes = [(25,.70), (33,1.05), (35,.45), (37,.50)]
    points = ANCHORS + probes + [(22.5,.45), (47.5,1.05)]
    for fine in (False, True):
        for k, r in zip(points, solve(points, fine)):
            assert classify(grid[int(fine)][k], r) == grid[2][k]
            assert abs(float(r['first_mV']) - float(grid[int(fine)][k]['first_mV'])) < 1e-8
    for w, f in probes:
        data = list(trajectory(w, f, 1024))
        p = detect(data)
        assert p > 0 and p == grid[2][w, f]
        expected = grid[0][w, f]
        assert abs(data[0]['contrast'] - float(expected['first_mV'])) < 1e-8
        assert abs(sum(r['contrast'] for r in data[-p:])/p - float(expected['mean_mV'])) < 1e-7
    save('summary.csv', summary(*zoom))
    print('PASS: archived pairs, six reference orbits, 24 Node replays and four Python probes.')
