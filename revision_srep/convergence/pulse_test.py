"""Fixed-feedback pulse and release, plus an independent yeast lineage null."""
from math import exp, log
from two_state import a, c, span, K, g, solve_ivp, rhs, physical, np, diagnostics, save


def protocol(method, start_sign, b, D, width, compensate):
    """A common start on one attractor, then equal exposures in reverse order."""
    def step(z, u, t, load=g):
        s = solve_ivp(lambda t, q: rhs(q, b, u, load=load), (0, t), z,
                      method=method, rtol=2e-10, atol=2e-11)
        assert s.success
        physical(s.y, b, u)
        return s.y[:, -1]

    def write(z, first):
        return step(step(step(z, first, 5), -first, 5), 0, 2000)

    z0 = (c + start_sign * span(b)/2)*a
    initial = [write(z0, i) for i in (-8., 8.)]
    load = .22 + .82*D
    u = (load-g)*c/K if compensate else 0.
    release = [step(z, u, width, load) for z in initial]
    after = [step(z, 0, 2000) for z in release]
    # Each arm continues from its own final state, even if the two now coincide.
    again = [write(z, i) for z, i in zip(after, (-8., 8.))]
    row = dict(method=method, start=start_sign, beta=b, D=D, duration=width, drive=u)
    for label, pair in zip(('before','release','return','rewrite'), (initial,release,after,again)):
        row[label+'_A'] = sum(pair[0])
        row[label+'_B'] = sum(pair[1])
        for k,v in diagnostics(*pair).items():
            row[label+'_'+k] = v
    assert abs(row['before_dp'] - span(b)) < 1e-6
    assert abs(row['rewrite_dp'] - span(b)) < 1e-6
    for z in after:
        assert min(max(abs(z-(c+i*span(b)/2)*a)) for i in (-1,1)) < 1e-6
    return row


def lineage():
    # Bagamery et al., Curr Biol 2020, pedigree estimates, h^-1.
    # +/- 0.02 variations are a sensitivity analysis, not confidence bounds.
    for k1,k2 in [(0.18,0.08),(0.16,0.06),(0.20,0.10)]:
        for h in [0,3,6,12,18,24]:
            r = exp(-(k1+k2)*h)
            yield dict(R_to_A=k1,A_to_R=k2,h=h,remaining_fraction=r,
                       half_life_h=log(2)/(k1+k2))


if __name__ == '__main__':
    rows = []
    for start in (-1, 1):
        for b in (1.05,1.35):
            for D in (.55,.65,.75,.85):
                for comp in ([False,True] if D in (.75,.85) else [False]):
                    for t in (.1,.5,1.,5.):
                        pair = [protocol(m,start,b,D,t,comp) for m in ('LSODA','Radau')]
                        rows.extend(pair)
                        for key in pair[0]:
                            if key!='method':
                                assert abs(pair[0][key]-pair[1][key]) < 1e-5, (key,pair)
                        if b == 1.05:
                            same = (not comp and ((D in (.55,.75) and t>=1) or
                                                  (D==.85 and t>=.5)))
                            assert abs(pair[0]['return_dp']-(0 if same else span(b))) < 1e-6
    save('pulse_test',rows)
    save('lineage_null',list(lineage()))
    print('Verified',len(rows),'runs, two independent solvers')
    for r in rows[:48:2]:
        print(*[round(r[k],4) for k in ['D','duration','drive','release_dp','return_A','return_B','rewrite_dp']])
