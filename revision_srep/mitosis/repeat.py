"""Supplementary Fig. S5 and Table S3. Independent runs at each threshold width."""
from simulate import ElectrochemicalParameters, replace, program, simulate_cycle, folder, csv, np
from concurrent.futures import ProcessPoolExecutor

def series(width):
    p = replace(ElectrochemicalParameters(), hysteresis_on_v=.1725-width/2000,
                hysteresis_off_v=.1725+width/2000)
    run = simulate_cycle(p, forcing_program=program(True), cycles=40, steps_per_cycle=4000,
                         initial_delta_psi=.1260748890975138,
                         initial_delta_ph=.5999568054471845, initial_relay=1)
    psi = run['delta_psi'][:-1].reshape(40,4000)*1000
    def contrast(a):
        k=a.shape[1]//10
        return a[:,8*k:9*k].mean(axis=1)-a[:,7*k:8*k].mean(axis=1)
    y = contrast(psi)
    coarse = contrast(psi[:,::4])
    print(width,y[0],sum(y[20:]>0),min(y[20:]),max(y[20:]),max(abs(y-coarse)),flush=True)
    return [(width,i+1,v,c) for i,(v,c) in enumerate(zip(y,coarse))]

if __name__ == '__main__':
    with ProcessPoolExecutor(max_workers=3) as pool:
        rows = [row for group in pool.map(series, (25,35,45)) for row in group]
    with (folder.parent/'persistence/repeat.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(('width_mV','cycle','early_minus_pre_mV','coarse_mV'))
        w.writerows(rows)
