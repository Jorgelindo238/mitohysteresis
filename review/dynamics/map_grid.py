"""Regular grid and paired local perturbations. Run from review/dynamics."""
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
import csv
import subprocess

COLUMNS='width_mV,demand_fraction,cycles,period,switches,positive,mean_mV,min_mV,max_mV,first_mV'.split(',')
ANCHORS=list(product([25,35,45],[.5,1.]))
GRID=list(product([i/4 for i in range(90,191)],[i/100 for i in range(45,106)]))
SCALES=[(.05,.002),(.005,.0002),(.0005,.00002)]
def box(w,f,dw,df):
    return [(round(w+i*dw,7),round(f+j*df,8)) for i,j in product(range(-5,6),repeat=2)]
def local():
    return sorted({point for w,f in ANCHORS for dw,df in SCALES for point in box(w,f,dw,df)})
def solve(points,fine=False):
    data=''.join(f'{w},{f}\n' for w,f in points)
    cmd=['node','scan.js']+(['--fine'] if fine else [])
    rows=list(csv.DictReader(subprocess.run(cmd,input=data,text=True,check=True,
        stdout=subprocess.PIPE).stdout.splitlines(),fieldnames=COLUMNS))
    assert [(float(r['width_mV']),float(r['demand_fraction'])) for r in rows]==points
    return rows
def compute(name,points,fine=False):
    # Keep input ordering deterministic across workers.
    batches=[points[i:i+48] for i in range(0,len(points),48)]
    with ThreadPoolExecutor(max_workers=5) as pool:
        work=[pool.submit(solve,b,fine) for b in batches]
        with Path(name+'.csv').open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=COLUMNS,lineterminator='\n')
            writer.writeheader()
            for i,job in enumerate(work):
                writer.writerows(job.result())
                f.flush()
                if i%20==0:print(name,i+1,len(work),flush=True)
if __name__=='__main__':
    compute('grid',GRID)
    compute('local',local())
    compute('local_fine',local(),True)
    compute('grid_fine',GRID,True)
