"""Challenge the shared initial condition, including starts at each attracting equilibrium."""
from two_state import *
rows=[]
for b in [1.05,1.35]:
    for start in [-span(b)/2,-1,0,1,span(b)/2]:
        for duration in [.1,1.,5.]:
            z=(c+start)*a
            seq=[run(run(z,b,i,duration),b,-i,duration) for i in [-8.,8.]]
            ends=[run(x,b,0,2000) for x in seq]
            rows.append(dict(beta=b,offset=start,duration=duration,**diagnostics(*ends)))
save('offset',rows)
for r in rows:print(r['beta'],round(r['offset'],3),r['duration'],round(r['dp'],4))
