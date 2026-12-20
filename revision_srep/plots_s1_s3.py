"""Rebuild the vector figure layouts for Supplementary Figures S1 to S3."""
from pathlib import Path
import csv, json, math, html


D=Path(__file__).resolve().parent
R=D
M=R/"three_models"
O=R.parent/"Supplementary_Figures"
O.mkdir(exist_ok=True)
def rows(p):
    with p.open() as f:return list(csv.DictReader(f))
ink="#162E43"; muted="#486071"; grid="#D7E1E7"
blue="#185999"; orange="#B04B12"; green="#00776E"; purple="#795199"
cols=[blue,orange,green]
labels=["Ideal relay","Relaxation","Smooth bistability"]
def start(height):
    global a,H
    H=height
    a=[]
def txt(x,y,s,align="start",c=ink,b=0,size=21):
    a.append(["t",x,y,str(s),align,c,b,size])
def box(x,y,w,h,c):
    a.append(["b",x,y,w,h,c])
def line(points,c=ink,w=3):
    a.append(["l",[[round(i,3),round(j,3)] for i,j in points],c,w])
def dot(x,y,c,r=7):a.append(["d",x,y,c,r])
def title(y,s):
    txt(12,y,s,b=1,size=24)
def finish(i):
    w=1100
    head=f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{H}" viewBox="0 0 {w} {H}"><rect width="100%" height="100%" fill="white"/>'
    out=[head]
    for t,*args in a:
        if t=='t':
            x,y,s,align,c,b,fs=args
            out.append(f'<text x="{x}" y="{y}" text-anchor="{align}" font-family="Arial,sans-serif" font-size="{fs}" font-weight="{700 if b else 400}" fill="{c}">{html.escape(s)}</text>')
        if t=='l':
            pts,c,v=args
            out.append('<polyline points="'+' '.join(f'{x},{y}' for x,y in pts)+f'" stroke="{c}" stroke-width="{v}" fill="none" stroke-linejoin="round"/>')
        if t=='b':
            x,y,u,v,c=args
            out.append(f'<rect x="{x}" y="{y}" width="{u}" height="{v}" fill="{c}"/>')
        if t=='d':
            x,y,c,r=args
            out.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}"/>')
    out.append('</svg>')
    (O/f'FigS{[0,2,3,1][i]}.svg').write_text(''.join(out),encoding="utf8")

start(802)
title(30,"a    One or six excursions from the same starting state")
X=lambda t:225+t*1200
for y,split in [(143,False),(320,True)]:
    box(X(.285),y-68,480,136,"#ECF2F5")
    txt(12,y+7,"Six pulses" if split else "One pulse",b=1)
    for v,s in [(-51,"205"),(0,"172.5"),(51,"140")]:txt(209,y+v+7,s,"end",muted)
    for sign,c in [(-1,orange),(1,green)]:
        pts=[(X(0),y)]
        for t in ([i*.055 for i in range(6)] if split else [.225]):
            u=t+(.01 if split else .06)
            pts.extend([(X(t),y),(X(t),y+51*sign),(X(u),y+51*sign),(X(u),y)])
        pts.append((X(.685),y))
        line(pts,c,3.3)
    txt(X(.485),y-19,"Common hold","middle",muted)
txt(209,65,"Δp (mV)","end",muted)
for t in [0,.1,.2,.285,.5,.685]:txt(X(t),417,t,"middle",muted)
txt(644,452,"Time under clamp (cycles)","middle")
title(513,"b    Recovery gap in Δp after 0.05 cycle (mV)")
ref=rows(M/'six_reference.csv')
for i,s in enumerate(labels):
    x=360+273*i
    txt(x,570,s,"middle",cols[i],1)
    for j in [0,1]:
        y=602+j*75
        val=float(ref[2*i+j]['dp_mV'])
        box(x-116,y,232,46,"#F0F4F6")
        box(x-116,y+38,232*val/8,8,cols[i])
        txt(x,y+27,f"{val:.3f}" if val>.001 else "<0.001","middle",ink,1,24)
for j,s in enumerate(["One pulse","Six pulses"]):txt(12,630+75*j,s,b=1)
txt(244,775,"Bars share a 0–8 mV scale. Gap = low preparation − high preparation.",c=muted)
finish(1)

start(834)
title(32,"a    Timing contrast across 64 simulated bistable time constants")
r=rows(M/"speed_grid.csv")
for j,s in enumerate([.1,.3,1.,3.,10.]):
    sub=[z for z in r if z["model"]=="bistable" and float(z["scale"])==s]
    times=[float(z["tau"]) for z in sub]
    X=lambda t:198+863*math.log(t/.004)/math.log(125)
    y=89+j*54
    txt(165,y+30,f"{s:g}×","end",ink,1)
    edges=[.004]+[math.sqrt(t*u) for t,u in zip(times,times[1:])]+[.5]
    for l,h,z in zip(edges,edges[1:],sub):
        box(X(l),y,X(h)-X(l)+.15,44,green if float(z["fragmentation_mV"])>5 else "#DFE8EE")
txt(165,67,"Duration","end",muted)
for t in [.004,.01,.02,.05,.1,.2,.5]:txt(X(t),382,t,"middle",muted)
txt(630,418,"Bistable time constant (cycles)","middle")
for x,c,s in [(235,green,"Contrast > 5 mV"),(645,"#DFE8EE","Contrast ≤ 5 mV")]:
    box(x,447,33,20,c);txt(x+47,465,s)
title(531,"b    Tests exceeding 5 mV at any of five durations (%)")
for j,s in enumerate([1,4,8,16,32]):txt(335+j*164,582,s,"middle",ink,1)
txt(14,582,"Pairs per condition",c=muted)
for i,name in enumerate(["relay","lag","bistable"]):
    y=607+i*61
    txt(14,y+30,labels[i],c=cols[i],b=1)
    for j,z in enumerate([u for u in rows(M/"speed_noise.csv") if u["model"]==name]):
        x=335+j*164
        val=100*float(z["fraction"])
        box(x-71,y,142,40,"#F1F5F7")
        box(x-71,y+40,142*val/100,6,cols[i])
        txt(x,y+28,f"{val:.2f}" if val>=.01 else "<0.01","middle")
txt(14,820,"Contrast = single-pulse gap − six-pulse gap. Each entry pools 64,000 simulated tests.",c=muted)
finish(2)

start(832)
title(30,"a    Free trajectories under reversed input order")
txt(115,79,"Protonmotive force (mV)",c=muted)
X=lambda t:113+911*t
Y=lambda v:100+6*(195-v)
for v in [155,165,175,185,195]:
    line([(113,Y(v)),(1024,Y(v))],grid,2.5);txt(96,Y(v)+7,v,"end",muted)
for t in [0,.25,.5,.75,1]:txt(X(t),400,t,"middle",muted)
txt(570,437,"Cycle phase","middle")
for j,c in enumerate([blue,orange]):
    sub=[z for z in rows(R/'history/traces.csv') if z['pair']=='equal_two_inputs' and z['family']=='relay' and int(z['branch'])==j]
    pts=[(X(float(z['time'])),Y(float(z['pmf_mV']))) for z in sub]
    assert min(y for x,y in pts)>90 and max(y for x,y in pts)<380
    line(pts,c,4)
    txt(695+j*188,79,"Order "+("A" if not j else "B"),c=c,b=1)
    dot(X(.8),Y(179.210801 if not j else 173.045410),c)
dot(X(.75),Y(175.846632),ink,6)
txt(X(.75)-10,322,"Match at 0.75","middle",ink,1)
title(498,"b    Gaps between the two histories at fixed phases (mV)")
for j,label in enumerate(["At phase 0.75","At phase 0.80"]):
    txt(437+415*j,555,label,"middle",b=1)
for j,key in enumerate(["dp_gap_at_match_mV","dp_gap_at_080_mV"]):
    X=lambda v:514+j*415+v*10
    line([(X(0),568),(X(0),767)],grid,3)
    for i,z in enumerate(rows(M/"free_summary.csv")[:3]):
        y=604+66*i
        if not j:txt(12,y+7,labels[i],c=cols[i],b=1)
        v=float(z[key])
        line([(X(0),y),(X(v),y)],cols[i],6);dot(X(v),y,cols[i],9)
        txt(X(v)+(18 if v>=0 else -18),y+7,f"{v:.2f}".replace("-","−"),"start" if v>=0 else "end",c=ink,b=1)
txt(12,814,"Signed gap = order A − order B. Only the relay matches both coordinates at phase 0.75.",c=muted)
finish(3)
