from challenge import *
if not __debug__:raise RuntimeError('Do not disable assertions')
for name,n in [('load',14),('hold',1608),('ramps',72),('challenge',36),('repeat',18),('redistribution',801)]:assert len(read(name))==n
for b in betas:
    v=[x for x in read('hold') if float(x['beta'])==b]
    assert max(abs(float(x['dx'])+Z*float(x['dph'])-float(x['dp'])) for x in v)<1e-9
    if b!=1:assert abs(float(v[-1]['dp'])-span(b))<1.e-6
    else:assert .06<float(v[-1]['dp'])<.07
    x=hold(b,'Radau')
    assert max(abs(float(a1['dp'])-a2['dp']) for a1,a2 in zip(v,x))<2.e-6
    r=[x for x in read('ramps') if float(x['beta'])==b and int(x['n'])==3]
    assert max(float(x['closure']) for x in r)<1e-6
    assert np.all(np.diff([float(x['area']) for x in r])<0)
    assert abs(float(r[-1]['area'])-limit(b))<.12
    if b>=1:
        replay=ramp(b,1e4,'Radau')[-1]
        assert abs(replay['area']-float(r[3]['area']))<1e-4
# Table 1 and Supplementary Table S4. U(v) = h times the reference
# curve at gain beta/h, so the limiting area scales by h as well.
areas=[]
for D in (.65,.75,.85):
    load=.22+.82*D
    h=1+(load-g)/K
    area=limit(1.05,load)
    assert abs(area-h*limit(1.05/h))<1.e-10
    areas.append(area)
assert [round(a,4) for a in areas]==[.7131,.1045,0.]
def margin(D):
    # Hold the drive at the unrounded midpoint for D = 0.75.
    load=.22+.82*D
    return fold(1.05,load)[1]-abs(load-(.22+.82*.75))*c/K
lo=brentq(margin,.74,.75)
hi=brentq(margin,.75,.76)
assert (round(lo,6),round(hi,6))==(.749732,.750265)
assert margin(.75)>0 and margin(.749)<0 and margin(.751)<0
print('Table 1 limiting areas (mV^2)',areas,'and open load interval at fixed drive',lo,hi)
for x in read('challenge'):
    D=float(x['D'])
    h=1+.82*(D-.65)/K
    gap=float(x['dp'])
    expected=span(1.05/h) if int(x['centred']) or D==.65 else 0.
    assert abs(gap-expected)<2.e-6,(x,expected)
for x in read('repeat'):
    assert abs(float(x['dp'])-span(float(x['beta'])))<1e-6
assert all(v['xend']==z['x0'] and v['yend']==z['y0'] for v,z in zip(read('repeat'),read('repeat')[1:]))
r=redistribution('Radau')
assert abs(r[0]['dp'])<1e-7 and abs(r[0]['dx']-2.414809)<1e-5
assert abs(min(v['dp'] for v in r)+.354055)<1.e-5
c1=read('cycle')
assert len(c1)==1920
for j in range(0,len(c1),320):
    assert max(abs(float(c1[i]['dp'])-float(c1[i+160]['dp'])) for i in range(j,j+160))<1.e-5
    for v in (c1[j+159],c1[j+319]):
        expected=15.872129 if v['beta']=='1.35' and v['early_M']=='0.82' else 0.
        assert abs(float(v['dp'])-expected)<1e-6 and float(v['drift'])<1e-6
        if not expected: assert float(v['distance'])<1e-6
st=read('stability')
assert len(st)==8 and max(float(x['radius']) for x in st)<.88
assert max(abs(float(st[j]['radius'])-float(st[j+1]['radius'])) for j in range(0,8,2))<1e-6
v=read('return')
assert len(v)==320 and abs(float(v[159]['dp']))<1e-6 and abs(float(v[-1]['dp'])-15.872129)<1e-6
assert len(read('offset'))==30
for v in read('offset'):
    if float(v['duration'])==5:assert abs(float(v['dp'])-span(float(v['beta'])))<1.e-5
    if float(v['duration'])==.1:assert (abs(float(v['dp']))>1)==(float(v['offset'])==0.)
print('PASS. Ten tables, analytical limits, state continuity, initial offsets, load and periodic checks, independent Radau runs.')
