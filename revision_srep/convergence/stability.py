from cycle import *
def points(r):
    return np.array([[float(r['x'+i]),float(r['p'+i])-float(r['x'+i])] for i in ['1','2']])
def test(red):
    v=points(next(x for x in read('cycle') if float(x['beta'])==1.35 and x['method']=='DOP853' and int(x['n'])==160 and float(x['early_M'])==(.41 if red else .82)))
    out=[]
    for arm,z in enumerate(v):
        for step in [.01,.001]:
            jac=np.column_stack([np.diff(points(follow(1.35,red,'DOP853',np.array([z-e,z+e]),1)[0]),axis=0)[0]/(2*step) for e in np.eye(2)*step])
            vals=np.linalg.eigvals(jac)
            out.append(dict(reduced=int(red),arm=arm,step=step,p=sum(z),radius=max(abs(vals)),det=np.linalg.det(jac)))
    return out
if __name__=='__main__':
    rows=test(False)+test(True)
    save('stability',rows)
    print(rows,flush=True)
    z=points(next(x for x in read('cycle') if float(x['beta'])==1.35 and x['method']=='DOP853' and int(x['n'])==160 and float(x['early_M'])==.41))
    v=follow(1.35,False,'DOP853',z)
    z=points(v[-1])
    histories=np.array([run(run(z[0],1.35,i,5),1.35,-i,5) for i in [-8.,8.]])
    q=follow(1.35,False,'DOP853',histories)
    save('return',[dict(phase=phase,**r) for phase,a0 in [('restore',v),('rechallenge',q)] for r in a0])
    print(v[-1],q[-1])
