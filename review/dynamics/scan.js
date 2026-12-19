// Event-localized Taylor propagation for the two voltage coordinates in mV.
// No dependencies beyond Node. Reads width and relative demand from stdin.
'use strict';
const fs = require('node:fs');
const fine = process.argv.includes('--fine');
const N = fine ? 22 : 18, H = fine ? .05 : .10;
const X = new Float64Array(N+1), Y = new Float64Array(N+1);
const edges = [0,.25,.4,.7,.8,.9,1];
const S = [.72,1,.72,.42,.12,.12], D = [.46,.72,.64,.715,.82,.82];
const LIMIT = 16384, TAIL = 768, MAXP = 256, stride = 10;
const log = new Float64Array(LIMIT*stride);
function poly(c,h) {
    let s=c[N];
    for(let i=N-1;i>=0;--i) s=s*h+c[i];
    return s;
}
function guardRoot(h,threshold,sign) {
    let lo=0,hi=h,t=h/2;
    for(let j=0;j<60;++j) {
        let v=X[N]+Y[N],dv=0;
        for(let i=N-1;i>=0;--i) {
            dv=dv*t+v;
            v=v*t+X[i]+Y[i];
        }
        v-=threshold;
        if(Math.abs(v)<3e-14 || hi-lo<1e-15) return t;
        if(v*sign>0) hi=t; else lo=t;
        const u=t-v/dv;
        t=(u>lo && u<hi)?u:(lo+hi)/2;
    }
    throw Error("Event localization failed");
}
function advance(w,r,j) {
    let x=r.x, y=r.y, q=r.q, c=0, count=0;
    const base=j*stride;
    log[base]=x; log[base+1]=y; log[base+2]=q;
    for(let s=0;s<6;++s) {
        const L=edges[s], R=edges[s+1], ramp=s===2 || s===3;
        let t=L;
        while(t<R-1e-15) {
            let h=Math.min(H,R-t);
            const a=1000*(.05+.95*q*(1+.5*(S[s]-(ramp?t-L:0))));
            const g=.22+.82*(D[s]+(ramp ? .25*(t-L) : 0));
            const da=ramp ? -475*q : 0, dg=ramp ? .82*.25 : 0;
            X[0]=x; Y[0]=y;
            for(let k=0;k<N;++k) {
                const u=k?X[k-1]:0, v=k?Y[k-1]:0;
                const pump=a*((k===0?1:0)-(X[k]+Y[k])/240)+da*((k===1?1:0)-(u+v)/240);
                X[k+1]=(.78*pump-g*X[k]-dg*u)/(2*(k+1));
                Y[k+1]=(.22*pump-g*Y[k]-dg*v)/(5.4*(k+1));
            }
            const sign=2*q-1, guard=172.5+sign*w/2;
            const initial=sign*(X[1]+Y[1]);
            // Bound the change of the guard derivative for the local polynomial.
            while(true) {
                let bound=0;
                for(let i=N;i>=2;--i) bound=(bound+i*Math.abs(X[i]+Y[i]))*h;
                if(initial>bound || sign*(x+y-guard)+h*Math.max(0,initial+bound)<-1e-11) break;
                h/=2;
                if(h<1e-12) throw Error("Unresolved guard");
            }
            if(sign*(poly(X,h)+poly(Y,h)-guard)>=0) {
                h=guardRoot(h,guard,sign);
                if(++count>stride-5) throw Error("Switch buffer exceeded");
                log[base+4+count]=t+h;
                q=1-q;
            }
            if(s===3 || s===4) {
                let sum=0;
                for(let i=N;i>=0;--i) sum=sum*h+X[i]/(i+1);
                c+=(s===4?1:-1)*h*sum;
            }
            x=poly(X,h); y=poly(Y,h); t+=h;
            if(!(x>0 && y>0 && x+y<240)) throw Error("Outside interior equations");
        }
    }
    r.x=x; r.y=y; r.q=q;
    log[base+3]=c*10; log[base+4]=count;
}
function period(n) {
    for(let p=1;p<=MAXP;++p) {
        let ok=true;
        for(let j=n-1;j>=n-TAIL && ok;--j) {
            const a=j*stride,b=(j-p)*stride;
            if(log[a+2]!==log[b+2] || log[a+4]!==log[b+4]) {ok=false; break;}
            for(let k=0;k<5+log[a+4];++k) {
                if(Math.abs(log[a+k]-log[b+k]) >= (k>=5?1e-8:1e-7)) {ok=false;break;}
            }
        }
        if(ok) return p;
    }
    return 0;
}
function solve(w,fraction) {
    D[4]=.82*fraction;
    const r={x:126.0748890975138,y:36.910379012144126,q:1};
    let n=0, p=0;
    for(const target of [1024,2048,4096,8192,LIMIT]) {
        while(n<target) advance(w,r,n++);
        p=period(n);
        if(p) break;
    }
    let total=0,pos=0,switches=0,lo=Infinity,hi=-Infinity;
    const length=p||TAIL;
    for(let j=n-length;j<n;++j) {
        const v=log[j*stride+3];
        total+=v; pos+=Number(v>0); switches+=log[j*stride+4];
        lo=Math.min(lo,v);hi=Math.max(hi,v);
    }
    return [w,fraction,n,p,switches,pos,total/length,lo,hi,log[3]].join(',');
}
for(const line of fs.readFileSync(0,'utf8').trim().split(/\r?\n/)) {
    if(line) console.log(solve(...line.split(',').map(Number)));
}
