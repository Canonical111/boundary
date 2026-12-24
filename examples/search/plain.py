"""Portable crossing check for one saved model. Python + gmpy2.
No solver imports, interpolation, native project kernels or reference data.
For clarity we sum both complex Kac poles and evaluate both orderings.
"""
import argparse, gzip, itertools, json
from functools import lru_cache
from pathlib import Path
import gmpy2 as g

def evaluate(model,level=48,bits=448,extra=4):
    R=g.mpfr
    with g.context(precision=bits):
        pi=g.const_pi()
        I=g.mpc(0,1)
        d=(R(model['c'])-1)/24
        Q=16*g.exp(-pi)
        b=g.sqrt(d)+I*g.sqrt(1-d)
        e=model['e']
        h=[R(0)]+list(map(R,model['h']))
        L=2*model['K']+extra
        def lam(i,j):return (i*b+j/b)/2
        # Each pole stores its level, Kac weight, prefactor and residue factors.
        poles=[]
        for m in range(1,level+1):
            for n in range(1,level//m+1):
                k=m*n
                hp=d-lam(m,n)**2 if k>1 else R(0)
                a=Q**k/2
                for i in range(1-m,m+1):
                    for j in range(1-n,n+1):
                        if (i,j) not in ((0,0),(m,n)):a/=2*lam(i,j)
                roots=[lam(i,j) for i in range(1-m,m,2) for j in range(1-n,n,2)]
                poles.append((k,hp,a,roots))
        poles.sort(key=lambda t:t[0])
        @lru_cache(None)
        def pair(x,y):
            X=I*g.sqrt(x-d);Y=I*g.sqrt(y-d)
            out=[]
            for _,_,_,roots in poles:
                a=R(1)
                for r in roots:a*=(X+Y-r)*(X-Y-r)
                out.append(a)
            return out
        @lru_cache(None)
        def denom(x):
            return [1/(x-hp) if x!=hp else R(0) for k,hp,a,L in poles]
        def coefficients(ext,which):
            x,y,z,t=ext
            residues=[a*p*q for (_,_,a,_),p,q in zip(poles,pair(x,y),pair(t,z))]
            rows=[[]]
            def H(k,u):
                if not k:return R(1)
                return sum(a*v for a,v in zip(rows[k],denom(u)))
            for ell in range(1,level+1):
                vec=[]
                for j,(k,hp,_,_) in enumerate(poles):
                    if k>ell:break
                    vec.append(residues[j]*H(ell-k,hp+k) if residues[j] else R(0))
                rows.append(vec)
            for p in which:
                yield p,[H(k,h[p]).real for k in range(level+1)]
        def moments(ext,weights):
            A=2*sum(ext)-6*d
            out=[R(0) for _ in range(L)]
            for p,H in coefficients(ext,weights):
                base=Q**h[p]*weights[p]
                for nu,a in enumerate(H):
                    if not a:continue
                    x=2*pi*(h[p]-d+nu)
                    last=R(0);v=a*base
                    for j in range(L):
                        out[j]+=v
                        last,v=v,((A+2*j-x)*v-(A+j-1)*last)/(j+1)
            norm=R(1)
            for j in range(1,L):
                norm*=g.sqrt(j/(max(A,R(1))+j-1))
                out[j]*=norm
            return out
        @lru_cache(None)
        def scale(avg):
            return [g.sqrt(1+x*x) for x in moments((avg,)*4,{0:R(1)})]
        def C(i,j,p):
            if p==0:return R(int(i==j))
            return R(model['C'][p-1][i][j])*(1 if model['p'][p-1]==1 else I)
        def channel(w):
            i,j,k,l=w
            W={p:(C(i,j,p)*C(k,l,p)).real for p in range(len(h))}
            return moments(tuple(h[t+1] for t in w),{p:u for p,u in W.items() if u})
        def minword(w):
            return min(u[j:]+u[:j] for j in range(4) for u in (w,w[::-1]))
        residual={}
        for w in itertools.product(range(e),repeat=4):
            if w!=minword(w):continue
            u=w[-1:]+w[:-1]
            S,T=channel(w),channel(u)
            den=scale(sum(h[j+1] for j in w)/4)
            for j in range(L):
                if j%2==0 and (w[0]==w[2] or w[1]==w[3]):continue
                residual[w,j]=(S[j]-(-1)**j*T[j])/den[j]
        def stats(take):
            r=[x for (w,j),x in residual.items() if take(j)]
            return dict(rows=len(r),rms=float(g.sqrt(sum(x*x for x in r)/len(r))),
                        maximum=float(max(map(abs,r)))) if r else None
        return dict(c=model['c'],K=model['K'],level=level,bits=bits,
                    training=stats(lambda j:j<2*model['K']),extra=stats(lambda j:j>=2*model['K']))
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('model',type=Path)
    a.add_argument('--stage',default='12')
    a.add_argument('--level',type=int,default=48)
    a.add_argument('--bits',type=int,default=448)
    a.add_argument('--extra',type=int,default=4,help='number of extra individual orders')
    args=a.parse_args()
    with (gzip.open if args.model.suffix=='.gz' else open)(args.model,'rt') as f:q=json.load(f)
    if 'h' not in q:q=q[args.stage]
    print(json.dumps(evaluate(q,args.level,args.bits,args.extra),indent=2))
