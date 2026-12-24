"""Paired three- and four-probe fits with exactly the same common light
slots and high threshold. Each fit starts from the three-probe solution.
Hold out all correlators containing 4 at least three times until the last
stage. The integrated high residual is a signed diagnostic. Only the
later explicit positive fits test the common high vertices directly.
"""
from four_light import *
from higher_rows import sparse_projector
from refine_pos import sub
from types import SimpleNamespace
import scipy.sparse as sp
big4=(4,48,137,1056,85.,1)
def b4large(c):return Balanced(file4(c),*big4)
def in3(c,n=10):
    if n<=10:q=baseline(label(c) if (work/label(c)).exists() else file4(c))
    else:q=baseline('starts/a'+Path(key_c(c)).name)
    return dict(trim(q,n),base=fname(c))
def cutoff(c,n):
    if c=='orb':return {10:10.63,8:9.55}[n]
    return {10:12.62,8:11.41,16:16.55}[n]
def env(B,cut,Kmax,e):
    b=B.restrict(Natural(B.c,e,e,e+1,Kmax,B.full.N,True,True,H=B.full.H))
    P=Tail(b,cut)
    return SimpleNamespace(b=b,P=P,e=e,B=B,cut=cut)
def system(E,K,added=4):
    Q,s,tags,T=sparse_projector(E.P,K)
    count=np.array([v.count(str(added)) for v in tags])
    return SimpleNamespace(E=E,tags=tags,Q=Q,s=s,T=T,K=K,count=count)
def hat(S,ep):return sp.diags(1./np.hypot(S.s,ep))@S.Q
def seed4(s,q,seed=421851,added=4,include=None,reg=1.e-6):
    n=q['n']
    z=lift(q,added,seed=seed)
    d=Low(s.E.b,z,n,s.K,mode='rev')
    # Infer from the one-4 block first followed by the linear
    # (4,4,k) unknowns in the two-4 block. Previously fitted
    # (i,j,4) are kept. Never inspect a reserved row.
    m=d.m;d.T=s.T
    for cnt in [1,2]:
        ii=np.array([j for j,i in enumerate(d.active) if i>=n and m.zerokeys[i-n][1]==added and int(m.zerokeys[i-n][0]==added)==cnt-1])
        d.y[d.active[ii]]=0.
        d.curr=None
        v,J=d.raw(d.y[d.active],True)
        keep=s.count==cnt
        if include is not None:keep&=include
        W=hat(s,reg)[keep];D=W@J[:,ii]
        t=la.lstsq(D,-W@v,cond=1.e-11)[0]
        d.y[d.active[ii]]=np.clip(t,-10.,10.)
        d.curr=None
    return d
def measure(s,d,trial,ep,steps=60,added=4):
    W=hat(s,ep)
    rows={'3':(s.count==0),'prev':(s.count==0),'new':(s.count>=1)&(s.count<=2),'pair':s.count<=2,'third':s.count<=3,'full':s.count<=4}[trial]
    m=d.m
    hold=[] if trial!='new' else np.r_[np.arange(m.n),np.array([j for t,j in m.keys.items() if t[1]<added])]
    q=d.solve(W[rows],s.T,steps=steps,hold=hold,limit=.43,cap=20.,bound=.00013,gap=s.E.cut)
    r=W@d.res
    b={t:float(la.norm(r[s.tags==t])) for t in np.unique(s.tags)}
    counts=[float(la.norm(r[s.count==j])) for j in range(5)]
    q.update(cut=s.E.cut,regularization=ep,stage=trial,nlow=m.n,mode='rev',byword=b,bycount=counts,
       nfree=len(d.active)-sum(i in hold for i in d.active),nrows=len(r),train=int(rows.sum()),allscore=float(la.norm(r)),
       holdscore=float(la.norm(r[s.count>=3])),heldrows=int(sum(s.count>=3)),gridN=s.E.B.full.N,
       fitlimit=bool(max(abs(np.array(q['extshift'])))>2.e-6))
    return q
def run(c,n=10,large=False,ks=(16,20,24,28,32),eps=(1.e-7,1.e-9,1.e-10,1.e-11,1.e-12),
        cut=None,tag=None,freeze=True,steps=59):
    t0=perf_counter()
    if cut is None:cut=cutoff(c,n)
    out=tag if tag else 'lad%d_%s_%d'%(48 if large else 32,sub(c),n)
    B4c=b4large(c) if large else B4(c)
    B3=b56(c) if (work/label(c)).exists() else B4c
    E3=env(B3,cut,max(ks),3);E4=env(B4c,cut,max(ks),4)
    q0=in3(c,n)
    for K in ks:
        s3=system(E3,K);s4=system(E4,K)
        d3=Low(E3.b,q0,n,K,mode='rev')
        def one(s,d,trial,ep):
            q=measure(s,d,trial,ep,steps=steps)
            q.update(base=fname(c),case=str(c))
            saverec(out,q)
            if ep<=1.e-10:
                m=d.m
                print(c,n,K,trial,ep,'score%.6g hold%.6g'%(q['cost'],q['holdscore']),
                     'C444%.9g'%(q['v'][m.keys[(4,4,4)]] if m.e==4 else 0.),
                     'dx%.3g'%max(abs(np.array(q['extshift']))),'h1%.11f'%q['v'][0],'bnd',sum(abs(np.array(q['active']))),
                     't%.2f'%(perf_counter()-t0),flush=True)
            return q
        # Preserve the three-probe result at each regularization for a
        # frozen-input prediction at the same regularization.
        prev3={ep:one(s3,d3,'3',ep) for ep in eps}
        if freeze:
            f=seed4(s4,prev3[eps[0]])
            for ep in eps:
                f3=prev3[ep]
                z=Low(s4.E.b,lift(f3,4),n,K,mode='rev')
                old=np.r_[np.arange(n),np.array([j for t,j in z.m.keys.items() if t[1]<4])]
                f.y[old]=z.y[old]
                one(s4,f,'new',ep)
        d4=seed4(s4,prev3[eps[0]])
        # Fresh initialization for each K. No fitted four-probe data
        # enter any later training at a different order.
        pair=[one(s4,d4,'pair',ep) for ep in eps]
        for ep in eps:
            # Start from only the prediction at the same regularization.
            v=pair[eps.index(ep)]
            a,u=Natural.load(v)
            d4.y[:]=a.pack(u)
            one(s4,d4,'full',ep)
    return out
if __name__=='__main__':
    a=sys.argv
    for s in a[1].split(','):
        c=s if s=='orb' else float(s)
        for n in map(int,a[2].split(',')):
            run(c,n,*[t(s) for t,s in zip([int,lambda z:tuple(map(int,z.split(','))),lambda z:tuple(map(float,z.split(','))),float,str],a[3:])])

