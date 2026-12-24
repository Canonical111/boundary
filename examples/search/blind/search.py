"""Generate one sample and solve six, then 21, ordered boundary correlators.
No library of starts or fitted solutions. No reference spectra or charges.
"""
from engine import Fit, Layout, physical, measure, I, F, np
from scipy.linalg import lstsq

def seed(batch,index,pop=0):
    """Split streams by population, batch and index. No global mutable RNG state."""
    return np.random.default_rng([314159265,int(pop),int(batch),int(index)])

def start(batch,index,pop=0):
    rng=seed(batch,index,pop)
    K=8+index%2
    n=2*K-1
    # The least number of odd slots making the row count exceed the variable count.
    odd=(K-3)//2
    c=1+10**rng.uniform(-2,0)
    if pop==0:
        h=np.sort(rng.uniform(1.,3*K,n))
    elif pop==1:
        # Alternative exchangeable cloud. No privileged probe locations.
        h=1.+np.cumsum(rng.exponential(1.5,n))
    elif pop==2:
        c=rng.uniform(1.005,2.)
        h=np.sort(rng.uniform(1.,3*K,n))
    else:raise ValueError(pop)
    p=np.ones(n,dtype=int)
    p[2+rng.choice(n-2,odd,replace=False)]=-1
    q=dict(c=c,e=2,K=K,p=p.tolist(),h=h.tolist(),C=np.zeros((n,2,2)).tolist())
    # All allowed entries drawn, including the four probe cubics. The extra
    # entries are in the single-pair coordinates of Chart, never OPE estimates.
    m=Layout(2,K,p)
    a=rng.normal(0.,1.5,len(m.external))
    b=rng.normal(0.,.5,len(m.inner))
    return q,a,b

def cold(batch,index,pop=0):
    q,outer,inner=start(batch,index,pop)
    if max(q['h'][:2])>q['K']:raise ValueError('initial probe exceeds numerical window')
    for stage,r in enumerate((.4,.2,.06,.02,.005,.001)):
        first=stage==0
        b=Fit(q,r,.15 if first else r/4,degree=3 if first else 2)
        if first:
            b.x[b.m.external]=outer
            b.x[b.m.inner]=inner
        for w,steps in ([(.75,55),(.93,90),(1.,200)] if first else [(.94,60),(1.,140)]):
            b.weigh(w)
            if not first or w==1:b.adapt(.66 if first else .67,.24)
            b.call(steps,trust=2.2 if first else 2.8,adapt=(.15 if w<1 else 0.) if first else .02)
        q=b.result()
    return q

def eligible(q):
    """Stable ordered probes and one resolved exchange available for promotion."""
    x,y=q['h'][:2]
    j=2+int(np.argmin(q['h'][2:]))
    z=q['h'][j]
    return (x>1. and y-x>=.1 and z-y>=.1 and z<=q['K'] and q['p'][j]==1
            and np.linalg.norm(q['C'][j])>1.e-4 and 1.005<q['c']<2.)

def select(rows,budget=128):
    """Greedy removal of redundant pairs. Ranks only on the fitted RMS."""
    keep=[]
    for a in sorted((r for r in rows if r['status']=='eligible'),key=lambda r:(r['rms'],r['id'])):
        if all(max(abs(a['x']-b['x']),abs(a['y']-b['y']))>=.1 for b in keep):
            keep.append(a)
            if len(keep)==budget:break
    return keep

def promote(q):
    """The lightest new exchange becomes probe 3. Carry over known vertices.
    Discard the poorly resolved high end of the pair and give the larger
    crossing system its own explicit high spectrum. All entries stay mobile.
    """
    assert eligible(q)
    K=8;n=4*K+1
    C=F(q['C']);h=F(q['h']);p=I(q['p'])
    ix=np.argsort(h)
    ix=ix[(h[ix]<1.5*K)&((np.linalg.norm(C[ix],axis=(1,2))>1.e-4)|(ix<2))]
    assert list(ix[:2])==[0,1] and np.all(p[ix[:3]]==1)
    old=len(ix);g=np.zeros((n,3,3))
    g[:old,:2,:2]=C[ix]
    for i in range(2):
        g[i,:2,2]=g[i,2,:2]=g[2,i,:2]
    s=p[ix].tolist()
    a=3*K+1-s.count(1);b=K-s.count(-1)
    # Fill equal cells from the last retained weight to the same numerical
    # cutoff as for cold starts. Both parity sectors follow exactly one rule.
    left=max(h[ix])
    def grid(count):return left+(3*K-left)*(np.arange(count)+.5)/count
    add1=grid(a)
    add2=grid(b)
    return dict(c=q['c'],e=3,K=K,p=s+[1]*a+[-1]*b,h=np.r_[h[ix],add1,add2].tolist(),
                C=g.tolist(),old=old)

def initialize_new(b,rng):
    """Initialize the unknown couplings linearly. One, then two insertions of
    probe 3. Only a numerical seed, the ridge is absent from the objective."""
    m=b.m
    a,d,_=m.triples.T
    groups=[m.ix[(d==2)&(a<2)],m.ix[a==2]]
    for n,cols in enumerate(groups,1):
        b.weigh(.86,m.count==n)
        b.x[cols]=0.
        r,J=b.call()
        D=np.maximum(.6,b.d[cols])
        A=J[:,cols]*D[None,:]
        step=lstsq(np.vstack([A,np.eye(len(cols))*.0006]),np.r_[-r,np.zeros(len(cols))],
                   cond=1.e-10,lapack_driver='gelsy')[0]
        b.x[cols]=(np.clip(step,-15,15)+.0001*rng.normal(size=len(cols)))*D
    b.weigh(.84,m.count<=2)
    b.call(45,hold=np.setdiff1d(np.arange(m.nx),np.concatenate(groups)),trust=2.3,adapt=.15)

def triple_chart(q,r,dc,rng,first=False,degree=2,precision='center',plan=None,fixed=False):
    """Optimize all 21 words. The optional fixed charge is for diagnostics."""
    b=Fit(q,r,dc,degree,precision,floor=max(q['h'][:3])+.001)
    m=b.m
    if fixed:b.active[-1]=False
    if 'old' in q:
        cols=m.inner[m.pair[:,2]>=q['old']]
        b.x[cols]=rng.normal(0.,.04,len(cols))
    if first:initialize_new(b,rng)
    if plan is None:
        plan=[(.77,80),(.91,150),(1.,200)] if first else [(.94,65),(1.,150)]
    for i,(w,n) in enumerate(plan):
        b.weigh(w)
        if not first or i>0:b.adapt()
        b.call(n,trust=2.8,adapt=.12 if i==0 and first else .025)
    return b.result()

def three(pair,rng):
    q=promote(pair)
    for i,(r,dc) in enumerate([(.09,.016),(.03,.005),(.008,.0015),(.001,.0002)]):
        q=triple_chart(q,r,dc,rng,first=i==0)
    return q

def grow(q,sparse=True):
    """Enlarge by two moment pairs. Combine only near-parallel close vectors
    and recycle weak slots, then put the new ones in high-weight intervals."""
    K=q['K']+2
    p=I(q['p']);h=F(q['h']).copy();C=F(q['C']).copy()
    old=[0,1,2]
    if sparse:
        b=Fit(q,.001,.0002,degree=1)
        Cscaled=F(b.m.unpack(b.x)['C'])
        strength=np.linalg.norm(Cscaled,axis=(1,2))
    cut=14.
    for i in np.argsort(h[3:])+3:
        if sparse and h[i]<cut and strength[i]<.1:continue
        merged=False
        if sparse and h[i]<cut:
            for j in reversed(old[3:]):
                if h[i]-h[j]>.1:break
                if p[i]!=p[j]:continue
                a=C[i].ravel();d=C[j].ravel();r=np.linalg.norm(a);s=np.linalg.norm(d)
                if abs(a@d)<.9*r*s:continue
                h[j]=(r*r*h[i]+s*s*h[j])/(r*r+s*s)
                C[j]*=np.hypot(r,s)/s
                merged=True
                break
        if not merged:old.append(i)
    v=h[old].tolist();s=p[old].tolist()
    for sign,target in [(-1,K),(1,3*K+1)]:
        while s.count(sign)<target:
            lo=min(cut,K+5.);hi=2*K+max(v[:3])+2.
            pts=sorted([lo,*[a for a,t in zip(v,s) if t==sign and lo<a<hi],hi])
            j=int(np.argmax(np.diff(pts)))
            v.append(.5*(pts[j]+pts[j+1]))
            s.append(sign)
    assert len(v)==4*K+1
    out=np.zeros((len(v),3,3));out[:len(old)]=C[old]
    return dict(c=q['c'],e=3,K=K,h=v,p=s,C=out.tolist(),old=len(old))

def refine(q,rng,sparse=True):
    q=grow(q,sparse)
    for i,(r,dc) in enumerate([(.02,.0035),(.002,.0004),(.00025,.00004)]):
        q=triple_chart(q,r,dc,rng,degree=2 if i<2 else 1,
                precision='full' if i==2 and q['K']>=12 else 'center',
                plan=[(.93,90),(1.,180)] if i==0 else [(1.,165)])
    return q
