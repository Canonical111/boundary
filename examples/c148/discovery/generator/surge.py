"""Adaptive extension by the missing positive directions of the combined
packet and moment data. All candidates use fixed external labels here.
The cutoff, number of effective directions and recognition of the color
and reflection symmetries can be varied independently.
"""
from jointwave import *
from liftcheck import getrow
def vectorize(B,V):
    A,D=B.terms(V)
    r=B.vec(A.sum(axis=(0,1)),D.sum(axis=(0,1))).ravel()
    return r
def projector(B,q):
    """Adjoint of the two-output linear map on matrix measures."""
    m=B.m
    w=np.zeros(B.bw.shape,dtype=complex)
    p=np.zeros(B.pw.shape,dtype=complex)
    w.view(float).ravel()[m.mask]=q[:len(m.mask)]*B.bvec
    p.view(float).ravel()[B.pmask]=q[len(m.mask):]*B.pvec
    return w,p
def matrices(B,q,T):
    w,p=projector(B,q)
    a=np.einsum('stwj,wj->stw',T[0],w.conj())
    b=np.einsum('stwj,wj->stw',T[1],p.conj())
    G=(a+b).reshape(len(a),-1)@B.Z
    return G.real.reshape(-1,B.D,B.D)
def norm_columns(B,T,U):
    x=U.reshape(-1,B.D)
    n=len(x);amp=((x[:,:,None]*x[:,None,:]).reshape(n,-1)@B.Z.T).reshape(n,2,-1)
    return B.vec(*[np.einsum('stw,stwj->swj',amp,s) for s in T])
def extend(B,V,active,count,lo,hi,mode='rev',seed=855500,minp=.012,clip=2.16,screen=.000001,groups=None):
    rng=np.random.default_rng(seed)
    P=np.linspace(B.P(lo),B.P(hi),881)
    r=vectorize(B,V)
    T=B.tab(P)
    mode=mode or 'free'
    if groups is None:
        groups=[np.arange(B.D)] if mode=='free' else [np.flatnonzero(~B.isimag),np.flatnonzero(B.isimag)]
    groups=[np.asarray(z,int) for z in groups if len(z)]
    if mode=='real':groups=groups[:1]
    add=[];mask=[]
    for j in range(count):
        A=matrices(B,r,T)
        cands=[]
        for group in groups:
            l,U=np.linalg.eigh(A[:,group][:,:,group])
            y=np.zeros((len(P),B.D));y[:,group]=U[:,:,0]
            vals=norm_columns(B,T,y)
            dot=vals@r
            if j==0:
                assert np.allclose(l[:,0],dot,atol=1.e-10)
            delta=np.sum(vals*vals,axis=1)
            amp=np.minimum(clip**2,np.maximum(0,-dot/(delta+screen**2)))
            imp=-2.*dot*amp-amp*amp*delta
            if add:
                deltaP=abs(P[:,None]-np.array(add)[None,:,0])
                imp[np.min(deltaP,axis=1)<minp]=0.
            idx=np.argmax(imp)
            ok=np.zeros(1+B.D,bool);ok[0]=1;ok[1+group]=1
            rnew=r+amp[idx]*vals[idx]
            cands.append((imp[idx],np.r_[P[idx],np.sqrt(amp[idx])*y[idx]],ok,rnew))
        imp,z,b,r=max(cands,key=lambda t:t[0])
        if imp<=0:break
        add.append(z);mask.append(b)
    if not add:return V,active
    return np.vstack([V,add]),np.vstack([active,mask])
def sample(B,q,mode='rev'):
    m,v=Natural.load(q)
    assert np.array_equal(v[:m.e],B.v[:m.e])
    ids=np.where((v[m.e:m.n]>B.w.h[0])&(v[m.e:m.n]<B.w.h[-1]))[0]+m.e
    ids=ids[np.argsort(v[ids])]
    Y=m.pack(v)
    V=np.array([[v[j]]+[Y[m.keys[(*r[:2],j+1,*r[3:])]] for r in B.dirs] for j in ids])
    V=B.from_physical(V)
    live=np.ones_like(V,bool)
    if mode!='free':
        a=np.linalg.norm(V[:,1:][:,B.isimag],axis=1);b=np.linalg.norm(V[:,1:][:,~B.isimag],axis=1)
        odd=a>b
        if mode=='real':odd[:]=False
        live[:,1:]=odd[:,None]==B.isimag
        V[~live]=0.
    return V,live
def cache_name(name,tag):
    folder=root/'search'/'surge'
    folder.mkdir(exist_ok=True)
    return folder/(name+'_'+tag+'.jsonl')
def run(name,tag,*,steps=350,order=10,rule=2.1,fromtag='trial1',mode='rev',seed=601109,
        schedule=None,kg=36,wp=.1,margin=.1,fromidx=-1,switch=None):
    if schedule is None:schedule=[(.0008,0),(.003,7),(.012,10),(.005,10),(.001,8),(.00025,7),(.00006,0)]
    t0=perf_counter()
    outfile=cache_name(name,tag)
    done=list(map(json.loads,open(outfile))) if outfile.exists() else []
    if len(done)>=len(schedule):return done
    w=Waves(root/'diagnostic'/'wave'/(name+'_fine.npz'))
    B=Bulk(w,K=order,N=kg,rule=rule)
    low=w.h[0]+margin
    if done:V=np.array(done[-1]['V']);active=np.array(done[-1]['active'])
    else:
        if fromtag.startswith('surge'):
            t=fromtag[5:]
            q=list(map(json.loads,open(cache_name(name,t))))[fromidx]
        else:q=getrow(name,fromtag,fromidx)
        V,active=sample(B,q,mode)
    B.check(V,active)
    print(tag,'start',name,len(V),np.round(B.physical(V)[:6,0],5),flush=True)
    for i,(pw,k) in enumerate(schedule):
        if i<len(done):continue
        hi=95. if i>0 else 85.
        if switch and i>=switch:mode='free';active[:]=True
        B.rel(np.exp(-wp*np.arange(B.m.L)),pw)
        if k:
            V,active=extend(B,V,active,k,low,hi,mode=mode,seed=seed+i,screen=2.e-8)
        V,info=B.fit(V,active,steps,cap=4.2,smooth=0.052*pw+1.e-5,reg=1.e-10,top=hi,low=low,gn=True)
        M,x=B.model(V)
        q=dict(id=name+'_'+tag+str(i),parent=name,stage=i,pw=pw,bw=wp,mode=mode,low=low,top=hi,added=k,
          **M.export(x),V=V.tolist(),active=active.tolist(),**info,**B.stats(V),window=diagnostics(M,x,4.55,15.65))
        with open(outfile,'a') as f:print(json.dumps(q,allow_nan=False),file=f)
        print('%.1fs'%(perf_counter()-t0),q['id'],M.n,pw,'loss',*['%.3g'%q[s] for s in ['block','train','held','worst','end','amp']],
            'h',np.round(np.sort(x[3:M.n])[:6],5),flush=True)
        done.append(q)
    return done
def pilot(i=0,steps=311):
    names=['w022_039ZM0D1','gap275g0A4B0C7','050_105R0F0T0D1','w012_045ZM0D1']
    idx=int(i)
    for j in (idx,1-idx) if idx<2 else [idx]:
        run(names[j],'A',steps=int(steps),fromtag='trial1' if j<2 else 'source')
if __name__=='__main__':pilot(*sys.argv[1:])

