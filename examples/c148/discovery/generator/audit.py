"""Independent nonlinear validation paths.

The Euclidean test uses the full elliptic blocks at previously unused complex
positions and the opposite crossing channel. The quantum group test evaluates
generator matrices directly, before and after refining the grids. Neither
reoptimizes a coefficient. All tensors include the vacuum channel.
"""
from flight import *
from packetmodel import PacketModel,score,HELD,TRAIN
import gc
def probes(seed=834825):
    rng=np.random.default_rng(seed)
    turns=rng.random(8)*2*np.pi
    z=np.r_[.09,-.09,.17,-.17,.23,-.23,np.exp(1j*turns)*rng.uniform(.082,.20,8),
            np.exp(1j*rng.uniform(0.,2*np.pi,8))*rng.uniform(.205,.264,8)]
    return z.astype(complex)
def longcoeff(m,v,N=72,bits=352):
    R=[];W=[];h=np.r_[0.,v[:m.n]]
    for w in m.recs:
        E=h[np.array(w)]
        a=Accurate(m.c,E,N,bits)
        R.append(a.coeff(h));W.append(a.A)
    return np.array(R),np.array(W)
def stars(m,v,B,W,pos=None):
    if pos is None:pos=probes()
    s=np.r_[pos,-pos]
    h=np.r_[0.,v[:m.n]]
    y=-2*np.pi*s/(1-s)
    H=B@np.exp(np.arange(B.shape[-1])[:,None]*y)
    F=(1-s)**(-W[:,None,None])*H*np.exp((h[:,None]-m.d)*y)*Q16**h[:,None]
    X,Y=m.amps(m.array(v))
    a=F[m.fs,:,:len(pos)]*X[:,:,None]
    b=F[m.ft,:,len(pos):]*Y[:,:,None]
    return a,b
def head(m,d,a,n,den=1.e-6):
    # d, a, n are absolute error, sum of absolute contributions and their ratio.
    # Three views so vanishing selection rules have no special status.
    out={}
    for i,w in enumerate(m.words):
        j=np.argmax(n[i])
        out[key(w)]=dict(peak=n[i,j],rms=np.mean(n[i]**2)**.5,rel_L2=np.linalg.norm(d[i])/max(1.e-14,np.linalg.norm(a[i])),
               abs_peak=max(d[i]),floor_peak=max(d[i]/np.maximum(a[i],den)),max_scale=max(a[i]),min_scale=min(a[i]),worst=int(j))
    return out
def stats_r(S,T,denom=1e-14):
    d,a,r=score(S,T)
    return dict(abserr=d.tolist(),scale=a.tolist(),rel=r.tolist())
def check_blocks(q,out=None,N=72,bits=352,seed=834825,short=12,only=None):
    ctr=perf_counter()
    m,v=Natural.load(q,only=only)
    B,W=longcoeff(m,v,N,bits)
    pos=probes(seed)
    s,t=stars(m,v,B,W,pos)
    x,y=stars(m,v,B[:,:,:-short],W,pos)
    d,a,r=score(s,t)
    diff=(abs(s-x)+abs(t-y)).sum(axis=1)
    report=head(m,d,a,r)
    for i,k in enumerate(report):
        report[k]['cut_change']=max(diff[i]/np.maximum(1.e-6,a[i]))
    if out is not None:
        np.savez_compressed(out,B=B,W=W,N=N,bits=bits,positions=pos,words=np.array(m.words),S=s,T=t,diff=diff,params=json.dumps(m.export(v)))
    return dict(id=q['id'],N=N,short=N-short,bits=bits,positions=np.column_stack([pos.real,pos.imag]).tolist(),
            stats=report,sec=perf_counter()-ctr,**stats_r(s,t))
def packets(seed=180388):
    rng=np.random.default_rng(seed)
    return HELD+[(rng.uniform(-.74,.74,4),rng.uniform(.81,1.22,4)) for i in range(3)]+[
           (rng.uniform(-.68,.68,4),rng.uniform(.8,1.15,4)+1j*rng.uniform(-.63,.69,4)) for i in range(3)]
def check_packets(q,out=None,box=7.6,dxq=.081,pmax=2.23,seed=180388,prune=False,only=None):
    st=perf_counter()
    m,v=Natural.load(q,only=only)
    mesh=dict(box=box,dxq=dxq,pmax=pmax)
    p=PacketModel(m,v,**mesh)
    P=packets(seed)
    W,s,t=p.terms(m.words,P,save=not prune)
    S,T=p.weighted(W,s,t)
    d,a,r=score(S,T)
    report=head(m,d,a,r)
    if out is not None:np.savez_compressed(out,s=s,t=t,word=W,S=S,T=T,packet=np.array(P),mesh=json.dumps(mesh),params=json.dumps(m.export(v)))
    elapsed=perf_counter()-st
    return dict(id=q['id'],grid=mesh,resolution=p.mesh.n,samples=p.mesh.N,seed=seed,sec=elapsed,stats=report,**stats_r(S,T))
def difference(m,a,b):
    with np.load(a) as f,np.load(b) as g:
        assert np.array_equal(f['word'],g['word'])
        assert np.array_equal(f['packet'],g['packet'])
        x,y=f['S'],f['T'];s,t=g['S'],g['T']
    d=(abs(x-s)+abs(y-t)).sum(axis=1)
    scale=(abs(s)+abs(t)).sum(axis=1)
    return head(m,d,scale,d/np.maximum(1e-14,scale))
def show(ids,r,t0,mode):
    A=r['stats']
    acts=[k for k in A if A[k]['max_scale']>.0001]
    sel=['1111','2222','1122','1212','1313','2323','1323','1133','1333','2333','3333','1234','1243','1324','1434']
    print('%.1fs'%(perf_counter()-t0),ids,mode,'peak %.3g'%max(A[k]['floor_peak'] for k in acts),
          ' |',' '.join('%s=%.2g'%(k,A[k]['peak']) for k in sel if k in acts),flush=True)
def sources():
    output={}
    for d in ['calibration/growthB','calibration/flight','search/adaptive','search/new3','search/joint','search/stride','search/loop','search/precise','search/shortlist']:
        for q in loadset(d):output[q['id']]=q
    return output
def validate(q,audit='first',methods=('block','coarse','fine'),N=72,bits=352,seed=834825,t0=None,only=None):
    t0=t0 or perf_counter()
    name=q['id']
    base=root/'diagnostic'/audit
    base.mkdir(exist_ok=True)
    file=base/(name+'.json')
    store=json.loads(file.read_text()) if file.exists() else {}
    for typ in methods:
        if typ in store:continue
        output=base/(name+'_'+typ+'.npz')
        if typ=='block':r=check_blocks(q,output,N,bits,seed,only=only)
        else:
            box,dxq,pmax={'coarse':(5.5,.105,1.96),'fine':(8.,.078,2.24),'verify':(10.,.066,2.46)}[typ]
            r=check_packets(q,output,box,dxq,pmax,only=only)
            ref={'fine':'coarse','verify':'fine'}.get(typ)
            if ref in store:
                r['change']=difference(Model.load(q,only=only)[0],base/(name+'_'+ref+'.npz'),output)
        store[typ]=r
        file.write_text(json.dumps(store,allow_nan=False))
        show(name,r,t0,typ);gc.collect()
    return store
def early(iteration=0):
    t0=perf_counter()
    Q=sources()
    seq=['gap275g0A4B0C7','w022_039ZM0D1','w022_039ZM0D0','w012_045ZM0D1','050_105R0F0T0D1','gap275g0A4B0','light584g0A4B0']
    if iteration:
        seq=[q+'V0' for q in ['gap275g0A4B0C7','w022_039ZM0D0','w012_045ZM0D0','050_105R0F0T0D1']]
    for name in seq:
        if name in Q:validate(Q[name],t0=t0)
if __name__=='__main__':early(*map(int,sys.argv[1:]))

