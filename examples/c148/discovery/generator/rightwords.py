"""Approximate a new state by right words, then apply those words to xi.
The lift has no access to the target cubic. The output norm uses only a
small projection, so gives a lower bound for the required Gram constant.

Here R_a[f] = J L_a(f) J (the argument is Jf in PacketModel.right).
The two-letter dictionary is orthogonalized against Omega and ALL
one-letter vectors on the finite momentum grid. This subtraction is done
both in the synthesis A and the evaluation B. It improves conditioning.
"""
from packetmodel import *
from scipy.special import eval_hermite
from scipy.linalg import eigh
def modes(x,M,width=1.):
    y=np.sqrt(2*np.pi/width)*x
    X=np.stack([eval_hermite(i,y)*np.exp(-.5*y*y) for i in range(M)],axis=1)
    Q,R=np.linalg.qr(X)
    return (Q*np.sign(np.diag(R))).T.astype(complex)
def normrows(F):
    return F/np.linalg.norm(F,axis=-1)[:,None]
def unit(p,i,a,j,f):
    """L_a(f) between sectors j and i, before the structure constant."""
    z=p.mesh
    return z.field(p.coeff(i,a,j),v=f)
def dictionary(p,i,a,b,F):
    """Columns R_a[F_u] R_b[F_v] Omega in species i."""
    n=p.mesh.n;M=len(F)
    if i==-1:
        if a!=b:return np.zeros((1,M*M),complex)
        return (p.S(a,F)@F.conj().T).reshape(1,-1)
    if not p.C[i,a,b]:return np.zeros((n,M*M),complex)
    T=p.coeff(i,a,b)
    # First index of each matrix product is outgoing momentum.
    z=p.mesh
    x=np.pad(F,((0,0),(z.m,z.m)))[:,z.j+z.m]
    y=((np.sqrt(z.dp)*T)*x)@F.T
    return p.J(i,(p.C[i,a,b]*y.transpose(0,2,1)).reshape(M*M,n)).T
def right(p,i,a,j,F,g,adj=False):
    """Columns of R_a[F_u] (or adjoint) applied to a fixed vector g in j."""
    m=len(F)
    if adj:F=p.S(a,F)
    if i>=0 and not p.C[i,a,j]:return np.zeros((p.mesh.n,m),complex)
    X=p.lr(i,a,j,F,np.broadcast_to(p.J(j,g),F.shape))
    if i==-1:return X.conj().reshape(1,-1)
    return p.J(i,p.C[i,a,j]*X).T
def prepare(m,v,M,width,xi,eta,box,pmax,dxq,outputs=None):
    """xi and eta are (zero based sector, center, width) specifications.
    Other than the universal T, all entries used have a generator leg.
    """
    t=perf_counter()
    d,z,w=xi;l=eta[0][0]
    assert all(r[0]==l for r in eta)
    assert l>=m.k and d>=m.k
    p=PacketModel(m,v,box=box,pmax=pmax,dxq=dxq)
    mesh=p.mesh
    F=modes(mesh.p,M,width)
    f=normrows(mesh.gauss(z,w)[None])[0]
    H=normrows(np.stack([mesh.gauss(z,w) for _,z,w in eta])).T
    # Test the target and each generator in L_xi eta. Several orthogonal
    # directions per field. Form the profile of a unit target coefficient.
    if outputs is None:outputs=[l]+list(range(m.k))
    W=[];lhs=[]
    for o in outputs:
        profile=unit(p,o,d,l,f)@H
        Y,T=np.linalg.qr(profile)
        if abs(T.diagonal()).min()<1.e-13:raise ValueError('repeated packet')
        W.extend((o,y) for y in Y.T)
        lhs.append(T)
    L=len(W)
    pairs=list(it.product(range(m.k),repeat=2))
    nw=len(pairs)*M*M
    observable=np.flatnonzero(np.any(p.C[m.k:,:,:m.k],axis=(1,2)))+m.k
    A=np.empty((len(observable),mesh.n,nw),complex);B=[];written=0
    raw0=np.zeros((L,nw),complex)
    subtract=np.zeros_like(raw0)
    # First and zeroth word terms. The one-letter states span all momenta.
    # B1 = P_test L_xi on the direct sum of unit and generator states.
    B1=np.zeros((L,1+m.k*mesh.n),complex)
    for r,(o,g) in enumerate(W):
        if o==d:B1[r,0]=np.vdot(g,f)
        for a in range(m.k):
            B1[r,1+a*mesh.n:1+(a+1)*mesh.n]=p.C[o,a,d].conj()*(g.conj()@unit(p,o,d,a,f))
    # C[o,a,d]^* = C[o,d,a]. All fixed up to cyclic and reversal.
    S1=[]
    for i in range(-1,m.k):
        S1.append(np.hstack([dictionary(p,i,a,b,F) for a,b in pairs]))
    subtract=B1@np.vstack(S1)
    p.T.clear()
    hits=0
    for i in range(-1,m.n):
        if i>=m.k and np.any(p.C[i,:,:m.k]):
            part=np.hstack([dictionary(p,i,a,b,F) for a,b in pairs])
            A[written]=part;written+=1
        Ya=[right(p,i,b,d,F,f) for b in range(m.k)]
        t2=np.zeros((L,nw),complex)
        if any(np.any(y) for y in Ya):
            for r,(o,g) in enumerate(W):
                Xa=[right(p,i,a,o,F,g,adj=True) for a in range(m.k)]
                # <R_a^* w, R_b xi>
                t2[r]=np.concatenate([(Xa[a].conj().T@Ya[b]).ravel() for a,b in pairs])
        hits+=len(p.T)
        p.T.clear()
        B.append(t2)
    assert written==len(A)
    return dict(A=A,obs=np.array(observable,dtype=int),B=np.array(B),B1=B1,subtract=subtract,
                M=M,E=H,profile=np.array(lhs),h=np.r_[0.,v[:m.n]],l=l,d=d,k=m.k,outputs=np.array(outputs),
                width=width,xi=np.array(xi),eta=np.array(eta),p=mesh.p,box=box,pmax=pmax,dxq=dxq,elapsed=perf_counter()-t,hits=hits)
def contractions(D,hs,modes=None):
    """Report norms and reconstruction at multiple conditioning thresholds."""
    A=D['A'];obs=D['obs'];B=D['B'];M=int(D['M']);H=D['E'];k=int(D['k'])
    l=int(D['l']);prof=D['profile'];ne=H.shape[1];m=len(D['h'])-1
    pos=np.flatnonzero(obs==l)
    if not len(pos):raise ValueError('the target is not produced')
    target=A[pos[0]]
    ov=target.conj().T@H
    h=D['h']
    gram=np.zeros((k*k*M*M,k*k*M*M),complex)
    prev=-1.
    res=[]
    for top in hs:
        keep=(h<=top)
        if not keep[l+1]:continue
        incoming=np.where(keep[obs+1]&(h[obs+1]>prev))[0]
        if len(incoming):
            assert np.array_equal(incoming,np.arange(incoming[0],incoming[-1]+1)), "order by weight before cut study"
            a=A[incoming[0]:incoming[-1]+1].reshape(-1,k*k*M*M)
            gram+=a.conj().T@a
        prev=top
        b=B[keep].sum(axis=0)-D['subtract']
        for n in modes or [M]:
            ids=np.arange(k*k*M*M).reshape(-1,M,M)[:,:n,:n].ravel()
            gram0=gram[np.ix_(ids,ids)]
            lam,V=eigh(gram0,driver='evd')
            if max(lam)<1.e-25:continue
            val=np.sqrt(np.clip(lam,0.,None));smax=val[-1]
            U=b[:,ids]@V
            c=V.conj().T@ov[ids]
            for tol in (1e-2,1e-3,1e-4,1e-5,1e-6,1e-7):
                take=val>tol*smax
                r=val[take];dual=U[:,take]/r;u=c[take]/r[:,None]
                # residual via Pythagoras and minimum coefficient norm
                proj=np.sum(abs(u)**2,axis=0)
                residual=np.sqrt(np.clip(1.-proj,0.,1.))
                znorm=np.linalg.norm(u/r[:,None],axis=0)
                # Largest singular value for the projected test with unit,
                # one-letter and retained orthonormal two-letter directions.
                gramC=np.linalg.norm(np.hstack([D['B1'],dual]),ord=2)
                tiny=np.linalg.norm(U[:,~take],ord='fro')/max(1e-18,np.linalg.norm(U))
                pred=(dual@u).reshape(-1,ne,ne)
                est=np.array([np.vdot(T,y)/np.vdot(T,T).real for T,y in zip(prof,pred)])
                rel=np.linalg.norm(pred-prof*est[:,None,None],axis=(1,2))/np.linalg.norm(prof,axis=(1,2))
                res.append(dict(cut=float(top),M=int(n),tol=tol,rank=int(sum(take)),smax=smax,smin=r.min(),
                    est=est.real.tolist(),imag=est.imag.tolist(),spread=rel.tolist(),residual=residual.tolist(),
                    znorm=znorm.tolist(),gram=gramC,gram1=np.linalg.norm(D['B1'],ord=2),tiny=tiny,
                    overshoot=float(max(0.,max(proj)-1.))))
    return res
def demo(name,N,M,box,pmax,dxq,width=1.,variant=0):
    from orbifold import orbits,model,source
    m0,u=orbits(N) if name=='orbit' else model(source(N,'high'))
    truth=m0.array(u)[1,1,[2,1]].real.tolist()
    m=Model(m0.c,1,2,m0.n,7,26,True,True)
    v=m.from_model(m0,u)
    assert (2,2,2) not in m.keys
    assert np.max(abs(m.array(v)[0]-m0.array(u)[0]))<1.e-12
    if not variant:
        xi=(1,-.16,.94)
        eta=[(1,.17,.97),(1,-.37,.86)]
    else:
        xi=(1,.32,.78)
        eta=[(1,-.31,1.14),(1,.09,.76)]
    D=prepare(m,v,M,width,xi,eta,box,pmax,dxq)
    path=root/'calibration'/'lift'
    path.mkdir(exist_ok=True)
    tag=f'{name}_{N}_{M}_{box}_{pmax}_{width}_{variant}'
    # A and B regenerated on demand. Save scalar diagnostics and grid.
    print('truth',truth,'elapsed',D['elapsed'],'calls',D['hits'],flush=True)
    hs=[t for t in (12,16,24,32,40,48,56,64,72,80,96,112,128,144,160) if t<=N]
    stats=contractions(D,hs,sorted(set([min(4,M),min(8,M),min(12,M),M])))
    payload=dict(tag=tag,N=N,M=M,box=box,pmax=pmax,dxq=dxq,width=width,xi=xi,eta=eta,elapsed=D['elapsed'],truth=truth,
                 n=m.n,grid=len(D['p']),obs=D['obs'].tolist(),stats=stats)
    (path/(tag+'.json')).write_text(json.dumps(payload))
    for a in stats:
        if (a['M']==M and a['tol']==1e-5) or (a['cut']==hs[-1] and a['M']==M):
            print(int(a['cut']),a['M'],a['tol'],a['rank'],np.round(a['residual'],6),
                  np.round(a['est'],6),np.round(a['imag'],6),np.round(a['spread'],6),'g=%.4g leak=%.3g'%(a['gram'],a['tiny']),flush=True)
if __name__=='__main__':
    import sys
    demo(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),*map(float,sys.argv[4:]))

