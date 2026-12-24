"""Turn the normalized positive measures back into physical shared rows.
Recalculate their contributions, test moment residuals on the factored
model, and report directions in the Cardy-normalized spectrum. Very
large weights, including formal directions at infinity, are counted as
dropped and never exported as operators.
"""
from proximal import *
from safechart import precise_fit
from resolve import ranks
from natural import scale01
def readproject(n,K=12,tag='A',j=3):
    return json.loads(outpath(n,K,tag,j).read_text())
def projectdata(r,cap=94.,threshold=1.e-10,mp=352):
    h=np.array([v if v is not None else np.inf for v in r['nodes']])
    W=np.array(r['U'])
    mass=np.trace(W,axis1=-1,axis2=-2)
    keep=(h<=cap)&(mass>threshold)
    c,e,K,N=r['c'],r['ext'],r['K'],r['N']
    M=MatrixGrid(c,e,h[keep],K,N,mp=mp)
    M.scales()
    assert np.array_equal(M.mask,r['order'])
    x=np.array(r['target'])
    Z=W[keep]*M.norm
    T=M.B0+energy(M.L,x)+np.einsum('nij,nijr->r',Z,M.unit)
    U=Z/M.scale_hi[:,None,:]/M.scale_hi[:,:,None]
    powers=np.linalg.norm(np.einsum('nij,nijr->nr',U,M.H),axis=1)
    y0=M.B0+energy(M.L,x)
    log=dict(used=int(sum(keep)),total=len(h),escaped=float(mass[~keep].sum()),weight=float(mass.sum()),
             norm=float(M.norm),err=float(la.norm(T)),max=float(abs(T).max()),low_norm=float(la.norm(y0)),
             cut=cap,threshold=threshold,power=powers.tolist())
    return M,x,U,log
def factor(r,cap=94.,threshold=1e-10,eig=1e-11,mp=352,**kw):
    M,x,U,log=projectdata(r,cap,threshold,mp)
    return physical(M,x,U,log,r,eig)
def physical(M,x,U,log,r,eig):
    V=[];h=[];odd=[]
    for j,w in enumerate(M.grid):
        a,b=M.scale_hi[j],U[j]
        P=a[:,None]*b*a[None,:]
        for g in M.groups:
            lam,A=la.eigh(P[np.ix_(g,g)])
            for q in np.flatnonzero(lam>eig)[::-1]:
                d=np.zeros(len(a));d[g]=A[:,q]*np.sqrt(lam[q])/a[g]
                h.append(w);V.append(d)
                odd.append(-1 if len(M.high[g[0]])==4 else 1)
    E=M.e
    m=Natural(M.c,E,E,E+len(h),M.K,M.N,imag=True,dd=True,H=max(h))
    u=np.zeros(m.nx);u[:m.n]=np.r_[M.ext,h]
    for t,b in zip(M.low,x):u[m.keys[t]]=b
    for j,z in enumerate(V,E+1):
        for t,b in zip(M.high,z):u[m.keys[(*t[:2],j,*t[3:])]]=b
    tag=f"{r['name']}p{r['K']}{r['tag']}{r['label']}"
    return dict(id=tag,**m.export(u),**log,sign=[1]*m.n,anti=[1]*E+odd,eig=eig,Kfit=M.K,Nfit=M.N,
                 delta=(x-np.array(r['initial'])).tolist())
def path0(name,K,tag,j,typ):
    return outpath(name,K,tag,j).with_name(f'{name}_{K}_{tag}_h{j}_{typ}.json')
def factored(name,K=12,tag='A',j=3,typ='test'):
    return json.loads(path0(name,K,tag,j,typ).read_text())
def run(names='G0A0,large',K=12,tag='A',fields='3',typ='test',cap=96.,thresh=1e-11,extra=3):
    K,extra=map(int,[K,extra]);cap,thresh=map(float,[cap,thresh])
    for name in names.split(','):
        for j in map(int,fields):
            t0=perf_counter();f=path0(name,K,tag,j,typ)
            if f.exists() or not outpath(name,K,tag,j).exists():continue
            r=readproject(name,K,tag,j)
            q=factor(r,cap,thresh,eig=thresh)
            m,u=Natural.load(q)
            q.update(precise_fit(m,u,K=extra,N=m.N+8))
            z=ranks(m,u,lo=.1,hi=16.95,tol=.137,absolute=.41,relative=.05)
            counts=[a['h'][:a['rank']] for a in z['peaks'] if a['rank']]
            q.update(visible=counts,counts=z,sec=perf_counter()-t0)
            print(q['id'],'n',m.n,'%.1fs'%q['sec'],'trace %.3g escaped %.3g err %.3g fit %.3g next %.3g'%
                (q['weight'],q['escaped'],q['err'],q['fit'],q['extra']),
                np.round(np.array(q['delta']),8),flush=True)
            print('active',' '.join(','.join('%.7g'%x for x in t) for t in counts),flush=True)
            f.write_text(json.dumps(q,allow_nan=False))
if __name__=='__main__':run(*sys.argv[1:])
