"""Test compatibility of the relaxed low Gram cone with a single
coupling tensor. For e=2, choose the generator signs so C111/C112 >= 0.
The two-component angle covers zero and infinite ratios as well.
After eliminating C122,C222, every dual functional bounds a full arc.
One may also fix the full low ray, allowing an unknown overall scale.
"""
from highergap import *
import twogap
def arc(a,b,i=0,j=1,n=4):
    assert i!=j and min(i,j)>=0 and max(i,j)<n and a*a+b*b>0
    T=np.eye(n)
    v=a*T[i]+b*T[j]
    return np.column_stack([v,T[:,[q for q in range(n) if q not in (i,j)]]])
def ratio_basis(t,i=0,j=1,n=4):
    return arc(t,1.,i,j,n) if t is not None else arc(1.,0.,i,j,n)
def spectrum(cand):
    if cand in ('branch','large','current','orbit'):
        _,c,h,lo=next(t for t in DEFAULTS if t[0]==cand)
        r=twogap.read(cand,13 if cand in ('branch','large') else 10,'C' if cand in ('branch','large') else 'B')[0]
        U=np.array(r['low']);d=np.sqrt(abs(U.diagonal()))
        return c,np.r_[h,lo],d*np.sign([1.,1.,U[0,2],U[1,3]])
    if cand.startswith(('G','T')):
        q=tilt(cand) if cand.startswith('T') else next(t for t in readgrid(int(cand[1]),cand[2]) if t['id']==cand)
        p,u=Natural.load(q)
        y=np.array([u[p.keys[t]] for t in [(1,1,1),(1,1,2),(1,2,2),(2,2,2)]])
        y*=np.sign(y[:2])[[0,1,0,1]]
        return p.c,np.sort(u[:p.n]),y
    raise KeyError(cand)
def cut(M,y,i=0,j=1,tol=4.e-11):
    # A sufficient interval where the ENTIRE low quadratic form is
    # positive on the subspace spanned by (t,1,0,..), e2, e3, ....
    L=M.lowunit@y
    T=L[np.ix_([i,j],[i,j])]
    ids=[k for k in range(len(L)) if k not in (i,j)]
    U=L[np.ix_(ids,[i,j])];W=L[np.ix_(ids,ids)]
    if np.linalg.eigvalsh(W)[0]<=tol:return []
    A=T-tol*np.eye(2)-U.T@np.linalg.solve(W-tol*np.eye(len(W)),U)
    d=M.scale_lo[[i,j]]
    A=A*d[:,None]*d[None,:]
    roots=np.roots([A[0,0],A[0,1]+A[1,0],A[1,1]])
    x=[0.]+[float(z.real) for z in roots if abs(z.imag)<1e-14 and z.real>0.]+[np.inf]
    x=sorted(set(x));span=[]
    for a,b in zip(x,x[1:]):
        z=a*2.+1. if np.isinf(b) else .5*(a+b)
        if np.array([z,1.])@A@np.array([z,1.])>0.:
            span.append([a,b if np.isfinite(b) else None])
    return span
def filename(name,K,tag):
    folder=root/'diagnostic'/'angles'
    folder.mkdir(exist_ok=True,parents=True)
    return folder/f'{name}_{K}_{tag}.jsonl'
def readarc(name,K,tag='A'):
    f=filename(name,K,tag)
    return list(map(json.loads,open(f))) if f.exists() else []
def run(names='G0A0,large',K=12,N=59,tag='A',fields='3',deltas='0,.00025,.001',spec='0,.9,1,1.1,infty,low',mp=352,n=1361,check=0):
    K,N,mp,n,check=map(int,[K,N,mp,n,check])
    for name in names.split(','):
        t0=perf_counter()
        c,h,u=spectrum(name)
        theta=float(u[0]/u[1])
        old={(q['label'],q['offset'],q['which']) for q in readarc(name,K,tag)}
        D=[(j,t,w) for j in map(int,fields) for t in map(float,deltas.split(',')) for w in spec.split(',') if (j,t,w) not in old]
        if not D:continue
        env=Envelope(c,h[:2],h[2]+min(0.,min(t for j,t,w in D)),K,N,mp,n)
        M=env.M
        print('prepared %.1fs'%(perf_counter()-t0),name,c,h[:5],theta,u,flush=True)
        for j,t,w in D:
            if w=='low':Q=u[:,None]
            elif w=='all':Q=None
            elif w=='infty':Q=ratio_basis(None)
            elif w=='each':
                Q=np.array([[u[0],0.],[0.,u[1]],[u[2],0.],[0.,u[3]]])
            else:Q=ratio_basis(float(w)*theta)
            M.projection=Q
            r=env.solve(h[j-1]+t,verbose=False,tight=False,allowed=h[2:j-1])
            r.update(name=name,label=j,offset=t,control_start=h[j-1],tag=tag,which=w,target=theta,ref=u.tolist())
            arcok=Q is None or Q.shape[1]==3
            if r['margin']>1.e-10 and arcok:r.update(arcs=cut(M,np.array(r['dual'])))
            print(name,'h%d'%j,'%.8f'%r['gap'],w,'margin %.3g last %.3g t%.1f'%(r['margin'],r['steps'][-1]['t'],r['time']),r.get('arcs',''),flush=True)
            if r['margin']>1.e-10 and (check==2 or check and t==0. and w in ('1','low','each')):r['proof']=verify(r,bits=max(960,13*N))
            with open(filename(name,K,tag),'a') as f:print(json.dumps(r,allow_nan=False),file=f)
if __name__=='__main__':run(*sys.argv[1:])
