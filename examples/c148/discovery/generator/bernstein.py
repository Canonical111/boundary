"""Continuum check for a *finite descendant truncation*.

For fixed real external weights, every sampled functional of the Taylor
coefficients has a common positive (16q0)^h factor. After its removal the
entries are rational in the internal h. Multiply by a common denominator
from the Kac poles and perform a polynomial matrix positivity test. All
polynomial arithmetic and re-expansion use MPFR. Eigenvalue signs use
binary64 after scaling, with an explicit numerical guard.

This is a numerical certificate for the truncated rational approximation.
No uniform bound on the omitted infinite descendant tail is asserted.
"""
from twogap import *
from math import comb
import accurate
import gmpy2 as gm
R=gm.mpfr
C=gm.mpc
def arr(v):return np.array(v,dtype=object)
def dotrow(row,z):
    a=R(0)
    for t in reversed(row):a=a*z+t
    return a
def divisor(c,g,N,bits):
    d,lev,mirror,poles,*_=accurate.basis(c,N,False,bits)
    D=arr([R(1)])
    for p,m in zip(poles,mirror):
        a=g-p
        if m:q=[a.real**2+a.imag**2,2*a.real,R(1)]
        else:q=[a.real,R(1)]
        D=np.convolve(D,arr(q))
    assert D[0]>0
    size=len(D)-1
    s=D[0]**(R(1)/size)
    quot={}
    for p in poles:
        a=g-p
        z=np.empty(size,object)
        if abs(a)>=s:
            z[0]=D[0]/a
            for i in range(1,size):z[i]=(D[i]-z[i-1])/a
        else:
            z[-1]=C(D[-1])
            for i in range(size-1,0,-1):z[i-1]=D[i]-a*z[i]
        drift=max(abs(np.convolve(z,arr([a,R(1)]))-D))
        if drift/max(abs(D))>1.e-64:raise ArithmeticError('insufficient precision in pole division')
        quot[p]=z
    return D,quot,s
def times_divisor(c,seq,g,D,quot,N,bits):
    # coef[n](h) times D(h), in powers of h-g.
    B,poles,mirror=accurate.setup(c,seq,N,bits)
    W=np.array([quot[p] for p in poles],dtype=object)
    re=np.array([[z.real for z in row] for row in W],dtype=object)
    im=np.array([[z.imag for z in row] for row in W],dtype=object)
    out=[D]
    for b in B[1:]:
        if not b:
            out.append(None);continue
        real=arr([z.real*(1+int(m)) for z,m in zip(b,mirror)])
        imag=arr([z.imag*(1+int(m)) for z,m in zip(b,mirror)])
        out.append(real@re[:len(b)]-imag@im[:len(b)])
    return out
def lag(c,seq,g,N,L):
    d=(R(c)-1)/24;A=2*sum(map(R,seq))-6*d
    A0=max(R(1),A)
    tau=2*gm.const_pi()
    norm=[R(1)]
    for j in range(1,L):norm.append(norm[-1]*gm.sqrt(R(j)/(A0+j-1)))
    out=[]
    for n in range(N+1):
        p=[arr([R(1)])]
        x=tau*(g-d+n)
        for j in range(L-1):
            t=np.convolve(p[j],arr([A+2*j-x,-tau]))
            if j:t[:j]-=p[j-1]*(A+j-1)
            p.append(t/(j+1))
        out.append([t*v for t,v in zip(p,norm)])
    return out
def regroup(L,coef,P,y,order):
    z=np.full(len(coef[0])+L-1,R(0),object)
    for n,u in enumerate(coef):
        if u is None:continue
        t=np.full(L,R(0),object)
        for w,r in zip(y,order):t[:r+1]+=P[n][r]*w
        z[:len(t)+len(u)-1]+=np.convolve(u,t)
    return z
def polynomial(M,y,g,N=None,bits=960):
    if N is None:N=M.N
    with gm.context(precision=bits):
        g=R(g)
        c=M.c;m=M.m;nr=len(M.high)
        D,W,s=divisor(c,g,N,bits)
        Q=np.full((len(D)+m.L-1,nr,nr),R(0),object)
        for k,r in enumerate(m.recs):
            seq=tuple(M.ext[np.array(r)-1])
            C0=times_divisor(c,seq,g,D,W,N,bits)
            P=lag(c,seq,g,N,m.L)
            for rec,mat,sg in [(m.fs,M.highmat[0][0],np.ones(m.L)),(m.ft,M.highmat[1][0],-m.sg)]:
                for j in np.flatnonzero(rec==k):
                    take=np.flatnonzero(M.iw==j)
                    o=M.ord[take]
                    w=[R(y[l])*R(sg[i])/R(M.scale[j,i]) for l,i in zip(take,o)]
                    row=regroup(m.L,C0,P,w,o)
                    for a,b in zip(*np.where(mat[:,:,j]!=0.)):
                        Q[:,a,b]+=row*R(mat[a,b,j])
        return Q,D,s
def checkpoly(M,y,g,Q,D,bits=864):
    # Compare independently calculated sampled channel sums, before
    # scaling the spectral coordinates, to the rational expression.
    h=M.grid
    a=M.H@y
    err=0.;peak=0.
    with gm.context(precision=bits):
        for j,z in enumerate(h):
            t=R(z)-R(g)
            norm=(16*gm.exp(-gm.const_pi()))**R(z)/dotrow(D,t)
            f=np.array([[float(dotrow(Q[:,b,d],t)*norm) for d in range(Q.shape[1])] for b in range(Q.shape[2])])
            err=max(err,float(la.norm(a[j]-f)/max(1.e-60,la.norm(f))))
            peak=max(peak,float(la.norm(a[j]-f)))
    return err,peak
def rawval(Q,x):
    return np.array([[float(dotrow(Q[:,i,j],x)) for j in range(Q.shape[2])] for i in range(Q.shape[1])])
def ctrl(Q,s):
    L=len(Q)-1
    # Homogeneous variables u=1-t, v=t, h=g+s v/u. Terms have a common
    # positive u^L. Only the binomial normalization remains.
    return Q*arr([s**j/comb(L,j) for j in range(L+1)])[:,None,None]
def subdivide(X):
    v=np.empty_like(X);u=np.empty_like(X)
    u[0]=X[0];v[-1]=X[-1]
    for j in range(1,len(X)):
        X=X[:-1]+X[1:]
        t=gm.mul_2exp(R(1),-j)
        u[j]=X[0]*t;v[-1-j]=X[-1]*t
    return u,v
def sign_controls(M):
    # Use a common scale per control, then a positive diagonal congruence.
    a=np.max(abs(M),axis=(1,2))
    if min(a)==0:raise ValueError('zero matrix')
    U=np.array(M/a[:,None,None],float)
    d=np.sqrt(np.maximum(1.e-48,abs(np.diagonal(U,axis1=1,axis2=2))))
    Z=U/d[:,None,:]/d[:,:,None]
    return np.linalg.eigvalsh(Z)[:,0]
def certify(Q,g,s,prec=896,depth=21,tol=2.e-10):
    with gm.context(precision=prec):
        X=ctrl(Q,s)
        norm=float(s)
        def h(t):return float(g+norm*t/(1-t)) if t<1. else None
        queue=[(0.,1.,0,X)]
        levels=0;cells=0;minimum=np.inf
        while queue:
            a,b,l,M=queue.pop()
            v=sign_controls(M);worst=float(np.min(v))
            levels=max(levels,l)
            if worst>tol:
                cells+=1;minimum=min(worst,minimum);continue
            if min(v[0],v[-1])<-tol or l==depth:
                x=a if v[0]<=v[-1] else b
                return dict(positive=False,witness=h(x),left=h(a),right=h(b),min_control=worst,
                            endpoint=float(min(v[0],v[-1])),depth=levels,cells=cells)
            u,w=subdivide(M)
            mid=.5*(a+b)
            queue.append((mid,b,l+1,w));queue.append((a,mid,l+1,u))
        return dict(positive=True,depth=levels,cells=cells,min_control=minimum)
def verify(row,N=None,bits=912,level=22):
    if row.get('bands'):
        from windows import verify_intervals
        return verify_intervals(row,N=N,bits=bits,level=level)
    t0=perf_counter()
    K=row['K']
    if N is None:N=row['N']
    g=row['gap'];y=np.array(row['dual'])
    h=np.unique(np.r_[g+np.array([0.,.001,.013,.21,.76,1.52,2.77]),np.geomspace(g+3.,126.,22)])
    fixed=np.array(row.get('allowed',[]))
    h=np.r_[fixed,h]
    M=MatrixGrid(row['c'],row['ext'],h,K,N,mp=352)
    if 'order' in row and not np.array_equal(M.mask,row['order']):raise ValueError('moment order mismatch')
    M.projection=row.get('projection')
    M.scales()
    low=M.evaluate(y)
    P,D,s=polynomial(M,y,g,bits=bits)
    err,peak=checkpoly(M,y,g,P,D,bits=bits)
    print(row['name'],K,N,g,'degree',len(P)-1,'low',low[:2],'grid rel',err,'abs',peak,'%.2fs'%(perf_counter()-t0),flush=True)
    b=certify(P,g,s,bits,depth=level)
    b.update(K=K,N=N,ref=row['N'],ext=row['ext'],gap=g,bits=bits,c=row['c'],name=row['name'],sample_err=err,sample_abs=peak,
                  vacuum=low[0],low=low[1],degree=len(P)-1,sec=perf_counter()-t0,allowed=fixed.tolist(),
                  discrete=low[2][:,:len(fixed)].min(axis=0).tolist() if len(fixed) else [])
    b['all_positive']=bool(b['positive'] and min(b['discrete']+[b['low'],b['vacuum']])>2.e-12)
    print(b,flush=True)
    return b
def pilot(name='branch',K=10,tag='B',j=1,bits=912,N=0):
    K,j,bits,N=map(int,[K,j,bits,N])
    row=read(name,K,tag)[j]
    out=verify(row,N or None,bits)
    p=root/'diagnostic'/'twogap'/f'proof_{name}_{K}_{tag}_{j}_{bits}_{N}.json'
    p.write_text(json.dumps(out,allow_nan=False))
if __name__=='__main__':pilot(*sys.argv[1:])
