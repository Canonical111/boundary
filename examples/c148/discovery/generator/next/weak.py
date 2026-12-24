"""Use the tangent space to screen additional single primary exchanges.

This computes a *local* cost profile for fixed new weight and parity,
after projecting out the linearized changes in all fitted light data.
Fit rank-one exchanged products of both signs as a diagnostic only.
"""
from scan import *
from replay_gap import fits as seeds
from scipy.optimize import minimize
import itertools as it
def features(b,h,ext=None):
    if ext is None:ext=b.ext
    m=b.m;e=m.e
    d=m.d;u=np.sqrt(ext-d);p=np.sqrt(h-d)
    scale=np.stack([scale01(m.c,u[i-1],u[j-1],p)*scale01(m.c,u[k-1],u[l-1],p)
                        for i,j,k,l in m.recs],axis=1)
    raw=b.tensors(ext,h,m.c)[0][:,1:,:].transpose(1,0,2)
    F=raw*scale[:,:,None]
    iw,jj=np.divmod(m.mask[m.mask%2==0]//2,m.L)
    ans=[]
    pairs=highgrams(m)
    for im in [0,1]:
        labels=[(a,b) for a,b in it.combinations_with_replacement(range(1,e+1),2) if a!=b or not im]
        ij=np.triu_indices(len(labels))
        A=np.zeros((len(h),len(iw),len(ij[0])))
        for l,(i,j) in enumerate(zip(*ij)):
            p1=labels[i];p2=labels[j]
            mult=(1 if p1[0]==p1[1] else np.sqrt(2.))*(1 if p2[0]==p2[1] else np.sqrt(2.))
            for a,r,z in pairs.get((p1,p2,im),[]):
                ids=np.flatnonzero(iw==a)
                J=jj[ids]
                fac=z*mult/b.scale[a,J]
                if r:fac*=-m.sg[J]
                rec=(m.ft if r else m.fs)[a]
                A[:,ids,l]+=F[:,rec,:][:,J]*fac
        ans.append((A,labels,ij))
    return ans
def projected(r,J,W,A,hold=()):
    use=np.setdiff1d(np.arange(J.shape[1]),hold)
    wj=W@J[:,use]
    U,s,V=la.svd(wj,full_matrices=False)
    U=U[:,s>3.e-14*s[0]]
    y=W@r;y-=U@(U.T@y)
    Z=W@A;Z-=U@(U.T@Z)
    return y,Z
def one(y,A,ij,sign=1,starts=5):
    """Minimize over a rank-one PSD contribution. Return improvement in
    squared norm, norm of vertices and direction. 'sign=-1' is unphysical.
    """
    r=sign*y
    k=max(ij[1])+1
    T=np.zeros((k,k,len(ij[1])))
    T[(*ij,np.arange(len(ij[0])))]=1.
    T=.5*(T+T.transpose(1,0,2))
    E=A.T@r
    H=np.tensordot(T,E,1)
    L=T*(1+np.eye(k)[:,:,None]**0) if False else T
    w,v=la.eigh(H)
    M=max(1e-32,la.norm(A))
    if w[0]>=0:return 0.,0.,np.zeros(k)
    # Normalize amplitudes by a conditioning transform built from the
    # Frobenius norm of the response to a single-leg contraction.
    X=(T.reshape(k*k,-1)@A.T).reshape(k,-1)
    U=la.eigh(X@X.T)
    S=(U[1]*np.maximum(U[0],M*M*1.e-30)**(-.25))@U[1].T
    P=(S@T.reshape(k,-1)).reshape(T.shape)
    P=(S@P.transpose(1,0,2).reshape(k,-1)).reshape(T.shape)
    P=.5*(P+P.transpose(1,0,2))
    G=A.T@A
    def fun(t):
        R=(t@P.reshape(k,-1)).reshape(k,-1)
        h=t@R
        row=h@G
        return float(h@(row+2*E)),4*R@(row+E)
    u,d=la.eigh(S@H@S)
    dirs=[a for z,a in zip(u,d.T) if z<0]
    rng=np.random.default_rng(57654)
    # Closest unconstrained symmetric matrix.
    x=la.lstsq(A,-r,cond=2.e-12)[0]
    Y=np.zeros((k,k));Y[ij]=x;Y[ij[::-1]]=x
    a,b=la.eigh(Y)
    dirs.extend(la.solve(S,b[:,a>0]).T[::-1])
    dirs+=list(rng.normal(size=(starts,k)))
    best=0.;sol=np.zeros(k)
    for a in dirs:
        a=a/la.norm(a);x=S@a
        z=A@(x[ij[0]]*x[ij[1]])
        scale=-(z@r)/(z@z)
        if scale<=0:continue
        res=minimize(fun,np.sqrt(scale)*a,jac=True,method='BFGS',options={'gtol':1.e-8,'maxiter':62})
        if res.fun<best:
            best=res.fun;sol=S@res.x
    return -best,la.norm(sol),sol
def calculate(name,K,n,eps,hh,out,e=3,seed0=None,hold=(),show=False,neg=True,cut=None):
    q=seeds(n=n)[name] if seed0 is None else seed0
    if cut is None:cut=q['cut']
    bank=Bank(name);m=Natural(bank.c,e,e,e+1,K,bank.full.N,True,True,H=bank.full.H)
    b=bank.restrict(m);P=Tail(b,cut);sv=P.spectral()
    D=Low(b,q,n)
    for ep in np.r_[np.geomspace(max(eps,1.e-9),eps,3)]:
        W=P.projector(K,ep,s0=sv)
        z=D.solve(W,P.T,gap=cut,steps=65,hold=hold)
    r,J=D.raw(D.y[D.active],True)
    h=np.array(hh)
    t0=perf_counter()
    print(name,K,n,eps,'cost',z['cost'],'hold',hold,flush=True)
    for im,(A,labels,ij) in enumerate(features(b,h,D.y[:e])):
        y,Z=projected(r,J,W,A,hold=hold)
        ans=[]
        for i,p in enumerate(h):
            a=Z[i]
            rec=dict(base=name,c=q['c'],K=K,n=n,e=e,h=float(p),cost=z['cost'],parity=1-2*im,
                 hold=list(hold),reg=eps,labels=labels,projected_norm=la.norm(y))
            for sign in ([1,-1] if neg else [1]):
                gain,amp,X=one(y,a,ij,sign)
                rec['positive' if sign==1 else 'negative']=dict(gain=gain,norm=amp,X=X.tolist())
            u=la.lstsq(a,-y,cond=1.e-12)[0];t=np.zeros((len(labels),)*2);t[ij]=u;t[ij[::-1]]=u
            eig=la.eigvalsh(t)
            rec.update(signed_eigen=eig.tolist(),signed_gain=la.norm(a@u)**2)
            saverec(out,rec);ans.append(rec)
        def fmt(a,k):
            s=a[k]
            return 'h%.5f %.3g X%.3g'%(a['h'],s['gain'],s['norm'])
        for k in (['positive','negative'] if neg else ['positive']):
            most=max(ans,key=lambda a:a[k]['gain'])
            print(im,k,fmt(most,k),'t%.3f'%(perf_counter()-t0),' '.join(fmt(v,k) for v in ans) if show else '',flush=True)
if __name__=='__main__':
    a=sys.argv
    for name in a[1].split(','):
        calculate(name,int(a[3]),int(a[4]),float(a[5]),np.linspace(float(a[6]),float(a[7]),int(a[8])),a[2],int(a[9]) if len(a)>9 else 3,show=int(a[8])<14)

