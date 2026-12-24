"""Learn the ten lowest real vertices in the three-field sector from
scratch. The inputs are a charge neighborhood and estimates of h1-3.
Relax the products to a Gram matrix, factor per exchanged label, align
the signs and refit the common vertices. No reference tensor is read.
"""
from ablation_psd import *
from weak import features
def grams(T,K=22,eps=(1.e-4,1.e-6,1.e-8),gap=.25,psd=0):
    B=AtCenter(T)
    m=Natural(T.u[-1],3,3,3,K,B.full.N,True,True,H=B.full.H)
    b=B.restrict(m)
    P=Tail(b,round(T.u[2],1)+gap)
    sv=P.spectral()
    h=T.u[:3].copy()
    D,labels,ij=features(b,h,h)[0]
    active=np.array([i for k,i in m.keys.items() if len(k)==3])
    pos=np.array([[np.flatnonzero(active==m.keys[tuple(sorted([i,j,k]))])[0] for i,j in labels] for k in [1,2,3]])
    pairs,ii=np.unique(np.sort(pos[:,ij].transpose(0,2,1).reshape(-1,2),axis=1),axis=0,return_inverse=True)
    loc=ii.reshape(len(pos),-1)
    A=np.zeros((len(P.mask),len(pairs)))
    for k,j in enumerate(loc):A[:,j]+=D[k]
    x=np.zeros(m.nx);x[:3]=h
    r=b.ev(m.unpack(x)).real.ravel()[P.mask]+P.T[0]
    # Check the indexing and normalization against the crossing residual.
    t=np.random.default_rng(51559).normal(size=len(active))
    x[active]=t
    assert la.norm(b.ev(m.unpack(x)).real.ravel()[P.mask]+P.T[0]-r-A@np.prod(t[pairs],axis=1))<5.e-13
    out=[]
    for ep in eps:
        if psd:
            rdm=dict(**m.export(m.unpack(x)),sign=[1]*3,anti=[1]*3,base=T.case)
            S=PSD(B,rdm,3,K,3,ep,step=.94,order=8,cut=P.cut,mode='rev')
            S.right=S.W@(r-P.T[0])
            S.J=L=S.W@A
            ns=la.norm(L,axis=0)
            U,s,V=la.svd(L/ns,full_matrices=False)
            take=s>s[0]*2.e-13;S.Q=U[:,take]
            S.inv=((V[take].T/ns[:,None])/s[take])@S.Q.T
            F,Y,hist=S.iterate(steps=psd)
            z=S.right+S.forward(F)
            print('positive upper',show(packed_from_mesh(S,F,merge=.19,minmass=.0001,overlap=.94),12,2.),flush=True)
        else:
            W=P.projector(K,ep,s0=sv)
            z=W@r;L=W@A
        v,_,rank,s=la.lstsq(L,-z,cond=1.e-12)
        top=[];eig=[]
        for l in loc:
            a=np.zeros((len(labels),len(labels)))
            a[ij]=a[ij[::-1]]=v[l]
            e,d=la.eigh(a)
            top.append(d[:,-1]*np.sqrt(max(0.,e[-1])))
            eig.append(e[::-1].tolist())
        def align0(seed):
            val=np.concatenate([f*g for f,g in zip(seed,top)])
            cnt=np.bincount(pos.ravel())
            a=np.bincount(pos.ravel(),val)/cnt
            return la.norm(a[pos.ravel()]-val),a
        loss,u=min((align0((1.,*a)) for a in it.product([-1.,1.],repeat=2)),key=lambda t:t[0])
        def fun(t,jac=False):
            if jac:
                G=np.zeros((len(pairs),len(t)))
                G[np.arange(len(pairs)),pairs[:,0]]=t[pairs[:,1]]
                G[np.arange(len(pairs)),pairs[:,1]]+=t[pairs[:,0]]
                return L@G
            return z+L@np.prod(t[pairs],axis=1)
        res=least_squares(fun,u,jac=partial(fun,jac=True),method='lm',max_nfev=80,x_scale='jac',xtol=5.e-13,ftol=1.e-12)
        x[active]=res.x
        q=dict(**m.export(m.unpack(x)),sign=[1]*3,anti=[1]*3,base=T.case,gram_eps=ep,
             linear=la.norm(z+L@v),consistent=loss,initialcost=la.norm(fun(u)),cost=la.norm(res.fun),
             rank=int(rank),singular=s.tolist(),gram_spectra=eig,estimate=u.tolist(),positive=psd)
        print(T.case,ep,'gram%.3g loss%.4g cost%.5g'%(q['linear'],loss,q['cost']),np.round(res.x,5),'eig',np.round(np.array(eig)[:,:2].ravel(),3),flush=True)
        out.append(q)
    return out
if __name__=='__main__':
    a=sys.argv
    for case in a[1].split(','):
        t=Table(case,int(a[2]))
        qs=grams(t,int(a[3]),list(map(float,a[4].split(','))),*map(float,a[6:7]),*map(int,a[7:]))
        for q in qs:saverec(a[5],q)

