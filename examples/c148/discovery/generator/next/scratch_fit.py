"""Only a coarse c,h1,h2,h3 neighborhood. Candidate vertices are obtained
by multistart with no OPE initialization. Test all possible internal signs
on the three light labels as separate exact subproblems and keep the
unrestricted parity-preserving fit. This is conditional discovery near
the supplied three-label neighborhood, not an unrestricted search.
"""
from infer_vertices import *
from mesh_fit import groups
from ablation import compare
def hypothesis(A,sign,count=60,seed=4533):
    sig=np.prod(np.array(sign)[A.m.indices[A.active-A.m.n]],axis=1)
    free=np.flatnonzero(sig>0)
    if not len(free):return []
    rng=np.random.default_rng(seed)
    base=np.zeros(10)
    def fun(t,jac=False):
        base[free]=t
        if jac:return A.C[:,1:]@A.jac(base)[:,free]
        return A.C[:,0]+A.C[:,1:]@A.features(base)
    ref=[]
    for j in range(count):
        z=rng.normal(size=len(free))*rng.uniform(.5,4.)
        R=least_squares(fun,z,jac=partial(fun,jac=True),method='lm',max_nfev=150,x_scale='jac',
            ftol=2.e-12,gtol=1.e-12,xtol=2.e-12)
        base[free]=R.x
        v=base.copy()
        if max(abs(v))>14:continue
        loss=la.norm(R.fun)
        ix=next((k for k,(a,f,n) in enumerate(ref) if la.norm(f-A.gauge*v,axis=1).min()<.13),None)
        if ix is not None:
            last,g,n=ref[ix]
            ref[ix]=(loss,v,n+1) if loss<last else (last,g,n+1)
        else:ref.append((loss,v,1))
    return sorted(ref,key=lambda q:q[0])
def scan(case,degree=2,K=22,gap=.25,ep=1.e-8,scanfile='signs',count=112,top=1,loops=17,iters=110):
    T=Table(case,degree)
    A=Search(T,K)
    cut=round(T.u[2],1)+gap
    A.initialize(cut,ep)
    for sign in it.product([1,-1],repeat=3):
        v=hypothesis(A,sign,count=count)
        for j,(cost,z,n) in enumerate(v[:top]):
            # Only the starting hypothesis uses an internal sign rule.
            # In the PSD update all ten parity-allowed low couplings are
            # free. The high basis includes both parities.
            print(case,sign,j,n,'%.6g'%cost,np.round(z,4),flush=True)
            data=dict(case=case,cut=cut,ep=ep,j=j,count=n,cost=cost,vertices=z.tolist(),hyp=sign)
            if loops:
                zz,F,h=A.positivefit(z,loops=loops,steps=iters)
                X=packed_from_mesh(A.S,F,merge=.19,minmass=.00008,overlap=.94)
                trial=compress_all(X,17,17.,1.4)
                y=A.S.D.y.copy();y[A.active]=zz
                u=store_solution(A.S,trial,y)
                u.update(initial=A.model(zz),cut=cut,ep=ep,phase=0)
                data.update(positive=zz.tolist(),stat=h,mesh=u)
                _,p=groups(u)
                print('project',sign,'%.6g'%h[-1][0],np.round(zz,3),'peaks',np.round(p[:7,0],4) if len(p) else [],flush=True)
            saverec(scanfile,data)
def fit(case,degree,n,K,src='postmesh',gap=.25,rank=0,which='best',out='scratch',noise=.01,seed=841305,cutshift=.25,nh=148,window=1.42,steps=75):
    T=Table(case,degree)
    data=[s for s in readrows(fits/(src+'.jsonl')) if 'mesh' in s and s['mesh']['base']==case and abs(s['cut']-round(T.u[2],1)-gap)<.001]
    if which!='best':data=[s for s in data if tuple(s['hyp'])==tuple((1 if a=='+' else -1) for a in which)]
    srcrow=sorted(data,key=lambda d:d['stat'][-1][0])[rank]
    q=srcrow['mesh']
    ex,s=groups(q)
    print(case,src,srcrow.get('hyp'),srcrow['stat'][-1][0],noise,'levels',np.round(s[:n-3,:3],4),flush=True)
    if len(ex)<n-3:raise ValueError('not enough peaks')
    low=highmodel(q['initial'],ex[:n-3])
    cut=round(float(low['v'][n-1]),1)+cutshift
    return compare(T,n,K,mode='rev',cut=cut,seeddata=low,eps=(1.e-5,1.e-7,1.e-9,1.e-10,1.e-11),nh=nh,seed=seed,
                   amp=noise,steps=steps,window=window,out=out)
if __name__=='__main__':
    a=sys.argv
    for case in a[2].split(','):
        if a[1]=='scan':
            scan(case,*[t(s) for t,s in zip([int,int,float,float,str,int,int,int,int],a[3:])])
        else:
            fit(case,*[t(s) for t,s in zip([int,int,int,str,float,int,str,str,float,int,float,int,float,int],a[3:])])

