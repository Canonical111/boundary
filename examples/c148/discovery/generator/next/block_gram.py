"""Faster *same* projected damped step using exact sparsity.
An internal weight is visible to many rows but a three-point entry can
only affect rows containing its external pair. Form the unprojected
Gram matrix by feature, then remove the free light tangent. Keep the
reference dense implementation for comparison.
"""
import numpy as np
from scipy import linalg as la
from time import perf_counter
def spans(P,X):
    groups=[]
    off=0
    for A,(left,right,out) in zip(X,P.ix):
        if not len(A):continue
        stride=A.shape[1]
        for j in range(stride):
            ii=np.unique(out if j==0 else out[(left==j)|(right==j)]).astype(np.intp)
            groups.append((ii,slice(off+j,off+A.size,stride)))
        off+=A.size
    return groups
def gram(D,Q,groups):
    n=len(D)
    M=np.zeros((n,n))
    for ix,r in groups:
        if len(ix)==n:
            A=np.ascontiguousarray(D.T[r,:])
            M+=A.T@A
        else:
            A=np.ascontiguousarray(D.T[r,:][:,ix])
            M[np.ix_(ix,ix)]+=A.T@A
    U=M@Q
    U-=Q@(.5*(Q.T@U))
    C=U@Q.T
    M-=C
    M-=C.T
    return M
def step(M,J,f,lam,Q=None):
    a=np.array(M,order='F',copy=True)
    a.flat[::len(M)+1]+=lam
    b=la.cho_solve(la.cho_factor(a,overwrite_a=True,check_finite=False),-f,check_finite=False)
    if Q is not None:b-=Q@(Q.T@b)
    return J.T@b
def check(P,X,steps=(1.e-3,1.e-6,1.e-9,1.e-11)):
    S=P.S;Q=S.Q
    r,D=P.forward(X,True)
    f=S.proj(S.right+r)
    D*=np.concatenate([np.tile(np.r_[.175,np.ones(a.shape[1]-1)],len(a)) for a in X])
    g=spans(P,X)
    print('matrix',D.shape,'entries',D.size,'support ratio',sum(len(ix)*D[:,r].shape[1] for ix,r in g)/D.size,flush=True)
    t0=perf_counter();M=gram(D,Q,g);t1=perf_counter()
    J=D-Q@(Q.T@D)
    A=J@J.T;t2=perf_counter()
    e=la.norm(M-A)/la.norm(A)
    print('gram sparse %.4f dense %.4f diff %.4g'%(t1-t0,t2-t1,e),flush=True)
    assert e<1.e-12
    for h in steps:
        x=step(A,J,f,h)
        y=step(M,D,f,h,Q)
        print(h,'rel(step) %.4g rel(pred) %.4g norm %.7g %.7g'%(
              la.norm(x-y)/la.norm(x),la.norm(J@(x-y))/la.norm(f),la.norm(f+J@x),la.norm(f+J@y)),flush=True)
def benchmark(c=1.15,n=10,K=28,e=4,tag='pos4_11500',w=1.,steps=0):
    from fifth import bank5,B4,fname,readrows,fits
    from polish import prepare,Packed
    q=readrows(fits/(tag+'.jsonl'))[-1]
    B=B4(c) if e==4 else bank5(c)
    S,X,_=prepare(fname(c),e=e,n=n,K=K,reg=1.e-10,base='r',cut=q['cut'],weight=w,bank=B,low=q,prior=q,mode='rev')
    P=Packed(S,.049)
    check(P,X)
    if steps:
        for obj in [True,False]:
            a,b=P.polish(X,steps,fast_gram=obj)
            print(obj,'time',b['seconds'],'final',b['final'],flush=True)
if __name__=='__main__':
    import sys
    benchmark(*[t(s) for t,s in zip([float,int,int,int,str,float,int],sys.argv[1:])])
