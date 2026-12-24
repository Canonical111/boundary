"""Compress a positive response by block Gauss quadrature and reoptimize.
Column moments of a rank-one spectral measure agree through order 2k-1
for k block steps (before roundoff and any deliberate rank truncation)."""
from positive_atoms import *
def gauss_one(t,k=23,lo=22.,slope=1.35):
    a=t[:,0]<lo
    keep=t[a];high=t[~a]
    if len(high)<=k*(t.shape[1]-1):return t
    h=high[:,0];s=high[:,1:]*np.exp(-.5*slope*(h-lo))[:,None]
    u=s
    A=None
    for j in range(k):
        if j:
            for p in (1,2):u-=A@(A.T@u)
        U,d,V=la.svd(u,full_matrices=False)
        U=U[:,d>d[0]*2.e-13]
        if U.shape[1]==0:break
        A=U if A is None else np.column_stack((A,U))
        u=(h-lo)[:,None]*U
    y,Z=la.eigh(A.T@(h[:,None]*A))
    v=Z.T@(A.T@s)
    out=np.column_stack((y,v*np.exp(.5*slope*(y-lo))[:,None]))
    return np.vstack([keep,out])
def compress_all(X,k=23,lo=22.,slope=1.35):
    return [gauss_one(t,k,lo,slope) for t in X]
def wavefiles(name):
    for p in (fits).glob('wave*.jsonl'):
        for q in readrows(p):
            if q['base']==name and q['e']==3:yield q
def seed(name):
    return min(wavefiles(name),key=lambda q:q['actual'])
def diagnostic(name):
    q=seed(name)
    src=seeds(pattern='shift*' if name in ['starts/w114900000.json','starts/w114700000.json'] else 'scan*')[name]
    S=PSD(Bank(name),src,10,24,3,reg=1.e-10,step=.86,order=8,cut=q['cut'])
    X=packed_from_model(S,q)
    p=Packed(S,.05)
    z=p.forward(X)
    print(name,[len(t) for t in X],la.norm(z),la.norm(S.proj(z+S.right)))
    for k in (12,16,20,24,28,32):
        for slope in (0.,.9,1.8):
            A=compress_all(X,k,20.,slope)
            u=p.forward(A)
            print(k,slope,[len(t) for t in A],max(np.max(abs(t[:,1:])) for t in A),'%.3g'%la.norm(u-z),'%.4g'%la.norm(S.proj(u+S.right)),flush=True)
if __name__=='__main__':diagnostic(sys.argv[1])

