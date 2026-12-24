from local_pair import Local
from packetmodel import *
from natural import *
import sys
def source(N=72,mode='high'):
    # Extend the recorded polynomial coefficients in spectral resolution.
    c='8/7';a,b=3,4
    m=Local(c,a,b,N,bits=620)
    old=json.loads((root/'calibration'/'sealed'/'calibration.json').read_text())
    t=f64(old['local_'+mode]['params'])
    return m.gram(t)
def decompose(G,eps=1.e-7):
    """Spectral factor of C11m C22m and |C12m|². Separate Z2 species.
    One basis vector for each nonzero Gram eigenvalue, with one vacuum."""
    p=G[4,0]**.5
    seq=[(3,0.,p,0.),(4,p,0.,G[4,2]/p)]
    for h,(x,y,z,v) in enumerate(G):
        if h<5:continue
        L=np.array([[x,z],[z,y]])
        R,B=np.linalg.eigh(L)
        if h%2==0:
            for d,vec in zip(R[::-1],B.T[::-1]):
                if d>max(max(abs(R))*eps,1e-8 if h<=7 else 0):
                    seq.append((h,vec[0]*np.sqrt(d),0.,vec[1]*np.sqrt(d)))
        if v>(1e-8 if h<=12 else 0):seq.append((h,0.,(1. if h%2 else 1j)*np.sqrt(v),0.))
    return seq
def model(G):
    seq=decompose(G)
    m=Natural(8/7,2,2,len(seq),9,34,imag=True,dd=True,H=len(G))
    v=np.zeros(m.nx)
    for i,(h,x,w,y) in enumerate(seq):
        v[i]=h
        for a,b,amp in [(1,1,x),(1,2,w),(2,2,y)]:
            k=tuple(sorted((a,b,i+1)))
            if k in m.keys:v[m.keys[k]]=amp.real
            if len(set(k))==3:v[m.keys[k+('i',)]]=amp.imag
    return m,v
def group_terms(G,box,dxq,pmax,packets):
    # The momentum block at h depends on h alone. Contract after summing
    # over the local Gram factors sharing the same h.
    m,v=model(G)
    M=m.n
    hlist=sorted(set(v[:M]))
    b=Model(8/7,2,2,len(hlist),9,34,imag=True,dd=True,H=len(G))
    u=np.zeros(b.nx);u[:b.n]=hlist
    Q=PacketModel(b,u,box=box,dxq=dxq,pmax=pmax)
    words=[(1,1,1,1),(2,2,2,2),(1,1,2,2),(1,2,1,2)]
    W,s,t=Q.terms(words,packets,save=True)
    U=m.array(v)
    i,a,j,k=(W-1).T
    S=U[i,a]*U[j,k];T=U[k,i]*U[a,j]
    idx=np.searchsorted([0.]+hlist,np.r_[0.,v[:M]])
    return np.r_[0.,v[:M]],W,S[:,:,None]*s[:,idx],T[:,:,None]*t[:,idx]
def calc(N,mode,box,dxq,pmax):
    G=source(N,mode);m,v=model(G)
    save=root/'calibration/local'/f'group_{mode}_{N}_{box}'
    t=perf_counter()
    h,W,S,T=group_terms(G,box,dxq,pmax,HELD+TRAIN[:2])
    np.savez_compressed(save.with_suffix('.npz'),h=h,W=W,S=S,T=T,box=box,dxq=dxq,pmax=pmax,G=G,v=v)
    print('elapsed',perf_counter()-t,'copies',m.n,'grid',box,dxq,pmax)
    for top in [8,12,16,20,24,28,32,40,48,56,64,72,80,96]:
        if top>N:continue
        raw,amp,rel=score(S[:,h<=top],T[:,h<=top])
        print(top,'rms',np.round(np.mean(rel**2,axis=-1)**.5,8),'peak',rel.max(),'raw',raw.max(),flush=True)
if __name__=='__main__':calc(int(sys.argv[1]),sys.argv[2],*map(float,sys.argv[3:]))
