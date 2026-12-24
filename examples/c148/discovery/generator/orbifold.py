"""Post-fit identifications and independent tests. k=5 only.
The nonintegral labels here are deliberately kept out of the optimizer.
Compare the conjugation orbit and the split neutral j=1 Cardy boundaries.
"""
from local_check import *
from local import triangular,R,gm
from collections import defaultdict
from fractions import Fraction
def spectrum(j,m,sgn=None,N=36,vac=False):
    """SU(2)_5 Weyl numerator projected onto U(1) charge 2m. Optionally
    take the natural Weyl-even or Weyl-odd module at zero charge.
    Return Virasoro primary multiplicities, after removing the Cartan boson."""
    assert sgn is None or m==0
    d={(0,0):1}
    for l in range(1,N+1):
        for k in (-1,1):
            t=defaultdict(int)
            for (p,w),u in d.items():
                for h in range((N-p)//l+1):t[p+l*h,w+k*h]+=u
            d=t
    # sum over affine translations of spin j, with reflection of negative spins
    v=[];tr=[]
    for a in range(-N,N+1):
        k=j+7*a;shift=7*a*a+(2*j+1)*a
        if shift>N:continue
        v.append((shift,k if k>=0 else -k-1,1 if k>=0 else -1))
    par=[sum(s*d.get((i-l,m-w),0) for l,r,s in v for w in range(-r,r+1)) for i in range(N+1)]
    if sgn is not None:
        tr=[sum(s*(-1)**r for l,r,s in v if l==i) for i in range(N+1)]
        for l in range(2,N+1,2):
            for h in range(l,N+1):tr[h]+=tr[h-l]
        assert all((u+t)%2==0 for u,t in zip(par,tr))
        par=[(u+sgn*t)//2 for u,t in zip(par,tr)]
    for l in range(1,N+1):
        for h in range(N,l-1,-1):par[h]-=par[h-l]
    if vac:par[1]+=1
    assert min(par)>=0
    h0=Fraction(j*(j+1),7)-Fraction(m*m,5)
    return [h0+k for k,count in enumerate(par) for _ in range(count)]
def examples(N=30):
    vac=spectrum(0,0,N=N,vac=True)
    even=spectrum(0,0,1,N,True)
    return dict(parent=vac,even=even,
       fractional=sorted(vac+spectrum(1,0,N=N)),
       orbit=sorted(vac+spectrum(0,2,N=N)),
       other_orbit=sorted(vac+spectrum(0,1,N=N)),
       split=sorted(even+spectrum(1,0,1,N)+spectrum(2,0,1,N)))
def orbitgrams(N,bits=620):
    s=source(N,'high')
    with gm.context(precision=bits):
        c='8/7';a=3;d=R(6)/5
        # F_X(z)=(z(1-z))^(-2d) [1-2d z(1-z)+q z²(1-z)²].
        # No spin one exchange, and the stress tensor fixes q.
        q=2*d*d/(R(8)/7)-3*d+2*d*d
        U=triangular(c,(d,d,d,d),N,bits,[(k,k-2*d) for k in range(3)])
        X=U@np.array([R(1),-2*d,q],dtype=object)
        # Z is the dimension-3 current, X the ground state at 6/5.
        # F_ZZXX = z^(-2d) P(z²/(1-z)), degree a from ZX -> X.
        B=triangular(c,(a,a,d,d),N,bits,[(2*i,-i) for i in range(4)])
        V=triangular(c,(a,d,d,a),N,bits,[(a-i,2*i-2*d) for i in range(4)],offset=d)
        # leading channel in ZX fixed by XX -> Z. No extra primary at d+1.
        t=np.array([R(1),2*a*d/(R(8)/7),0,X[3]],dtype=object)
        t[2]=-(V[1]@t)/V[1,2]
        x=np.array(X,float);v=np.array(V@t,float);z=np.array(B@t,float);y=s[:,0]
        return x,y,z,v,np.array(t,float)
def orbits(N=72,verbose=False):
    x,y,z,v,t=orbitgrams(N)
    p=x[3]**.5
    seq=[(1.2,0.,p,0.),(3.,p,0.,0.)]
    if verbose:
        print('P',t,'C_XXZ',p,'C_XZY',v[2]**.5)
        print('m X Y Z V_{m+6/5}')
    pm=np.sqrt(np.maximum(np.arange(N+1)-1/168,0.))
    scales=np.stack([scale01(8/7,np.sqrt(h-1/168),np.sqrt(h-1/168),pm) for h in (1.2,3.)]).T
    for j in range(N+1):
        L=np.array([[x[j],z[j]],[z[j],y[j]]])/np.outer(scales[j],scales[j])
        R,B=np.linalg.eigh(L)
        if verbose and j<=15:print(j,np.round([x[j],y[j],z[j],v[j]],9),np.round(R,10))
        if j>3:
            for a,w in zip(R[::-1],B.T[::-1]):
                if a>max(max(abs(R))*1.e-8,1.e-8):
                    w=w*scales[j]
                    seq.append((float(j),w[0]*np.sqrt(a),0.,w[1]*np.sqrt(a)))
        if j>=2 and 1.2+j<=N and v[j]>1.e-90:
            seq.append((1.2+j,0.,(1. if j%2==0 else 1j)*np.sqrt(v[j]),0.))
    seq.sort()
    m=Natural(8/7,2,2,len(seq),9,34,imag=True,dd=True,H=N)
    v1=np.zeros(m.nx)
    for i,(h,C,D,E) in enumerate(seq):
        v1[i]=h
        for a,b,w in [(1,1,C),(1,2,D),(2,2,E)]:
            k=tuple(sorted((a,b,i+1)))
            v1[m.keys[k]]=w.real
            if len(set(k))==3:v1[m.keys[k+('i',)]]=w.imag
    return m,v1
def chiral():
    from promote import measure
    for name,q in examples().items():print(name,*[str(x) for x in q if x<=13])
    m,v=orbits(44,True)
    print('visible',v[:20]);print('crossing',measure(m,v,K=14,N=56,mp=True))
if __name__=='__main__':chiral()
