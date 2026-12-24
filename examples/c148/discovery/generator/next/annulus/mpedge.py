"""High precision single open-endpoint extremal functional.
M_k is the moment of y=x*Delta/2 of the reduced partition function.
On a boundary primary, y^k maps to B_k(z) where z=4*pi^2*(h-d)/x.
The generating function follows directly by taking x -> x(1-u).
No lower limit except positivity is put on the magnitudes in the bulk.
"""
from open_data import *
import gmpy2 as gm
from types import SimpleNamespace
R=gm.mpfr
gm.get_context().precision=320
def mp(x):return x if isinstance(x,R) else R(str(x))
def pmul(A,B):
    y=[R(0)]*(len(A)+len(B)-1)
    for i,a in enumerate(A):
        if a!=0:
            for j,b in enumerate(B):y[i+j]+=a*b
    return y
def pdiv(A,z):
    # quotient by y-z
    p=A[-1]
    q=[p]
    for v in A[-2:0:-1]:
        p=v+p*z;q.append(p)
    return list(reversed(q)),A[0]+p*z
def peval(A,z):
    p=A[-1]
    for v in A[-2::-1]:p=v+p*z
    return p
def derivative(p):return [a*i for i,a in enumerate(p)][1:]
def expand(p,z):
    a=p[:];t=[]
    while len(a)>1:
        a,r=pdiv(a,z);t.append(r)
    return t+a
def linear(y,p,k=0):
    return sum(a*b for a,b in zip(y[k:],p))
def polyB(n,X):
    # k! L_k^(-1/2)(z)
    L=[[R(1)],[R(.5),R(-1)]]
    for i in range(1,n):
        b=R(2*i)+R(.5);a=i*(i-R(.5))
        L.append([b*x-y-a*z for x,y,z in zip(L[-1]+[0],[0]+L[-1],L[-2]+[0,0])])
    D=[]
    for i in range(n+1):
        p=[R(0)]*(i+1)
        for k in range(i+1):
            v=math.comb(i,k)*X**(i-k)
            for j in range(k+1):p[j]+=v*L[k][j]
        D.append(p)
    return D
def transform(B,p):
    y=[R(0)]*len(p)
    for k,v in enumerate(p):
        for j,b in enumerate(B[k]):y[j]+=v*b
    return y
def moments(c,h,x,r,H=None):
    if H is None:H=max(h)+.05
    h=list(map(mp,h));x=mp(x);d=(mp(c)-1)/24;a=4*gm.const_pi()**2/x
    X=x*d;B=polyB(2*r+1,X);Z=a*(mp(H)-d)
    f=gm.sqrt(2*gm.const_pi()/x)*gm.exp(-X)
    z=[a*(hh-d) for hh in [0,1]+h]
    weights=[f*gm.exp(-b) for b in z];weights[1]*=-1
    inp=[sum(q*w**k for q,w in zip(weights,z)) for k in range(2*r+2)]
    M=[linear(inp,b) for b in B];U=[peval(b,Z) for b in B]
    V=[-gm.exp(-x)*x**j for j in range(len(B))];V[0]+=1
    return SimpleNamespace(c=c,r=r,h=h,x=x,a=a,d=d,M=M,U=U,V=V,Z=Z,H=H,B=B,f=f)
def quadrature(y,r):
    p=[R(1)];t=[0];u=R(1)
    a=[];b=[];v=[]
    for i in range(r):
        P=pmul(p,p);s=linear(y,P)
        al=linear(y,P,1)/s;bt=s/u
        a.append(al);b.append(bt);v.append(s)
        p,t,u=[x-al*y-bt*z for x,y,z in zip([0]+p,p+[0],t+[0,0])],p,s
    P=pmul(p,p)
    return SimpleNamespace(a=a,b=b,norm=v,p=p,P=P,f=linear(y,P),g=linear(y,P,1))
def mix(A,g,w):return [m-g*v+w*u for m,v,u in zip(A.M,A.V,A.U)]
def init_g(A,w=0):
    vals=[]
    for t in (-1,0,1):
        Q=quadrature(mix(A,R(t),w),A.r)
        vals.append(math.prod(Q.norm)*Q.f)
    l,b,h=vals;a=(l+h-2*b)/2;v=(h-l)/2
    z=v*v-4*a*b
    if z<0:raise ArithmeticError('complex determinant')
    roots=[(-v+sgn*gm.sqrt(z))/(2*a) for sgn in (-1,1)]
    for q in sorted(roots,reverse=True):
        if q>0 and min(quadrature(mix(A,q,w),A.r).norm)>0:return q
    raise ArithmeticError('no positive root')
def extremal(A,g=None,w=None):
    if w is None and g is None:
        for k in (2,1,3,4,0,6,9,16,30,100):
            w=A.f*gm.exp(-A.Z)*k
            try:g=init_g(A,w)
            except ArithmeticError:continue
            q=quadrature(mix(A,g,w)[1:]+[R(0)],A.r)
            if min(q.norm)>0: break
        else: raise ArithmeticError('no initial pivot')
    if w is None:w=R(0)
    if g is None:g=init_g(A,w)
    g=mp(g);w=mp(w)
    tol=R(10)**(-int(gm.get_context().precision*.15))
    for j in range(40):
        Y=mix(A,g,w)
        Q=quadrature(Y,A.r)
        L=quadrature(Y[1:]+[R(0)],A.r)
        u,v=A.U,A.V
        a=-linear(v,Q.P);b=linear(u,Q.P)
        c=-linear(v,L.P,1);d=linear(u,L.P,1)
        det=a*d-b*c
        du=(-d*Q.f+b*L.f)/det
        dw=(c*Q.f-a*L.f)/det
        if not (gm.is_finite(du) and gm.is_finite(dw)):raise ArithmeticError('nan')
        if j<10:
            for h in range(16):
                T=mix(A,g+du,w+dw)
                if min(quadrature(T,A.r).norm)>0 and min(quadrature(T[1:]+[R(0)],A.r).norm)>0:break
                du/=2;dw/=2
        g+=du;w+=dw
        if abs(du)<tol and abs(dw)<tol*abs(w):break
    else:raise ArithmeticError('unconverged')
    if min(Q.norm)<0 or g<=0 or w<=0:raise ArithmeticError('nonpositive')
    return SimpleNamespace(A=A,Q=Q,g=g,w=w,j=j)
def support(C):
    a,b=C.Q.a,C.Q.b
    t,G=la.eigh_tridiagonal(np.array(a,float),np.sqrt(np.array(b[1:],float)))
    if t[0]<=0:raise ArithmeticError('below zero')
    p=C.Q.p;p1=derivative(p)
    Y=[];B=[]
    for z in t:
        y=R(float(z))
        for _ in range(8):
            dy=peval(p,y)/peval(p1,y)
            y-=dy
            if abs(dy)<R(1e-49):break
        q,err=pdiv(p,y)
        w=linear(mix(C.A,C.g,C.w),pmul(q,q))/peval(q,y)**2
        Y.append(y);B.append(w)
    C.y=Y;C.b=B
    if min(B)<=0:raise ArithmeticError('negative mass')
    return C
def qpoly(A,base):
    # Multiply by a monic quadratic. Null on the vacuum and open endpoint.
    a,b,c=[linear(A.V,base,k) for k in range(3)]
    d,e,f=[linear(A.U,base,k) for k in range(3)]
    x=(b*f-c*e)/(a*e-d*b);y=(c*d-a*f)/(a*e-d*b)
    return [x,y,R(1)]
def checksign(C,s=None):
    A=C.A;Y=C.y;Q=C.Q
    if s is None:s=Y[0]
    p,_=pdiv(Q.p,Y[0]);f=pmul([-s,1],pmul(p,p))
    D=qpoly(A,f)
    T=pmul(f,D);O=transform(A.B,T)
    Z=expand(O,A.Z)
    ok=all(b<0 for b in Z[1:]) and peval(D,s)>0 and 2*s+D[1]>=0
    return SimpleNamespace(s=s,p=p,D=D,T=T,O=O,zz=Z,z=Z[0],v=linear(A.V,T),m=linear(A.M,T),ok=ok)
def result(C):
    A=C.A
    h=np.array(C.y,float)*2/float(A.x)
    b=np.array([v*gm.exp(z) for z,v in zip(C.y,C.b)],float)
    v=float(C.w*gm.exp(A.Z)/A.f)
    d=dict(c=float(A.c),n=len(A.h),H=float(A.H),r=A.r,x=float(A.x),g2=float(C.g),g=float(gm.sqrt(C.g)),
           D=h.tolist(),weight=b.tolist(),endpoint=v)
    f=checksign(C);d.update(ok=bool(f.ok),qextra=list(map(float,f.D)))
    return d
def one(c,h,x,r,H=None):
    A=moments(c,h,x,r,H)
    return support(extremal(A))
def scan(tag,n,r,X,H=None,verbose=False):
    c,h=get(tag,n)
    out=[]
    for x in X:
        try:
            q=one(c,h,x,r,H)
            t=result(q)
            if verbose:print('ok',r,x,t['ok'],np.round([t['g'],*t['D'][:3],t['endpoint']],7),q.j,flush=True)
            out.append(t)
        except (ValueError,ArithmeticError,OverflowError) as e:
            if verbose:print('bad',r,x,str(e),flush=True)
    return out
if __name__=='__main__':
    a=sys.argv
    scan(a[1],int(a[2]),int(a[3]),list(map(float,a[4].split(','))),verbose=True)

