"""Independent cylinder form factors from the (3,-1) transfer.

The one-site step U_A contracts the incoming west and north legs, and U_B
does the same on the other sublattice. R reverses the order of the three
vertical legs and, in the invariant twisted sector, multiplies by g on
the horizontal leg. Each R U is symmetric. If X0 is a real right mode of
U_B U_A with eigenvalue e^2, take X1=U_A X0/e and normalize X0^t R X1 to
one. The left modes are R X1 and R X0. This permits evaluation of the
actual variation of the local tensors rather than a derivative of the
eigenbasis used in the two pair factorizations.
"""
from pathlib import Path
from time import perf_counter as clk
import argparse
import numpy as np
from blockfit import dot,views
from loop import Tensor,blocks,paired
from helix import Helix,channels
from vactune import factor


def variations(dAs,g):
    ij=blocks(paired(g))
    ext=[]
    for ix in ij:
        i,j=divmod(ix,len(g))
        ext.append((i,j))
    # dU_A[e s,w n]=dA[n,e,s,w], dU_B[e s,w n]=dA[w,n,e,s]
    out=[]
    for d in dAs:
        moments=[]
        for i,j in ext:
            a=d[j[None,:],i[:,None],j[:,None],i[None,:]]
            b=d[i[None,:],j[None,:],i[:,None],j[:,None]]
            moments.append([a.ravel(),b.ravel()])
        out.append(moments)
    return [[np.stack([v[p][t] for v in out]) for p in (0,1)] for t in (0,1)]


def state(H,v,w,g):
    # Compute X0 and X1 on (west, next north, subsequent two in reverse).
    b=H.turn(v,0)/np.sqrt(w)
    buf=[dot(H.expand[i],views(*H.spaces[i],x)) for i,x in enumerate((v,b))]
    U=[H.perm.apply(z) for z in buf]
    norm=0.
    for X,Y,u in zip(views(*H.perm.src,buf[0]),U[1],H.perm.src[0]):
        if H.twist: norm+=np.vdot(X*g[u//len(g)][:,None],Y)
        else: norm+=np.vdot(X,Y)
    if norm<=0: raise ValueError(f'negative scalar reflection norm {norm}')
    a=1/np.sqrt(norm*np.sqrt(w))
    for z in U:
        for x in z: x*=a
    return U


def matrix(H,z1,z2,g,ops):
    v=0.
    for t in (0,1):
        for j,(A,B,u,f) in enumerate(zip(z1[t],z2[t],H.perm.src[0],H.f)):
            D=A[:,f]@B.T
            if H.twist:
                D*=g[u//len(g)][:,None]
                D*=g[u%len(g)][None,:]
            v+=ops[t][j]@D.ravel()
    return v


def scalar(H,count,tol):
    k=count+2
    for attempt in range(4):
        w,V=H.spectrum(k,tol=tol,return_vectors=True,which='LR')
        ix=np.flatnonzero((abs(w.imag)<1.e-9*abs(w.real))&(w.real>0))
        if len(ix)>=count:
            a=ix[:count]
            return w[a].real,V[:,a].real
        k+=5
    raise ValueError('not enough real positive eigenvalues')


def compute(T,dAs,k=180,kq=252,m=.32,twist=False,even=6,odd=5,off=2,tol=1.e-11,check=False):
    P,Q=channels(T,k,kq,m)
    out=dict(k=len(P[1]),kq=len(Q[1]),err=P[2],errq=Q[2])
    ops=variations(dAs,T.g)
    nops=len(ops[0][0])
    rows=[]
    for it,(p,t,c) in enumerate([(1,False,even+1),(-1,False,odd),(1,True,odd)]):
        if not c or (t and not twist): continue
        H=Helix(T,P,Q,p,t)
        w,V=scalar(H,c,tol)
        zz=[state(H,v,y,T.g) for v,y in zip(V.T,w)]
        Z=np.full((c,c,nops),np.nan)
        for i in range(c):
            for j in range(i+1):
                if i!=j and not (i<off or it==0 and j==0): continue
                a=matrix(H,zz[i],zz[j],T.g,ops)
                Z[i,j]=Z[j,i]=a
                if check:
                    b=matrix(H,zz[j],zz[i],T.g,ops)
                    np.testing.assert_allclose(a,b,rtol=5.e-9,atol=2.e-11)
        del zz
        if it==0:
            vacuum=w[0]
            base=Z[0,0].copy()
            out.update(f=np.log(w[0])/2,df=.5*base)
        Z[np.diag_indices(c)]-=base
        O=-Z*10/(4*np.pi)
        out['O'+str(it)]=O
        out['calls'+str(it)]=H.calls
        rows.append((np.log(vacuum/w)*10/(4*np.pi),np.einsum('iik->ik',O)))
    out.update(G=np.concatenate([g for g,j in rows])[1:],J=np.vstack([j for g,j in rows])[1:],
               R=out['O0'][1:,0])
    return out


def verify():
    from helix import direct as helix_spin
    from model import W0,direct,bonds
    from tangent import extrap,add
    from impurity import source
    for W,tw in [(W0,True),(bonds(extrap()),False)]:
        T=Tensor.initial(W)
        p=direct(W)
        v=np.random.default_rng(42).standard_normal(6)
        dA,dz=source(p,v)
        z=compute(T,[dA,T.A],k=0,kq=0,even=3,odd=2,twist=tw,off=4,check=True)
        def levels(v):
            W=bonds(add(p,v))
            vv=[]
            for q,t,c in [(1,False,4),(-1,False,2)]+([(1,True,2)] if tw else []):
                w=helix_spin(W,q,t)
                w=w[(abs(w.imag)<1.e-9*abs(w.real))&(w.real>0)].real[:c]
                vv.extend(w)
            return np.r_[np.log(vv[0])/2,np.log(vv[0]/np.array(vv[1:]))*10/(4*np.pi)]
        h=2.e-6
        exact=levels(0.*v)
        cl=(levels(h*v)-levels(-h*v))/(2*h)
        np.testing.assert_allclose(np.r_[z['f']+T.lognorm,z['G']],exact,atol=5.e-12)
        j=np.r_[z['df'][0]+dz,z['J'][:,0]]
        print('UV' if tw else 'ordinary','derivative err',np.max(abs(j-cl)),flush=True)
        np.testing.assert_allclose(j,cl,atol=1.e-6)
        np.testing.assert_allclose(z['J'][:,1],0.,atol=5.e-12)
        np.testing.assert_allclose(z['df'][1],1.,atol=5.e-12)


def run(tag,points,k=180,kq=252,m=.32,twist=False,off=2,stem=None):
    from orbifold import input_at
    from ordinary import get
    from model import FZ_PAIRS
    a=get(tag)
    if twist and not np.array_equal(a['p'],FZ_PAIRS):
        from manifest import validate
        validate(tag,points)
    file=Path('runs')/((stem or (('blindJH_' if twist else 'JH_')+tag))+'.npz')
    out=[]
    tic=clk()
    for i in points:
        T,dAs=input_at(tag,i,True)
        v=compute(T,dAs,k=k,kq=kq,m=m,off=off,twist=twist)
        v.update(i=i,n=i,L=2**(i/2)*np.sqrt(10),wall=clk()-tic)
        out.append(v)
        np.savez(file,source=tag,**{j:np.stack([b[j] for b in out]) for j in v})
        print(tag,i,'t',round(v['wall'],2),'gaps',v['G'].round(6),flush=True)
    return out


def demo():
    v=run('gn28',[23],k=156,kq=216,off=7)[0]
    x=np.r_[0.,v['G'][:6]]
    for p in [0.,.1,.2,.3,.5,1.]:
        R=v['R']*factor(x[1:,None])**p
        C=(v['O0']@np.linalg.inv(R))*factor(x[:,None]-x[None,:])[:,:,None]**p
        g=C[1:,1:]
        e=g-g.transpose(2,1,0)
        print('p',p,'perm',np.sqrt(np.mean(e**2)),np.sqrt(np.mean(e[:4,:4,:4]**2)))
        print('C11 ',g[0,0],g[0,:,0])
        print('C22 ',g[1,1],g[1,:,1])


if __name__=='__main__':
    np.set_printoptions(precision=6,suppress=True,linewidth=150)
    verify()
    demo()
