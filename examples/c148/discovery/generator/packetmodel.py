"""Matrix implementation of [L_a(f), J L_b(Jg) J] on analytic packets.

Only columns originating in the first e sectors are needed for weak tests,
including their adjoints. Computation retains all intermediate species and
the vacuum. Rows and columns need not share the same cutoff.
"""
from model import *
from operators import Momentum
from numpy import pi
import gc
def sector(m,v):
    """C[i-1,a-1,j] on external j<=e and generator a<=k, with i all nonvacuum."""
    return m.array(v)[:m.k,:,1:].transpose(2,0,1)
def asword(w,k):
    return min(r for r in orbit(tuple(w)) if max(r[1],r[3])<=k)
def ordered(w,k):
    # use a cyclic rotation only so no packet reversal is necessary
    w=tuple(w)
    return w if max(w[1],w[3])<=k else w[1:]+w[:1]
HELD=[((-.34,.19,.53,-.05),(1.13,.91,1.04,.87)),((.21,-.37,.11,.73),(.96,1.08,.88,1.21))]
TRAIN=[((-.13,.19,-.32,.66),(.86,1.01,1.18,.86)),((.33,-.74,.22,-.58),(1.06,1.19,.83,.94)),
       ((.24,.52,-.72,.80),(1.12,.97,1.16,1.04)),((-.55,.11,-.03,.22),(1.31,1.15,.84,.91))]
class PacketModel:
    def __init__(self,m,v,mesh=None,**kw):
        self.m=m
        self.mesh=mesh or Momentum(m.c,**kw)
        self.h=h=v[:m.n].copy()
        if min(h)<m.d:raise ValueError('only real principal labels')
        self.p=p=np.sqrt(h-m.d)
        self.D=np.array([self.mesh.D(r) for r in p])
        self.C=sector(m,v)
        self.rh=np.exp(pi*self.mesh.Q*self.mesh.p)
        self.T={};self.calls=0
    def coeff(self,i,a,j):
        # zero-based indices for nonidentity sectors
        if not (i,a,j) in self.T:
            self.T[i,a,j]=self.mesh.coeff(self.p[a],self.p[j],self.p[i]);self.calls+=1
        return self.T[i,a,j]
    def J(self,i,X):
        return self.D[i].conj()*X[...,::-1].conj()
    def S(self,i,X):
        return self.J(i,X)/self.rh
    def fields(self,packets):
        g=self.mesh.gauss
        return np.array([[g(a,b) for a,b in zip(z,t)] for z,t in packets])
    def lr(self,i,a,j,f,g,right=False):
        if right:f,g=self.J(a,f),self.J(j,g)
        if i==-1:
            val=np.sum(self.S(a,f).conj()*g,axis=-1) if j==a else np.zeros(len(f),complex)
            return val.conj() if right else val
        if j==-1:
            val=f if i==a else np.zeros_like(f)
            return self.J(i,val) if right else val
        x=self.mesh
        p=np.pad(f,((0,0),(x.m,x.m)))[:,x.j+x.m]
        y=np.einsum('ij,tj,tij->ti',self.coeff(i,a,j),g,p)*np.sqrt(x.dp)
        return self.J(i,y) if right else y
    def terms(self,W,packets,purge=True,save=False):
        """For each word i,a,j,b compute matrix elements with bra S_i f0.
        Return two channel tensors, *before* multiplying by two common C's."""
        W=np.array([ordered(w,self.m.k) for w in W])-1
        assert np.all(W[:,[1,3]]<self.m.k)
        f,u,g,v=self.fields(packets).transpose(1,0,2)
        n=self.m.n
        s=np.zeros((len(W),n+1,len(f)),complex);t=np.zeros_like(s)
        req=set()
        for i,a,j,b in W:
            req.update([(a,i),(a,j),(b,i),(b,j)])
        for r in range(-1,n):
            out={}
            for a,j in req:
                if r==-1 and a!=j:continue
                if r>=0 and not save and not self.C[r,a,j]:continue
                # Four packet columns from each distinct generator block.
                # L(u)^* S f, L(v_right)^* S f, L(u) g, R(v) g.
                X=np.concatenate([self.S(a,u),self.S(a,self.J(a,v)),u,self.J(a,v)])
                Y=np.concatenate([self.S(j,f),self.J(j,self.S(j,f)),g,self.J(j,g)])
                L,R,l,rr=np.split(self.lr(r,a,j,X,Y),4)
                if r<0:R,rr=R.conj()[:,None],rr.conj()[:,None];L,l=L[:,None],l[:,None]
                else:R,rr=self.J(r,R),self.J(r,rr)
                out[a,j]=(L,R,l,rr)
            for k,(i,a,j,b) in enumerate(W):
                if (a,i) in out and (b,j) in out:
                    s[k,r+1]=np.sum(out[a,i][0].conj()*out[b,j][3],axis=1)
                if (b,i) in out and (a,j) in out:
                    t[k,r+1]=np.sum(out[b,i][1].conj()*out[a,j][2],axis=1)
            if purge:self.T.clear()
        return W+1,s,t
    def weighted(self,W,s,t,C=None):
        # < L_a^* S f, R_b g > coefficients C_iam C_jbm
        # and < R_b^* S f, L_a g > coefficients C_bim C_ajm.
        C=self.C if C is None else C
        i,a,j,b=(W-1).T
        x=C[:,a,i].conj()*C[:,b,j].conj()
        y=C[:,b,i]*C[:,a,j]
        S=s.copy();T=t.copy()
        S[:,1:]*=x.T[:,:,None]
        T[:,1:]*=y.T[:,:,None]
        return S,T
    def left(self,a,f,nin=None,nout=None):
        m=self.m;z=self.mesh
        nin=m.e if nin is None else nin
        nout=m.n if nout is None else nout
        assert nin<=m.e and nout<=m.n
        n=z.n
        A=np.zeros((1+n*nout,1+n*nin),complex)
        if a<nout:A[1+a*n:1+(a+1)*n,0]=f
        if a<nin:A[0,1+a*n:1+(a+1)*n]=self.S(a,f).conj()
        f1=np.sqrt(z.dp)*np.pad(f,z.m)[z.j+z.m]
        for i,j in it.product(range(nout),range(nin)):
            val=self.C[i,a,j]
            if val:A[1+i*n:1+(i+1)*n,1+j*n:1+(j+1)*n]=val*f1*self.coeff(i,a,j)
        return A
    def modular(self,r):
        j=np.r_[0,1+np.arange(r*self.mesh.n).reshape(r,-1)[:,::-1].ravel()]
        mult=np.r_[1,self.D[:r].conj().ravel()]
        return j,mult
    def Jop(self,L):
        x,u=self.modular((L.shape[0]-1)//self.mesh.n)
        y,v=self.modular((L.shape[1]-1)//self.mesh.n)
        return u[:,None]*L[np.ix_(x,y)].conj()*v.conj()
    def right(self,a,f,**kw):return self.Jop(self.left(a,self.J(a,f),**kw))
    def embed(self,i,f,e):
        y=np.zeros(1+e*self.mesh.n,complex)
        y[1+i*self.mesh.n:1+(i+1)*self.mesh.n]=f
        return y
def score(S,T):
    x=S.sum(axis=1);y=T.sum(axis=1)
    w=np.sum(abs(S)+abs(T),axis=1)
    return abs(x-y),w,abs(x-y)/np.maximum(1e-14,w)
def tests():
    from channels import channel
    rng=np.random.default_rng(1332)
    m=Model(8/7,2,3,4,5,20,True)
    y=rng.normal(size=m.nx);y[:4]=[.44,.87,1.39,2.48]
    v=m.unpack(y)
    W0=[(1,1,1,1),(1,1,2,2),(1,2,1,2),(3,1,3,2),(1,2,3,1)]
    for box,dxq in [(5,.10),(8,.085),(11,.065)]:
        st=perf_counter();u=PacketModel(m,v,box=box,pmax=2.36,dxq=dxq)
        W,s,t=u.terms(W0,TRAIN[:1],purge=box!=5,save=True)
        S,T=u.weighted(W,s,t)
        A=m.array(v)
        for ii,(i,a,j,b) in enumerate(W-1):
            assert np.max(abs(S[ii,:,0]-s[ii,:,0]*A[i,a]*A[j,b]))<1e-11
            assert np.max(abs(T[ii,:,0]-t[ii,:,0]*A[b,i]*A[a,j]))<1e-11
        if box==5:
            f,uu,g,vv=u.fields(TRAIN[:1])[0]
            for ii,(i,a,j,b) in enumerate(W-1):
                vec=u.embed(j,g,m.e)
                bra=u.embed(i,u.S(i,f),m.e)
                # Compare independent full matrix multiplications, including the unit.
                ab=u.Jop(u.left(b,u.S(b,u.J(b,vv))))@bra
                aa=u.left(a,u.S(a,uu))@bra
                x=np.vdot(aa,u.right(b,vv)@vec)
                z=np.vdot(ab,u.left(a,uu)@vec)
                assert abs(x-S[ii,:,0].sum())<1.e-10 and abs(z-T[ii,:,0].sum())<1.e-10
        print('time',perf_counter()-st,'n',u.mesh.n)
        if box==5:r=S,T
        print('box',box,'first coarse change abs',max(np.max(abs(S-r[0])),np.max(abs(T-r[1]))),'sample',S[-1,:,0],flush=True)
    for k,j in [(0,0),(1,0),(3,2),(4,1)]:
        for alt in (False,True):
            nu=u.p[W[k]-1]
            w=channel(nu,u.p[j-1] if j else None,*TRAIN[0],m.c,t_channel=alt,dx=.009,stride=5,extent=34)
            v1=(t if alt else s)[k,j,0]
            print('direct',k,j,'t' if alt else 's',w,v1,'abs',abs(w-v1),'rel',abs(w-v1)/max(1e-15,abs(w)),flush=True)
if __name__=='__main__':tests()
