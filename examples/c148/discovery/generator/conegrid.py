"""A relaxed matrix test at fixed external weights.

Keep one direction for each specified low field. For the unknown low
tensor replace u u^T by an arbitrary PSD matrix on the shared cyclic
coordinates. For h in the upper interval the full multiplicity matrix is
free and PSD. Only real crossing components are required, so real and
imaginary sectors decouple. This relaxation is necessary on the stated
grid, never sufficient for an associative algebra.

Search for a separating functional with a positive margin on the vacuum,
the low matrix and the other allowed high matrices. Every reported margin
is recomputed with eigvalsh after returning from the conic solver. Neither
the finite grid nor the finite descendant truncation is an exact bound on
the continuum problem.
"""
from model import *
from natural import Natural
from mpkern import Precise,Selective
from scipy import sparse
import scipy.linalg as la
import clarabel as cl
import sys
def points(gap,last=64.,n=721,cap=320.,logn=91):
    return np.r_[np.linspace(gap,last,n),np.geomspace(last,cap,logn)[1:]]
def sector_groups(labels,sign=None,ext=None):
    if sign is None:sign=[1]*max(max(t[:2]) for t in labels)
    groups={}
    for i,t in enumerate(labels):
        parity=sign[t[0]-1]*sign[t[1]-1]
        if ext:
            parity*=sign[t[2]-1]
            if parity<0:continue
            parity=1
        groups.setdefault((len(t),parity),[]).append(i)
    return list(map(np.array,groups.values()))
def svec(A):
    i,j=np.tril_indices(A.shape[-2])
    return A[...,i,j,:]*np.where(i==j,1.,np.sqrt(2.))[:,None]
def unpack(y,d):
    M=np.zeros((d,d))
    i,j=np.tril_indices(d)
    M[i,j]=M[j,i]=y/np.where(i==j,1.,np.sqrt(2.))
    return M
def gram_scale(A):
    diag=np.diagonal(A,axis1=-3,axis2=-2)
    s=np.sqrt(np.linalg.norm(diag,axis=-2))
    if np.min(s)<=0.:
        raise ValueError('invisible diagonal')
    return A/(s[...,None,:,None]*s[..., :,None,None]),s
class MatrixGrid:
    def __init__(self,c,ext,grid,K=8,N=38,sign=None,mp=0,rule=.32,backend=None):
        self.c=c
        self.ext=ext=f64(ext);self.grid=grid=f64(grid)
        assert np.all(np.diff(grid)>0)
        self.e=e=len(ext)
        self.K=K;self.N=N;self.mp=mp;self.rule=rule
        self.labels=sign
        words0=None if sign is None else [key(w) for w in words(e,e) if np.prod(np.array(sign)[np.array(w)-1])==1]
        self.m=m=Natural(c,e,e,e+1,K,N,True,True,only=words0,H=max(grid))
        self.low=[t for t in m.keys if t[2]<=e]
        self.high=[t for t in m.keys if t[2]>e]
        self.lowgroups=sector_groups(self.low,sign,True)
        self.groups=sector_groups(self.high,sign)
        self.mask=mask=m.mask[m.mask%2==0]//2
        self.iw,self.ord=np.divmod(mask,m.L)
        self.size=len(mask)
        self.words=np.array([key(w) for w in m.words])[self.iw]
        self.lowmat,self.highmat=self.maps()
        # The R=0 scaling factor for an internal h is positive and
        # independent of the external assignment.
        if mp:
            self.ker=(backend or Precise)(c,N,m.L,i32(m.recs)-1,bits=mp)
            self.ref=Precise(c,N,m.L,m.ref.assign,bits=mp)
        else:
            self.ker=Selective(c,N,m.L,i32(m.recs)-1,rule)
            self.ref=Selective(c,N,m.L,m.ref.assign,None)
        self.scale=np.hypot(1.,self.ref(ext[m.refx].mean(axis=-1),[0.])[0][:,0,:])[m.refsel]
        self.F=F=self.ker(ext,np.r_[0.,ext,grid])[0]
        self.B0,self.L,self.H=self.tables(F)
        self.unit,self.scale_hi=gram_scale(self.H)
        self.lowunit,self.scale_lo=gram_scale(self.L)
        self.unit0=self.B0/np.linalg.norm(self.B0)
    def maps(self):
        m,e=self.m,self.e
        a,b,c,d=m.word.T
        def terms(keys,idx):
            A=np.zeros((len(keys),e,e,len(idx)),complex)
            for i,t in enumerate(keys):
                x=np.zeros(m.nx);x[m.keys[t]]=1.
                A[i]=m.array(x)[:,:,idx]
            def sym(p,q,r,s):
                T=np.einsum('iwm,jwm->mijw',A[:,p,q],A[:,r,s]).real
                return .5*(T+T.transpose(0,2,1,3))
            return sym(a,b,c,d),sym(d,a,b,c)
        return terms(self.low,list(range(1,e+1))),terms(self.high,[e+1])
    def channels(self,F):
        m=self.m;k=self.iw;j=self.ord
        s=F[m.fs[k],:,j]/self.scale[k,j,None]
        t=F[m.ft[k],:,j]*(m.sg[j]/self.scale[k,j])[:,None]
        return s.T,t.T
    def highblk(self,s,t):
        k=self.iw
        x,y=self.highmat
        return s[:,None,None,:]*x[...,k]-t[:,None,None,:]*y[...,k]
    def tables(self,F):
        k=self.iw;m=self.m;j=self.ord
        s,t=self.channels(F)
        a,b,c,d=m.word[k].T
        vacuum=(a==b)*(c==d)*s[0]-(d==a)*(b==c)*t[0]
        x,y=self.lowmat
        end=1+self.e
        low=(x[...,k]*s[1:end,None,None,:]-y[...,k]*t[1:end,None,None,:]).sum(axis=0)
        return vacuum,low,self.highblk(s[end:],t[end:])
    def check(self,seed=801244):
        m,e=self.m,self.e
        rng=np.random.default_rng(seed)
        z=rng.normal(size=len(self.low))
        v=rng.normal(size=len(self.high))
        x=np.zeros(m.nx);x[:e]=self.ext
        x[[m.keys[t] for t in self.low]]=z
        x[[m.keys[t] for t in self.high]]=v
        for j in [0,1,7]:
            x[e]=self.grid[j]
            U=m.array(x);A,B=m.amps(U)
            R=m.sums(A,B,self.F[:,[*range(1+e),j+1+e]])/self.scale
            b=self.B0+np.einsum('ijr,i,j->r',self.L,z,z)+np.einsum('ijr,i,j->r',self.H[j],v,v)
            err=la.norm(b-R.real.ravel()[self.mask])/la.norm(b)
            assert err<1e-12,err
        return err
    def sectors(self,Y,cap=None):
        for r in self.groups:
            yield Y[:,r[:,None],r]
    def scales(self,source='unknown',x=None,power=.3):
        if source=='unknown':
            b=self.B0
            L=[(r,self.lowunit[r[:,None],r]) for r in self.lowgroups]
            self._basis=None
            if getattr(self,'projection',None) is not None:
                # A physical column x=V t restricts the allowed low tensor.
                # QR gives an orthonormal image after the diagonal congruence.
                V=np.asarray(self.projection,float)
                assert self.labels is None and V.shape[0]==len(self.low)
                Q,R=la.qr(self.scale_lo[:,None]*V,mode='economic')
                if np.min(abs(R.diagonal()))<1e-14:raise ValueError('singular low subspace')
                self._basis=Q
                L=[(np.arange(Q.shape[1]),np.einsum('ia,ijr,jb->abr',Q,self.lowunit,Q))]
        else:
            assert x is not None
            b=self.B0+np.einsum('ijr,i,j->r',self.L,x,x)
            L=[]
        bnorm=np.linalg.norm(b)
        self.b,self.norm=b/bnorm,bnorm
        self.LS=L
        self.transform=np.eye(self.size)
        if not power:return
        # Balance directions with small response on the measured cone.
        stride=max(1,len(self.grid)//130)
        rows=[self.b[None,:]]+[svec(a) for i,a in L]
        U=self.unit[::stride]
        rows.extend(svec(M).reshape(-1,self.size) for M in self.sectors(U))
        A=np.vstack(rows)
        _,s,V=la.svd(A,full_matrices=False)
        self.rot_scale=s
        self.transform=(V.T*np.maximum(s/s[0],1.e-6)**(-power))@V
    def propose(self,ids,tol=2.e-10,verbose=False,side=None,packed=None):
        n=self.size;T=self.transform
        rhs=[np.r_[1.,np.zeros(n)]]
        eq=[np.zeros((n+1,n+1))]
        eq[0][1:,:n]=-np.eye(n)
        cones=[cl.SecondOrderConeT(n+1)]
        rhs.append([0.]);eq.append(np.r_[-self.b@T,1.][None,:]);cones.append(cl.NonnegativeConeT(1))
        def add(F,d):
            M=F.reshape(-1,n)
            J,I=np.tril_indices(d)
            count=len(M)//len(I)
            tr=np.tile((J==I).astype(float),count)
            eq.append(np.column_stack([-M@T,tr]));rhs.append(np.zeros(len(M)))
            if d==1:cones.append(cl.NonnegativeConeT(count))
            else:cones.extend([cl.PSDTriangleConeT(d) for _ in range(count)])
        for ix,L in self.LS:add(svec(L),L.shape[-2])
        if packed is None:
            for M in self.sectors(self.unit[ids]):add(svec(M),M.shape[-2])
        else:
            for g in self.groups:add(packed(g),len(g))
        A=sparse.csc_matrix(np.vstack(eq))
        b=np.concatenate(rhs)
        P=sparse.csc_matrix((n+1,n+1))
        c=np.r_[np.zeros(n),-1.]
        if side is not None:P,c,A,b,cones=side.augment(self,A,b,cones)
        opt=cl.DefaultSettings();opt.max_threads=1
        opt.verbose=verbose;opt.max_iter=147
        opt.tol_gap_abs=tol;opt.tol_gap_rel=tol;opt.tol_feas=tol
        sol=cl.DefaultSolver(P,c,A,b,cones,opt).solve()
        y=np.array(sol.x)
        self.sol=sol
        if side is not None:side.multiplier(y[n])
        return T@y[:n],y[-1],float(sol.solve_time),str(sol.status)
    def reconstruct(self,ids):
        z=np.array(self.sol.z)
        m=self.size+1
        if z[m]<=1e-15:return
        ratio=self.norm/z[m]
        z=z[m+1:]*ratio
        low=np.zeros(self.L.shape[:2]);hi=np.zeros((len(ids),len(self.high),len(self.high)))
        i=0
        for idx,F in self.LS:
            d=len(idx);nn=d*(d+1)//2
            low[idx[:,None],idx]=unpack(z[i:i+nn],d);i+=nn
        for idx in self.groups:
            d=len(idx);nn=d*(d+1)//2
            for j in range(len(ids)):
                hi[j,idx[:,None],idx]=unpack(z[i:i+nn],d);i+=nn
        assert i==len(z)
        Q=getattr(self,'_basis',None)
        if Q is not None and self.LS:
            low=Q@low[:Q.shape[1],:Q.shape[1]]@Q.T
        low/=self.scale_lo[:,None]*self.scale_lo[None,:]
        s=self.scale_hi[ids]
        hi/=s[:,None,:]*s[:,:,None]
        r=self.b*self.norm+np.einsum('ij,ijr->r',low,self.L)+np.einsum('nij,nijr->r',hi,self.H[ids])
        self.primal=low,hi
        return np.linalg.norm(r)
    def evaluate(self,y,tables=None):
        v=self.b@y
        lo=[np.linalg.eigvalsh(L@y)[0] for _,L in self.LS]
        Z=(self.unit if tables is None else tables)@y
        hi=np.array([np.linalg.eigvalsh(z)[:,0] for z in self.sectors(Z)])
        return float(v),float(min(lo,default=np.inf)),hi
    def sweep(self,source='unknown',x=None,power=.32,rounds=15,batch=10,tol=1.e-9,verbose=False,target=None):
        self.scales(source,x,power)
        ids=np.unique(np.r_[0,np.linspace(1,len(self.grid)-1,28).astype(int)])
        track=[]
        best=-np.inf
        for j in range(rounds):
            self.ids=ids.copy()
            y,t,sec,status=self.propose(ids,tol)
            v,lo,e=self.evaluate(y)
            margin=min(v,lo,e.min())
            shift=self.reconstruct(ids)
            itm=dict(round=j,n=len(ids),status=status,t=float(t),vac=v,lo=lo if self.LS else None,hi=float(e.min()),
                     margin=float(margin),primal=shift,worst=float(self.grid[np.argmin(e.min(axis=0))]),sec=sec)
            track.append(itm)
            if verbose:print(j,len(ids),status,'%.2fs %.4g vs %.4g at %.4f rms %.3g'%(sec,t,margin,itm['worst'],shift or 0.),flush=True)
            if margin>best:
                best=margin;func=y.copy();bestj=j
            if (t<tol and shift is not None and shift<tol*50) or (target is not None and margin>target):break
            more=[]
            for a in e:
                mins=np.flatnonzero((a<=np.r_[np.inf,a[:-1]])&(a<=np.r_[a[1:],np.inf]))
                more.extend((float(a[i]),int(i)) for i in mins if i not in ids and a[i]<t-max(.00001*t,tol))
            if not more:break
            more.sort()
            ids=np.unique(np.r_[ids,[i for a,i in more[:batch]]])
        return dict(c=self.c,ext=self.ext.tolist(),K=self.K,N=self.N,bits=self.mp,n=len(self.grid),
                 gap=float(self.grid[0]),cap=float(self.grid[-1]),power=power,source=source,
                 margin=float(best),round=bestj,dual=func.tolist(),steps=track)
def pilot(K=7,N=36,n=540,mp=0):
    K,N,n,mp=map(int,[K,N,n,mp])
    for c,h,x in [(8/7,[3.,4.],5.),(8/7,[4.,8.],10.),(1.135,[1.89351,3.01472],4.67757),(8/7,[1.2,3.],3.2)]:
        for delta in [0,.38]:
            t0=perf_counter()
            M=MatrixGrid(c,h,points(x+delta,n=n),K=K,N=N,mp=mp)
            print('input',c,h,x+delta,M.check(),M.size,'%.2fs'%(perf_counter()-t0),flush=True)
            r=M.sweep(verbose=True)
            print('margin %.4g primal %s %.2fs'%(r['margin'],r['steps'][-1]['primal'],perf_counter()-t0),flush=True)
if __name__=='__main__':pilot(*sys.argv[1:])
