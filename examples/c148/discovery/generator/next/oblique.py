"""Directional MPFR charge derivative with all five light labels free.

Changing the numerical coordinate frame does not change the profiled
charge tangent. Evaluate the small direction directly to avoid magnifying
cancellation of separately approximated derivatives. On each external
axis use the usual partials. The c direction is taken at fixed
h_i - velocity_i*(c-c0), using centered samples. Convert back to the
physical c column before any fit. Also repeat with e=3,4 in the *same*
table. These charts are intended only at the reference charge.
"""
from fifth import *
from c4diff import summarize
from ablation import Table,rotation,Coupled
from matched_profile import fitted
from jetbank import loc,make_basis
from fastvalue import values
from functools import lru_cache
@lru_cache(maxsize=1)
def high_curve():
    # An approximate origin for the h coordinates, not fixed h values.
    # No c fit uses these coefficients as a prior.
    from mass4 import mass_input
    labels=[mass_input(v)['v'][:5] for v in (1.148,1.1481,1.1482,1.1483,1.1484,1.1485)]
    return np.polynomial.polynomial.polyfit(np.arange(6)-1,np.array(labels),5)[1:]
def speed(c):
    if c=='orb':return np.zeros(5)
    if c==1.1481:return high_curve()[0]*1.e4
    assert c==1.15
    return np.array([-9.45065,-6.58153,-16.74526,-29.05793,-23.59157])
def path(c,x):
    if c!=1.1481:return speed(c)*x,speed(c)
    p=high_curve()
    u=x*1.e4
    j=np.arange(1,len(p)+1)
    return (u**j)@p,((1.e4*j)*u**(j-1))@p
def tower(c,e):return file5(c) if e==5 else file4(c)
def dfile(c,j,a=7.5e-6,spec=spec5):
    return tables/('dir%d_'%spec[0]+sub(c)+'_k%d_a%d'%(spec[1],round(a*1.e10)))/('d%+d.npz'%j)
def make_dir(c,js=(1,-1,2,-2),a=7.5e-6,spec=spec5):
    e,K,N,bits,H,deg=spec
    r=baseline(tower(c,e));cc=r['c']
    h0=np.array(r['v'][:e])
    m=Natural(cc,e,e,e+1,K,N,True,True,H=H)
    hs=np.r_[0.,make_basis(cc,N,K,H).x]
    t=perf_counter()
    for j in js:
        file=dfile(c,j,a,spec)
        if file.exists():continue
        file.parent.mkdir(exist_ok=True,parents=True)
        w=j*a
        h=h0+path(c,w)[0][:e]
        F=values(cc+w,N,m.L,i32(m.recs)-1,bits,h,hs)
        tmp=file.with_suffix('.tmp.npz')
        np.savez(tmp,c=cc+w,ext=h,u=np.r_[h0,cc],velocity=speed(c),hs=hs,F=F,spec=spec)
        tmp.replace(file)
        print(c,j,a,'offset_c',cc+w,'seconds',round(perf_counter()-t,1),flush=True)
class Tilt(Table):
    def __init__(self,c,e,degree=4,a=7.5e-6,spec=spec5):
        emax,K,N,bits,H,deg=spec
        self.spec=(e,K,N,bits,H)
        bank=Balanced(tower(c,emax),*spec)
        self.case='tilt5_'+sub(c)
        self.u=np.r_[bank.ext[:e],bank.c]
        self.m=m=Natural(bank.c,e,e,e+1,K,N,True,True,H=H)
        b=bank.restrict(m)
        self.hs=bank.grid
        self.basis=bank.basis
        self.step=np.r_[np.repeat(bank.step,e),a]
        self.coef=bank.coeff[:,b.ids]
        self.off=bank.offset
        iref=np.asarray([list(map(tuple,bank.full.refx)).index(tuple(t)) for t in m.refx])
        self.ref=bank.ref[iref]
        assert degree in (2,4,6)
        self.degree=degree
        self.chosen=c
        self.vel=speed(c)[:e]
        dim=e+1
        self.ix=np.vstack([np.zeros((1,dim),int),np.eye(dim,dtype=int)[:e],
                           np.arange(1,degree+1)[:,None]*np.eye(dim,dtype=int)[-1]])
        self.points=self.ix.copy()
        self.points[-degree:,-1]=[1,-1,2,-2,3,-3][:degree]
        self.coords=self.u+self.points*self.step
        for l in range(1,degree+1):
            self.coords[-l,:e]+=path(c,self.points[-l,-1]*a)[0][:e]
        self.inv=np.linalg.inv(rotation(self.points[:,None,:],self.ix))
        self.dex=np.maximum(0,self.ix[:,None,:]-np.eye(dim,dtype=int))
        F=np.empty((len(self.ix),len(self.hs),len(m.recs),m.L))
        F[:e+1]=b.data.reshape(e+1,len(self.hs),len(m.recs),m.L)
        F[1:e+1]+=F[0]
        for j in range(e+1,len(self.ix)):
            with np.load(dfile(c,self.points[j,-1],a,spec)) as z:
                assert np.array_equal(self.hs,z['hs'])
                assert np.max(abs(np.r_[z['ext'][:e],z['c']]-self.coords[j]))<1.e-14
                G=z['F'][b.ids].transpose(1,0,2).copy()
                G[1:]*=np.exp(self.logw(self.hs[1:]))[:,:,None]
                F[j]=G
        self.data=self.transform(F)
    def mon(self,p):
        x=p-self.u
        s,v=path(self.chosen,x[-1])
        x[:len(self.vel)]-=s[:len(self.vel)]
        y=x/self.step
        V=rotation(y,self.ix)
        D=(rotation(y,self.dex)*self.ix/self.step).T
        D[-1]-=v[:len(self.vel)]@D[:-1]
        return V,D
def run(c,es=(3,4,5),ns=(10,),ks=(24,28,32),output='direction',degree=4,nh=152,
        eps=(1.e-9,1.e-10,1.e-11,1.e-12),big=0):
    for e in es:
        T=Tilt(c,e,degree,spec=big5 if big else spec5)
        for n in ns:
            for K in ks:
                if e<5:
                    q0=ladder_row(c,n,min(K,32),'3' if e==3 else 'full',1e-11)
                else:q0=read5(c,n,min(K,32),ep=1e-11)
                A=Coupled(T,n,K,'rev',cut=q0['cut'],nh=nh,seeddata=q0,amp=0,jitter=0,upper=0)
                A.box=np.r_[np.repeat(1.e-6,e),T.step[-1]]
                x=fitted(A,q0);x[-1]=T.u[-1]
                for ep in eps:
                    x,q=A.solve(ep,x,hold=[A.m.nx],steps=55,window=1.5)
                    z=summarize(A,x)
                    q.update(nh=nh,derivative=z,center=c,tilt=T.vel.tolist(),delta=T.step[-1])
                    print(c,degree,e,n,K,ep,'cost%.6g prof%.5g frac%.3g naive%.5g slope%.4g bound%d'%(
                        q['cost'],q['profile'],q['fraction'],z['naive_dc'],z['score_gradient'],sum(np.abs(q['active']))),
                        np.round(z['slope'][:5],5),flush=True)
                    saverec(output,q)
if __name__=='__main__':
    a=sys.argv
    for c in map(parse,a[2].split(',')):
        if a[1]=='generate':make_dir(c,*[t(s) for t,s in zip([ints,float,lambda z:globals()[z]],a[3:])])
        if a[1]=='run':run(c,*[t(s) for t,s in zip([ints,ints,ints,str,int,int,floats,int],a[3:])])
