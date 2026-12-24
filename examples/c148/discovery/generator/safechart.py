"""Small external subcharts and controlled precision.

Use independent interpolation for the internal label and a selected list
of external variables. Fixed tensors also fit the same chart interface.
The precision of the meromorphic recurrence can be promoted independently
for the high-cancellation alternating channel. High-precision evaluation
on the actual labels remains the score of record.
"""
from chart import *
from mpkern import Precise
class SelectSeries:
    def __init__(self,x,width,degree,variables):
        self.var=np.array(variables,dtype=int)
        self.n=len(x)
        if not len(self.var):
            self.points=np.asarray([x]);self.mix=np.eye(1);return
        self.series=Series(x[self.var],width[self.var],degree)
        self.points=np.repeat(x[None,:],len(self.series.points),axis=0)
        self.points[:,self.var]=self.series.points
        self.mix=self.series.mix
    def at(self,x,der=False):
        if not len(self.var):
            return np.ones(1),np.zeros((self.n,1)) if der else None
        a,b=self.series.at(x[self.var],der)
        if not der:return a,None
        z=np.zeros((self.n,len(a)));z[self.var]=b
        return a,z
class SafeChart(Chart):
    def __init__(self,m,v,rad,variables=(),degree=3,rule=.18,high=None,mpN=50,bits=352,free=8,dist=1.38,
                 hi=None,lo=None,r=None,crad=0.,size=None,basis=None):
        t0=perf_counter()
        self.m=m
        assert m.dd and m.tail is None
        self.crad=crad
        self.ext=v[:m.e].copy()
        self.rad=rad=np.broadcast_to(rad,(m.e,)).copy()
        self.series=SelectSeries(np.r_[self.ext,m.c] if crad else self.ext,np.r_[rad,crad] if crad else rad,degree,
                                  list(variables)+([m.e] if crad else []))
        if lo is None:lo=max(m.d+.00015,.62*min(v[:m.n]))
        if hi is None:hi=m.H
        if r is None:r=np.clip(2.5+2.35*min(v[:m.e])+.14*max(v[:m.e]),3.,11.1)
        if size is None:size=m.N if high is None else max(m.N,mpN)
        self.basis=Rational(m.c,size,m.L,lo,hi,r=r,free=free,dist=dist) if basis is None else basis
        self.grid=np.r_[0.,self.basis.x]
        E=len(self.series.points)
        F=np.empty((E,len(m.recs),len(self.grid),m.L))
        R=np.empty((E,len(m.refx),m.L));ids=i32(m.recs)-1
        a,b,j,d=self.ext[ids].T
        if high is None:need=np.zeros(len(ids),bool)
        else:need=abs((a-b)*(j-d))>=high
        self.need=need
        for row,point in enumerate(self.series.points):
            ext=point[:m.e]
            c=point[-1] if crad else m.c
            if row==0 or c!=m.c:
                active=np.ones(len(ids),bool);ref=np.arange(len(m.refx))
            else:
                active=np.any(ext[ids]!=self.ext[ids],axis=1)
                ref=np.flatnonzero(np.any(ext[m.refx]!=self.ext[m.refx],axis=1))
                F[row]=F[0];R[row]=R[0]
            use=active&~need
            if use.any():
                ker=Selective(c,m.N,m.L,i32(ids[use]),rule)
                F[row,use]=ker(ext,self.grid)[0]
            use=active&need
            if use.any():
                ker=Precise(c,mpN,m.L,i32(ids[use]),bits)
                F[row,use]=ker(ext,self.grid)[0]
            if len(ref):
                refker=Selective(c,max(m.N,min(mpN,46)) if high is not None else m.N,m.L,
                                [(x,)*4 for x in range(len(ref))],None)
                f=refker(ext[m.refx[ref]].mean(axis=1),[0.])[0]
                R[row,ref]=np.hypot(1.,f[:,0])
        self.rs=R.shape[1:]
        self.rt=self.series.mix@R.reshape(E,-1)
        self.fs=(len(self.grid),len(m.recs),m.L)
        self.ft=self.series.mix@F.transpose(0,2,1,3).reshape(E,-1)
        self.sec=perf_counter()-t0
def precise_fit(m,v,K=3,N=55,bits=352,words=None):
    if words is None:words=[key(w) for w in m.words]
    p,u=Natural.load(m.export(v),K=m.K+K,N=N,only=words)
    p.ker=Precise(p.c,p.N,p.L,p.ker.assign,bits)
    p.ref=Selective(p.c,min(47,p.N),p.L,p.ref.assign,None)
    F,sc=fixedblocks(p,u)
    A,B=p.amps(p.array(u))
    size=abs(A[:,:,None]*F[p.fs]).sum(axis=1)+abs(B[:,:,None]*F[p.ft]).sum(axis=1)
    strength=np.max(size/sc,axis=1)
    rms=lambda t:float(np.mean(abs(t)**2)**.5)
    err=p.ev(u)
    stats={}
    for i,w in enumerate(p.words):
        ri=np.linalg.norm(err[i])/max(1e-14,np.linalg.norm(size[i]/sc[i]))
        stats[key(w)]=[rms(err[i,:m.L]),rms(err[i,m.L:]),float(strength[i]),float(ri)]
    return dict(stats=stats,fit=rms(err[:,:m.L]),extra=rms(err[:,m.L:]),nextK=p.K,nextN=N,bits=bits)
def check():
    from fourth import output
    for i in [0,1]:
        q=json.loads(next(open(output(i,'A'))))
        m,x=Natural.load(q,K=12,N=40)
        a=precise_fit(m,x,K=2,N=55)
        print(i,a['fit'],a['extra'],flush=True)
        for N,threshold in [(34,4.),(38,3.),(41,4.),(42,1.9),(42,0.)]:
            m,x=Natural.load(q,K=12,N=N)
            z=SafeChart(m,x,rad=.01,variables=[],high=threshold,mpN=49)
            t=z.ev(x)
            h=np.array([a['stats'][key(w)][0] for w in m.words])
            test=np.mean(abs(t)**2,axis=1)**.5
            w=np.argmax(abs(h-test))
            print(N,threshold,len(z.grid),z.need.sum(),round(z.sec,3),m.words[w],'%.4g %.4g'%(h[w],test[w]),'err %.3g'%abs(h-test).max(),flush=True)
if __name__=='__main__':check()
