"""Small internal-label surrogates for moving external labels.

For fixed c and external labels, each stripped Laguerre moment divided by
(16 exp(-pi))**h is rational in h. The possible finite poles are h_mn,
mn<=N, with polynomial part of degree at most the order of the moment.
Interpolate on a real interval in a rational Chebyshev basis with a
polynomial scale to balance the largest moments. Test shortened bases
by putting back the exact kernel and by an independent GMP calculation.
"""
from strong import *
import math
def poles(c,N):
    d=(c-1)/24
    b=np.sqrt(d)+1j*np.sqrt(1-d)
    return np.array([d-.25*(m*b+n*b.conjugate())**2 if n*m!=1 else 0.
        for n in range(1,N+1) for m in range(1,N//n+1)])
class Rational:
    def __init__(self,c,N,L,lo,hi,r=7.8,p=6,free=2,mult=1,dist=None):
        self.lo=lo;self.hi=hi;self.r=r;self.p=p
        d=math.ceil((L-1)/p)
        self.d=d
        # The added denominator has no real roots.
        aa=np.repeat(r*np.exp(1j*np.pi*(2*np.arange(p)+1)/p),d)
        z=poles(c,N)
        C=.5*(lo+hi);R=.5*(hi-lo)
        if dist is not None:z=z[abs((z-C)/R)<dist]
        roots=np.r_[np.repeat(z,mult),aa]
        n=len(roots)+free
        y=(roots-C)/R
        s=np.sqrt(y*y-1)
        bet=1./np.where(abs(y+s)>abs(y-s),y+s,y-s)
        assert np.all(abs(bet)<1.)
        phi=np.pi*(np.arange(n)+.5)
        l=np.zeros(n);h=np.full(n,np.pi)
        # arg product of disk factors plus the free nodes at infinity
        for _ in range(51):
            t=.5*(l+h)
            phase=n*t-2*(np.angle(1.-np.exp(1j*t[:,None])*bet)).sum(axis=1)
            mask=phase<phi
            l[mask]=t[mask];h[~mask]=t[~mask]
        x=(C+R*np.cos(t))[::-1].copy()
        self.x=x
        log=np.sum(np.log(abs(x[:,None]-roots)),axis=1)-np.sum(np.log(abs(x[:,None]-x)+np.eye(n)),axis=1)
        self.w=(-1.)**np.arange(n)*np.exp(log-log.max())
        self.base=self.factor(x)
        assert 0<np.min(abs(self.w))
    def factor(self,h):
        return (Q16**h)*(1.+(h/self.r)**self.p)**self.d
    def matrix(self,h,grad=False):
        h=np.array(h)
        delta=h[:,None]-self.x
        ix=np.argmin(abs(delta),axis=1)
        z=np.arange(len(h))
        u=delta[z,ix]
        delta[z,ix]=1.
        pole=self.w/delta
        pole[z,ix]=0.
        a=pole*u[:,None]
        a[z,ix]=self.w[ix]
        den=a.sum(axis=1)[:,None]
        b=a/den
        factors=self.factor(h)[:,None]/self.base
        if not grad:return b*factors
        da=pole*(1.-u[:,None]/delta)
        db=(da-b*da.sum(axis=1)[:,None])/den
        der=(np.log(Q16)+self.d*self.p*(h/self.r)**(self.p-1)/(self.r*(1.+(h/self.r)**self.p)))
        return b*factors,(db+der[:,None]*b)*factors
def probe(q,K=11,N=34,rule=2.,s=.43,r=7.8,n=360):
    m,u=Natural.load(q,K=K,N=N,dd=True)
    lo=max(.02,min(u[:m.e])*s)
    hi=max(26.4,max(u[:m.n])+.5)
    bolster(m,rule)
    t0=perf_counter()
    h=np.r_[u[:m.n],np.random.default_rng(85531).uniform(lo,hi,n)]
    F,dF=m.ker(u[:m.e],h)
    t1=perf_counter()
    scale=m.scale(u[:m.e])
    S={}
    P=np.sqrt(u[:m.e]-m.d)
    for i,j in it.combinations_with_replacement(range(m.e),2):
        v=scale01(m.c,P[i],P[j],np.sqrt(h-m.d))
        S[i,j]=S[j,i]=v
    sc=np.array([S[i,j]*S[k,l] for i,j,k,l in i32(m.recs)-1])
    bas=np.ones((len(m.recs),m.L))
    for j in range(len(m.words)):
        bas[m.fs[j]]=scale[j];bas[m.ft[j]]=scale[j]
    mult=sc[:,:,None]/bas[:,None,:]
    print(q['id'],'range %.3g-%.3g N%d K%d n%d direct %.3fs'%(lo,hi,N,K,len(h),t1-t0),
          'max %.2g %.2g'%(np.max(abs(F*mult)),np.max(abs(dF*mult))),flush=True)
    for deg,extra,dist in [(N,1,None),(N,2,1.3),(18,8,1.25),(14,10,1.15),(11,12,1.2),(9,9,1.2)]:
        M=Rational(m.c,deg,m.L,lo,hi,r=r,free=extra,dist=dist)
        B,D=M.matrix(h,True)
        tic=perf_counter()
        vals=m.ker(u[:m.e],M.x)[0];sec=perf_counter()-tic
        approx=B@vals;grad=D@vals
        e=abs((approx-F)*mult)
        E=abs((grad-dF)*mult)
        i,j,l=np.unravel_index(e.argmax(),e.shape)
        print('%3d %2d %.3fs'%(len(M.x),deg,sec),*['%.2g'%x for x in [e.max(),E.max(),e[:,:m.n].max(),e[:,:,:14].max()]],m.recs[i],round(h[j],4),l,flush=True)
def main():
    q={q['id']:q for base in ['search/new3','calibration/flight','search/adaptive'] for q in loadset(base)}
    for name in ['w022_039ZM0','w012_045ZM0','gap275g0A4B0C7','050_105R0F0T0D1','012_110R0F0T0D1']:
        probe(q[name],s=.51)
if __name__=='__main__':main()

