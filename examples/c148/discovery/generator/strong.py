"""Higher precision in numerically sensitive alternating channels."""
from engine import *
strong=ct.CDLL(str(root/'core'/'highprecision.so'))
strong.moments3.restype=None
class Selective(Kernel):
    def __init__(self,c,N,L,assign,rule=0.):
        super().__init__(c,N,L,assign,True)
        self.rule=rule
        self.tally=[0,0]
    def subset(self,ids):
        return Selective(self.c,self.N,self.L,self.assign[ids],self.rule)
    def __call__(self,ext,h):
        ext=f64(ext);h=f64(h)
        a,b,j,d=ext[self.assign].T
        r=self.rule
        if r is None:hi=np.ones(len(a),bool)
        else:
            large=abs((a-b)*(j-d))
            hi=(large>r)
        F=np.empty((len(hi),len(h),self.L));df=np.empty_like(F)
        for k,fn in enumerate((lib.momentsdd,strong.moments3)):
            ids=np.flatnonzero(hi==k)
            if not len(ids):continue
            self.tally[k]+=len(ids)
            u=i32(self.assign[ids]);v=np.empty((len(ids),len(h),self.L));w=np.empty_like(v)
            fn(ct.c_double(self.c),self.L,self.N,len(ids),len(h),ptr(u),ptr(ext),ptr(h),ptr(v),ptr(w))
            F[ids]=v;df[ids]=w
        return F,df
def bolster(m,rule=.65,highref=False):
    m.ker=Selective(m.c,m.N,m.L,m.ker.assign,rule)
    if highref:m.ref=Selective(m.c,m.N,m.L,m.ref.assign,None)
    return m
def check_precision(m,u,N=54,bits=280,levels=(30,34,38,42,46),limits=(0.,.65,1.8),exact=None):
    if exact is None:exact=gmpkernel(m,u[:m.n],N,bits)
    F,sc=exact
    X,Y=m.amps(m.array(u))
    high=m.sums(X,Y,F)/sc
    out=[]
    for n in levels:
        for lim in limits:
            a,v=Natural.load(m.export(u),N=n)
            if lim!='dd':bolster(a,lim,highref=lim is None)
            tic=perf_counter()
            for _ in range(3):w=a.ev(v)
            elapsed=(perf_counter()-tic)/3
            err=abs(high-w)
            worst=np.argmax(err.max(axis=1))
            report=[float(err[:,:i].max()) for i in [12,16,20,22,24,28,m.L]]
            r=dict(N=n,limit=lim,err=report,word=key(m.words[worst]),ms=elapsed*1000)
            out.append(r)
            print(n,lim,r['word'],'%.1f'%r['ms'],' '.join('%3d'%np.clip(np.log10(q+1e-18),-17,90) for q in report),flush=True)
    return out
def bench():
    src={q['id']:q for q in loadset('calibration/growthB')+loadset('calibration/third_control')+loadset('search/joint')}
    for name in ['light211P0T0','light584g0A4B0','gap275g0A4B0','gap395g0A4B0','004_007R0F0T0']:
        m,u=Natural.load(src[name],K=15)
        print(name,m.c,u[:3],flush=True)
        a=check_precision(m,u,N=58,bits=304,levels=(32,36,40,44,48),limits=('dd',1.8,.65,0.,None))
        (root/'diagnostic'/('strong_'+name+'.json')).write_text(json.dumps(a))
if __name__=='__main__':bench()

