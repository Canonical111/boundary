"""Independent positive annulus completion by nonnegative least squares.

The first n open levels enter as unit multiplicities. Remaining open states
have unrestricted positive weights above H. Closed scalars have unrestricted
positive weights, either at points or integrated over bands of full width w.
No entropy, prior, asymptotic trace or crossing coefficient is passed in.
"""
from bulk import *
from scipy.special import roots_legendre
def lag(z,D):
    z=np.array(z)
    f=np.empty((D+1,len(z)))
    f[0]=np.exp(-z);f[1]=(.5-2*z)*f[0]
    for j in range(1,D):
        f[j+1]=((2*j+.5-2*z)*f[j]-(j-.5)*f[j-1])/(j+1)
    return f
class Matrix:
    def __init__(self,c,h,H,D=55,a=3.,step=.003,G=0.,w=0.,stop=False,degree=10,opl=13.,floor=1.e-6):
        self.c=c;self.h=np.asarray(h);self.H=H;self.D=D;self.a=a;self.x=x=4*np.pi**2/a
        self.step=step;self.G=G;self.w=w;self.stop=bool(stop)
        d=(c-1)/24
        def op(t):return lag(a*(np.asarray(t)-d),D)
        def cl(delta):return lag(x*(.5*np.asarray(delta)-d),D)*((-1.)**(np.arange(D+1)+1)*np.sqrt(2*np.pi/a))[:,None]
        self.target=target=-(op([0,1])@np.array([1.,-1.])+op(h).sum(axis=1))
        self.vac=v=cl([0,2])@np.array([1.,-1.])
        self.oh=oh=np.arange(H,(2.3*D+12)/a,step*opl) if not stop else np.empty(0)
        self.ds=ds=np.r_[np.arange(max(floor,G),min(.5,(4.6*D+24)/x),step),
                           np.arange(max(.5,G),(4.6*D+24)/x,step*5)]
        if w>0:
            t,weight=roots_legendre(degree)
            closed=sum(z*cl(ds+w*(1+s)/2) for z,s in zip(weight/2,t))
        else:closed=cl(ds)
        self.A=np.column_stack([v,op(oh),closed])
        self.scale=np.maximum(la_norm(self.A,axis=0),1e-100)
    def fit(self,g=None,normalize=False,maxiter=3000):
        target=self.target.copy();A=self.A
        start=int(g is not None)
        if g is not None:target-=g*g*self.vac
        scale=self.scale[start:] if normalize else 1.
        B=A[:,start:]/scale
        try:q,err=opt.nnls(B,target,maxiter=maxiter)
        except RuntimeError:
            if not normalize:return self.fit(g,True,maxiter)
            # If highly correlated neighboring columns keep exchanging
            # active status, solve on a subset then refine the active region.
            # No negative weights are introduced. A nonzero residual alone
            # is never used as a certificate.
            q,err=subset_nnls(B,target,maxiter)
        p=q/scale
        if g is not None:p=np.r_[g*g,p]
        self.p=p
        rel=la_norm(A@p-self.target)/la_norm(self.target)
        oh=self.oh;ds=self.ds
        return dict(c=self.c,n=len(self.h),H=self.H,order=self.D,a=self.a,x=self.x,step=self.step,
            gap=self.G,width=self.w,stop=self.stop,normalized=bool(normalize),error=rel,g=p[0]**.5,
            open=np.column_stack((oh,p[1:1+len(oh)]))[p[1:1+len(oh)]>0].tolist(),
            closed=np.column_stack((ds,p[1+len(oh):]))[p[1+len(oh):]>0].tolist())
la_norm=np.linalg.norm
def subset_nnls(A,b,it):
    ids=np.unique(np.r_[0,1,np.arange(2,A.shape[1],5)])
    full=np.zeros(A.shape[1]);err=la_norm(b)
    for skip in [4,2,1]:
        try:z,e=opt.nnls(A[:,ids],b,maxiter=it)
        except RuntimeError:
            if full.any():break
            ids=ids[::2];continue
        if e<=err:
            err=e;full[:]=0;full[ids]=z
        active=ids[z>0]
        ids=np.unique((active[:,None]+np.arange(-skip,skip+1)[None,:]).ravel())
        ids=ids[(ids>=0)&(ids<A.shape[1])]
    if not full.any():raise RuntimeError('No NNLS subproblem solved')
    return full,err
def fit(c,h,H,D=55,a=3.,step=.003,G=0.,w=0.,stop=False,g=None,normalize=False,**kw):
    return Matrix(c,h,H,D,a,step,G,w,stop,**kw).fit(g,normalize)
def trace(c,h,P,x):
    """Residuals at temperatures absent from the minimization, including the
    fitted open remainder. x is the coefficient of full bulk dimension / 2.
    """
    x=np.asarray(x);a=4*np.pi**2/x;d=(c-1)/24
    u=1-np.exp(-a)+np.exp(-np.outer(a,h)).sum(1)
    if P['open']:
        t,p=np.array(P['open']).T
        u+=np.exp(-np.outer(a,t))@p
    u*=np.sqrt(2*np.pi/x)*np.exp((a-x)*d)
    t,p=np.asarray(P['closed']).reshape(-1,2).T
    v=np.exp(-np.outer(x/2,t))@p
    if P['width']>0:
        q=x*P['width']/2
        v*=-np.expm1(-q)/q
    v+=P['g']**2*(1-np.exp(-x))
    return u,v
def diagnostic(tag,n,D,a,G=.0,w=.0,step=.003,stop=False,offset=.05,save='',g=None,normalize=False,extra=None,**kw):
    c,h,H,sha=prefix(tag,n,offset)
    if extra is not None:h=np.sort(np.r_[h,extra])
    p=fit(c,h,H,D,a,step,G,w,stop,g,normalize,**kw)
    item=dict(id=tag,sha256=sha,requested=n)
    item.update({k:v for k,v in p.items() if k not in ('open','closed')})
    item.update(num_open=len(p['open']),num_bulk=len(p['closed']))
    item.update(low=next((x for x,b in p['closed'] if b>1e-9),None))
    for label,x in [('inner',np.geomspace(4,32,151)),('outer',np.geomspace(2,42,201))]:
        l,r=trace(c,h,p,x)
        item[label]=max(abs(l-r)/l)
    if save:
        dest=ann/'positive';dest.mkdir(exist_ok=True)
        p.update(id=tag,sha256=sha,requested=n,input=h.tolist(),extra=extra,inner=item['inner'],outer=item['outer'])
        (dest/(save+'.json')).write_text(json.dumps(p,indent=1))
    return item
def test(tags,ns='16,0',opts='55:3,95:4',gaps='0',widths='0',step=.003,label='',part=0,total=1):
    if isinstance(tags,str):tags=tags.split(',')
    if isinstance(ns,str):ns=list(map(int,ns.split(',')))
    if isinstance(opts,str):opts=[(int(u.split(':')[0]),float(u.split(':')[1])) for u in opts.split(',')]
    if isinstance(gaps,str):gaps=list(map(float,gaps.split(',')))
    if isinstance(widths,str):widths=list(map(float,widths.split(',')))
    t0=time.monotonic();out=[]
    for tag in tags[part::total]:
        for n,(D,a),G,w in itertools.product(ns,opts,gaps,widths):
            if tag=='orbit' and n==0:continue
            if label and n>=0:s=f'{label}_{tag}_n{n}_d{D}a{a}_G{G}_w{w}'
            else:s=''
            row=diagnostic(tag,abs(n),D,a,G,w,step,n<0,save=s)
            out.append(row)
            print(tag,n,D,G,w,'%.3g g%.7f T%.2g X%.2g'%(row['error'],row['g'],row['inner'],row['outer']),
                '%.2fs'%(time.monotonic()-t0),flush=True)
        if label:dump(ann/f'tables/{label}_{part}.csv',out)
    return out
if __name__=='__main__':test(*[f(t) for f,t in zip((str,str,str,str,str,float,str,int,int),sys.argv[1:])])
