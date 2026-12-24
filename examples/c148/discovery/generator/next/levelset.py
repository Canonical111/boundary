"""Grow a low rank spectrum from the moving positive product fits at n=16.
The grouping only initializes the optimizer. Neighboring labels and all
couplings move freely in the crossing fit. No h progression is used.
"""
from joint_charge import *
def trim(q,n,e=None):
    a,v=Natural.load(q)
    if e is None:e=a.e
    m=Natural(a.c,e,e,n,a.K,a.N,True,True,H=a.H)
    x=m.from_model(a,v)
    return dict(**m.export(x),sign=q['sign'][:n],anti=q['anti'][:n],base=q['base'])
def extend16(c,source='h36*',verbose=False,maxn=24):
    name=key_c(c)
    q=readresult(source,name)
    v=trim(q,16)
    u=1.e3*(c-1.15)
    a=np.array([17.063,17.320,17.501,17.995,18.343,18.550,18.709,19.149,20.177,20.375,20.730])
    a+=u*np.array([-.023,-.032,-.066,-.078,-.01,-.030,-.027,-.026,-.024,-.056,-.07])
    ps=np.array([1,-1,1,1,1,-1,1,1,1,-1,1])
    m,y=Natural.load(q);X=m.array(m.pack(y))[:,:,1:]
    h=y[:m.n];p=np.array(q['anti'])
    ex=[];stats=[]
    for j in range(maxn-16):
        parity=int(ps[j])
        lab=[(i,k) for i in range(1,4) for k in range(i+(parity<0),4)]
        b=np.array([1. if i==k else 2.**.5 for i,k in lab])
        same=np.flatnonzero(ps==parity)
        best=same[np.argmin(abs(a[same,None]-h),axis=0)]
        ids=np.flatnonzero((best==j)&(p==parity)&(np.arange(m.n)>=16)&(abs(h-a[j])<.39))
        Y=np.stack([(X.real if parity==1 else X.imag)[i-1,k-1,ids] for i,k in lab],axis=1)*b
        A=Y.T@Y
        lam,V=la.eigh(A)
        d=V[:,-1];d*=1. if d[abs(d).argmax()]>=0 else -1.
        t=(Y@d)**2
        if lam[-1]<.002: # no peak resolved, seed a weak real vector
            r=a[j];amp=.04
        else:r=h[ids]@t/lam[-1];amp=lam[-1]**.5
        ex.append((r,parity,lab,d*amp/b))
        stats.append([j+17,parity,r,amp,lam[-2]/max(lam[-1],1.e-20),((t@(h[ids]-r)**2)/max(lam[-1],1.e-20))**.5])
    if verbose:print('raw',name,np.round(stats,6),flush=True)
    z=highmodel(v,ex)
    z['recovered']=stats
    return z
def cut_at(n,c):
    u=1.e3*(c-1.15)
    return {16:16.55,19:17.737-.072*u,21:18.44-.022*u,23:18.94-.025*u,24:19.65-.029*u,26:20.55-.06*u,27:20.95-.06*u}[n]
def refit(c,n,Ks,regs,out='long',steps=84,source='h36*',gap=None,details=True):
    name=key_c(c);B=anchor_bank(name)
    q=extend16(c,source,details,max(n,24))
    raw=q['recovered']
    cut=cut_at(n,c) if gap is None else gap
    for k in Ks:
        b=B.restrict(Natural(B.c,3,3,4,k,B.full.N,True,True,H=B.full.H))
        P=Tail(b,cut);sv=P.spectral()
        D=Low(b,q,n,k)
        for reg in regs:
            W=P.projector(k,reg,s0=sv)
            z=D.solve(W,P.T,gap=cut,steps=steps,limit=.32,bound=.00015)
            z.update(base=name,nlow=n,cut=cut,mode='rev',regularization=reg,recovered=raw)
            x=D.m.array(D.y)[:,:,1:]
            amp=la.norm(x,axis=(0,1))
            saverec(out,z)
            print('fit',c,n,k,reg,'cost%.7g'%z['cost'],'steps',z['steps'],'bounds',sum(abs(np.array(z['active']))),
                  'move%.3g'%max(abs(D.y-D.y0)),'tail',np.round(z['v'][16:n],6),'X',np.round(amp[16:],4),flush=True)
        q=z
    return q
def fromlong(c,n=24,pattern='long*',K=36,eps=1.e-10):
    data=[s for p in fits.glob(pattern+'.jsonl') for s in readrows(p) if s['base']==key_c(c) and s['K']==K and s['n']==n and s['regularization']==eps]
    return min(data,key=lambda q:q['cost'])
def positive(q,out,K=36,reg=1.e-10,steps=195,passes=2,**kw):
    return solve_atoms(q['base'],out,n=q['n'],K=K,reg=reg,base='a',steps=steps,passes=passes,cut=q['cut'],low=q,**kw)
if __name__=='__main__':
    a=sys.argv
    for c in map(float,a[1].split(',')):
        for n in map(int,a[2].split(',')):
            q=refit(c,n,list(map(int,a[3].split(','))),[1.e-8,1.e-10,1.e-11,1.e-12],a[4])
            if len(a)>5:positive(q,a[5],int(a[6]) if len(a)>6 else 36)

