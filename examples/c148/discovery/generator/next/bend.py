"""Trace the conditional solution through possible turning points of c.
Use h1, not c, as continuation parameter. At each new h1, compute
new MPFR blocks at the predicted (c,h2,h3) and correct all three plus
the remaining spectrum and OPE coordinates by least squares. Iterative
recentring is essential because the table is linearized in three variables.
This file uses a signed Cardy covariance, so require a separate positivity
test. A continued curve by itself says nothing about existence.
"""
from matched_profile import *
from light_charge import trim,align
def start10(c):
    name=key_c(c)
    q=baseline('starts/a'+Path(name).name)
    return trim(dict(q,base=name),10)
def predict(h1,extra=None,num=7,deg=4):
    qs=[start10(c) for c in [1.149,1.15,1.151,1.152,1.153,1.154,1.155,1.156]]
    if extra:qs=qs+list(extra)
    unique={round(q['v'][0],6):q for q in qs}
    arr=sorted(unique.values(),key=lambda z:abs(z['v'][0]-h1))[:num]
    ref=arr[0];ds=[];ys=[]
    for a in arr:
        q=align(a,ref);m,v=Natural.load(q)
        ds.append(v[0]-h1);ys.append(np.r_[m.pack(v),q['c']])
    norm=max(abs(np.array(ds)))
    def poly(k):
        return np.polynomial.polynomial.polyfit(np.array(ds)/norm,np.array(ys),min(len(ds)-1,k))[0]
    z=poly(deg);f=poly(deg-1)
    ids=np.r_[np.arange(m.n),m.indices.max(axis=1),0]
    z[ids>=6]=f[ids>=6];z[0]=h1
    m=Natural(float(z[-1]),3,3,10,20,74,True,True,H=50.)
    return dict(**m.export(m.unpack(z[:-1])),sign=ref['sign'],anti=ref['anti'],base='bend')
def stamp(h1):return 'b%d'%round(h1*1.e6)
def params_trial(q,j,spec,tag):
    u=np.r_[q['v'][:3],q['c']]
    delta=np.array([3.e-7,3.e-7,3.e-7,6.e-8])
    name=tag+'_'+stamp(u[0])+'_'+str(j)
    kw=dict(center=u,settings=spec,step=delta,freeze=(0,))
    generate(name,1,**kw)
    return Table(name,1,**kw)
def refine(q,n=10,spec=(3,20,72,448,51.),tag='bend',j=0,eps=1e-10,cut=None):
    if cut is None:cut=max(q['v'][8:10])+.44
    T=params_trial(q,j,spec,tag)
    A=Coupled(T,n,spec[1],mode='rev',cut=cut,nh=126,kind='sym',amp=0.,seeddata=q,jitter=0.)
    x=fitted(A,q)
    for ep in [1.e-6,1.e-8,eps]:
        x,r=A.solve(ep,x,hold=[0],steps=68,window=5.)
    r.update(base='bend',stage=j,psens=check_J(A.ev(x,True),n))
    for k in ('slope','profile','fraction','rank','mins'):r.pop(k,None)
    dx=np.r_[r['v'][:3],r['c']]-T.u
    print(tag,j,'cost%.8g'%r['cost'],'dh,c',dx,'c%.14f'%r['c'],np.round(r['v'][:10],8),'bounds',sum(abs(np.array(r['active']))),flush=True)
    saverec(tag+'_steps',r)
    return r,dx
def go(hs,tag='bend',n=10,niter=5):
    path=fits/(tag+'.jsonl')
    done=readrows(path) if path.exists() else []
    for h1 in hs:
        if any(abs(q['v'][0]-h1)<1.e-9 for q in done):continue
        q=predict(h1,extra=done);print('seed',h1,'c',q['c'],np.round(q['v'][:10],7),flush=True)
        for j in range(niter):
            q,d=refine(q,n,tag=tag,j=j)
            if np.max(abs(d))<1.e-8 and q['cost']<150.:break
        else:raise ValueError(('needs check',q['c']))
        q['base']=tag;done.append(q);saverec(tag,q)
if __name__=='__main__':go(list(map(float,sys.argv[1].split(','))),*sys.argv[2:3])

