"""Additional measured high states as an ablation of the unresolved
response. Number and parameters come from an earlier positive fit. This
tests a *stronger hypothesis* than the light-data calculation. Also
allows the all-boundary data to be tested at increased derivative order.
"""
from higher_peaks import *
from fused import highmodel
def model(c,e,nmax=24,src='',top=19.75):
    if not src:src=('val4' if e==4 else 'washed')+sub(c)
    q=readtag(src)[-1];r=trim(q,q['low'])
    assert r['e']==e
    if nmax<=q['low']:return trim(r,nmax)
    ps=groups(q,top=top)
    parts=sorted((p for group in ps for p in group.parts),key=lambda p:p[0])
    ns=min(nmax,q['low']+len(parts))
    result=highmodel(r,parts[:ns-q['low']])
    return result
def gap(c,n):
    if n<=16:return cutoff(c,n)
    if n==19:return 17.73-0.073*1000*(c-1.15)
    return 19.65-0.029*1000*(c-1.15)
def lines(B,seed,cut,ks,fixed=False,out='P4',steps=65,eps=(1.e-8,1.e-9,1.e-10,1.e-11,1.e-12),ksort=False):
    e=seed['e'];n=seed['n'];m0,u0=Natural.load(seed)
    P=env(B,cut,max(ks),e)
    print(out,'inputs',seed['base'],e,n,cut,'fixed',fixed,'ks',ks,flush=True)
    for K in ks:
        s=system(P,K)
        D=Low(P.b,seed,n,K,mode='rev')
        if fixed:D.y[:e]=B.ext
        for ep in eps:
            w=hat(s,ep)
            u=D.solve(w,s.T,steps=steps,hold=np.arange(e) if fixed else (),
                  gap=cut,cap=18.,bound=.00010,limit=.26)
            b=w@D.res
            v=la.norm(D.m.array(D.y)[:,:,1:],axis=(0,1))
            delta=D.y[:n]-u0[:n]
            u.update(nlow=n,cut=cut,case=seed['base'],base=seed['base'],regularization=ep,stage='full',
                mode='rev',fixed=fixed,tableN=B.full.N,weightnorm=v.tolist(),bycount=[float(la.norm(b[s.count==j])) for j in range(5)])
            saverec(out,u)
            if ep<=1.e-10:
                print(e,n,K,ep,'cost%.6g h1%.11f h4%.11f dh6%.3g dh10%.3g dh%.3g minamp%.3g b%d'%(
                  u['cost'],u['v'][0],u['v'][3],max(abs(delta[:6])),max(abs(delta[:10])),max(abs(delta)),min(v),sum(abs(np.array(u['active'])))),flush=True)
def main(c,e=4,large=1,fixed=1,ns=(10,16,24),ks=(28,36,44,48),tag=''):
    name=tag or ('ext%d_%s_%s_%s'%(e,sub(c),'L' if large else 'S','fix' if fixed else 'var'))
    if e==4:B=Balanced(file4(c),*(big4 if large else args4)[:-1],0 if fixed else 1)
    else:B=b56(c,degree=0 if fixed else 1)
    for n in ns:
        z=model(c,e,n)
        cut=gap(c,z['n'])
        lines(B,z,cut,ks,fixed=bool(fixed),out=name)
if __name__=='__main__':
    a=sys.argv
    for v in a[1].split(','):
        main(float(v),*[t(s) for t,s in zip([int,int,int,lambda z:tuple(map(int,z.split(','))),lambda z:tuple(map(int,z.split(','))),str],a[2:])])

