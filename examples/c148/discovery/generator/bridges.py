"""Reconstruct missing products at k=e=3 and export shared positive seeds."""
from completion import *
from profiles import *
PARENTS=['w022_039ZM0D0','gap275g0A4B0C7','050_105R0F0T0D1','w012_045ZM0D0','006_081R0F0T0D1','light584g0A4B0','w006_036ZM0','w006_042ZM2']
def forget(q):
    m,u=Natural.load(q)
    b=Natural(m.c,2,3,m.n,m.K,m.N,imag=True,dd=True,H=m.H)
    return dict(id=q['id'],**b.export(b.from_model(m,u)))
def produce(q,i=0,K=None,N=36,nodes=60,low=.23,high=27.8,mp=False,bits=280,price=2.e-8,slope=.078,verbose=False):
    a,v=Natural.load(q)
    start=perf_counter()
    if K is None:K=a.K
    if isinstance(low,str):cut=float(low)
    else:cut=v[2]+low
    grid=np.linspace(cut,high,nodes)
    C=Completion(forget(q),K=K,N=N,extra=grid,mp=mp,bits=bits,rule=1.65)
    fix=v[a.keys[3,3,3]] if a.k==3 else None
    s=.001
    def solve(fix,s,p):
        return C.fit(C333=fix,options=dict(aux=True,reg=max(1e-10,p*.2),lin=p*p,accuracy=s),slope=slope)
    x,t=solve(fix if i==1 else None,s,price)
    old=C.evaluate(x)
    if i!=1 or fix is None:fix=old['C333']
    x,t=solve(fix,np.clip(t['cost']*.34,5.e-7,.01),price)
    new=C.evaluate(x)
    if verbose:short(C,x,t)
    out=C.export(x,'J'+str(i),thresh=5.e-4)
    extra=np.array(out['slack']);loc=np.array(out['where'],dtype=int)
    out.update(solve=t,before=old,lift=new,fix=fix,price=price,slope=slope,threshold=cut,
               grid=grid.tolist(),mp=mp,bits=bits,elapsed=perf_counter()-start)
    return out
def demo():
    Q=sources()
    for par in PARENTS[:4]:
        for j in [1,0,2]:
            if par+'V'+str(j) not in Q:continue
            q=Q[par+'V'+str(j)]
            print(q['id'])
            for k in (q['K'],10):
                out=produce(q,i=0,K=k,nodes=78,price=1.e-6,verbose=True)
                m,x=Natural.load(out)
                d=m.n-q['n']
                print('extra',d,'peak',max(abs(m.pack(x)[m.n:])),'first',np.round(np.sort(x[q['n']:m.n])[:6],4),flush=True)
if __name__=='__main__':demo()

