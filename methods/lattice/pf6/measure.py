"""Passive measurements, never used to update the tensors."""
import sys,time,numpy as np
from pathlib import Path
from projected import load
from angles import read
def measure(tag,n,k=80,count=34,kq=None):
    f=Path(f'runs/{tag}/s{n:02}.npz')
    if not f.exists(): return
    U,_=load(tag,n)
    kq=int(1.45*k) if kq is None else kq
    a=time.time()
    r=read(U,count=count,k=k,kq=kq,tol=2e-9)
    print(tag,n,k,'time',round(time.time()-a,2),'c',np.round([r[key] for key in ['c24','c25','c45','c']],7),
          'scalars',r['E'][r['sE']==0].round(5),'s1',r['E'][r['sE']==1].round(5),'s2',r['E'][r['sE']==2].round(5),flush=True)
    np.savez(f'runs/{tag}/m{n:02}_{k}_{count}.npz',**r)
    return r
if __name__=='__main__':
    np.set_printoptions(linewidth=180)
    for s in sys.argv[1:]:
        tag,k,count,*ns=s.split(',')
        for n in ns: measure(tag,int(n),int(k),int(count))
