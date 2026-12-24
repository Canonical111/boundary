"""Adaptive half-line rejection tests on fitted triples."""
import sys
import json
from functools import partial
from pathlib import Path
import numpy as np
from jetbank import baseline,work,Natural
from arccone import search, Sector, Envelope
from rationalcoeff import Rapid
def run(name,K=24,N=92,tag='fit',mp=480,full=0):
    q=baseline(name)
    m,x=Natural.load(q)
    h=np.sort(x[:m.n])
    assert np.array_equal(h[:2],x[:2])
    A=abs(x[m.keys[(1,1,1)]])
    B=abs(x[m.keys[(1,1,2)]])
    r=A/(A+B)
    dest=work/'challenge';dest.mkdir(exist_ok=True)
    label=Path(name).stem
    path=dest/f'{label}_{K}_{N}_{tag}.json'
    if path.exists():return
    env=Envelope(m.c,h[:2],h[2],K,N,mp,1891,rate=14.,limit=650.,
              backend=partial(Rapid,config=dict(count=46,free=99,dist=1.38,direct=16,damping=0)))
    eps=2.5e-10
    print(label,K,m.c,h[:3],r,flush=True)
    outs=[]
    for rad in [.001,0.]:
        u=env.solve(h[2],side=Sector(r-rad,r+rad),tight=False,finish=.12,min_t=eps*.4,verbose=False,rounds=31)
        u.update(name=label,tag=tag,ratio=r,radius=rad)
        print('Margin',rad,u['margin'],'last',u['steps'][-1]['t'],'seconds',u['time'],flush=True)
        outs.append(u)
        if u['margin']>eps:break
    path.write_text(json.dumps(outs,allow_nan=False))
    if full and outs[-1]['margin']>eps:
        search(env,h[2],label,tag,threshold=eps,ref=r)
if __name__=='__main__':
    for name in sys.argv[1].split(','):run(name,*[t(s) for t,s in zip([int,int,str,int,int],sys.argv[2:])])

