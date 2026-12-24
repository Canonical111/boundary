"""Conditional cone tests on the refitted spectrum, allowing an arbitrary
PSD block at the third level. No conclusion in the absence of separation."""
from challenge import *
from jetbank import readrows
def fits(pattern='scan*',K=28,n=10,eps=1.e-12):
    a={}
    for path in sorted((work/'fits').glob(pattern+'.jsonl')):
        for q in readrows(path):
            if q['n']==n and q['K']==K and q['regularization']==eps:
                a[q['base']]=q
    return a
def fixed(q,K=23,N=91,tag='fit',mp=480,eps=2.5e-10,gap=6.5):
    m,x=Natural.load(q)
    h=np.sort(x[:m.n]);assert np.array_equal(h[:2],x[:2])
    A=abs(x[m.keys[(1,1,1)]])
    B=abs(x[m.keys[(1,1,2)]])
    r=A/(A+B)
    dest=work/'challenge';dest.mkdir(exist_ok=True)
    label=Path(q["base"]).stem
    path=dest/f'{label}_{K}_{N}_{tag}_{gap:.3f}.json'
    if path.exists():return
    env=Envelope(m.c,h[:2],h[2],K,N,mp,2191,rate=14.,limit=650.,
              backend=partial(Rapid,config=dict(count=46,free=99,dist=1.38,direct=16,damping=0)))
    print(label,K,m.c,h[:3],r,flush=True)
    outs=[]
    for rad in [.001,0.]:
        u=env.solve(gap,allowed=[float(h[2])],side=Sector(r-rad,r+rad),tight=False,finish=.08,min_t=eps*.4,verbose=False,rounds=42)
        u.update(name=label,tag=tag,ratio=r,radius=rad,source_tuple=q)
        print('Margin',rad,u['margin'],'last',u['steps'][-1]['t'],'seconds',u['time'],flush=True)
        outs.append(u)
        if u['margin']>eps:break
    path.write_text(json.dumps(outs,allow_nan=False))
if __name__=='__main__':
    qs=fits()
    for name in sys.argv[1].split(','):
        fixed(qs[name],*[t(s) for t,s in zip([int,int,str,int,float,float],sys.argv[2:])])

