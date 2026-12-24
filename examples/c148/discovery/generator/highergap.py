"""Condition on several observed weights, allowing arbitrary positive
matrix strengths at every isolated position after the external fields.
Test a gap to the remaining spectrum over the full real half-line.
"""
from envelope import *
from profile3 import readgrid
def tilt(what):
    # T19A6 is the re-evaluated, displaced solution at K=19 with six
    # low factors. Its saved external coordinates include the tangent step.
    from tangent import get
    import re
    z=re.fullmatch(r'T(\d+)([A-Za-z]+)(\d)(?:_(G.*))?',what)
    if not z: raise KeyError(what)
    K,tag,count,init=z.groups()
    return get(init or 'G0A0',tag,int(K),int(count))
def examples(what):
    if what.startswith('T'):
        x=tilt(what)
        return what,x['c'],np.sort(np.array(x['v'][:x['n']]))
    if what=='large':
        return 'W4',8/7,np.array([4.,8.,10.,12.,14.])
    if what=='orbit':
        return 'orbit',8/7,np.array([1.2,3.,3.2,4.,5.,7.2,8.,9.2,10.])
    if what=='current':
        return 'W5',8/7,np.array([3.,4.,5.,8.,10.,12.,14.])
    if what.startswith('G'):
        x=next(q for q in readgrid(int(what[1]),what[2]) if q['id']==what)
        return what,x['c'],np.sort(np.array(x['v'][:x['n']]))
    if what=='B3':
        from reopt import load3
        q=load3(0,'B',3);m,v=Natural.load(q)
        vis=np.linalg.norm(m.array(m.pack(v))[:2,:2,1:],axis=(0,1))
        return what,m.c,np.sort(v[:m.n][vis>.45])
    raise KeyError(what)
def path(name,K,tag='A'):
    f=root/'diagnostic'/'highergap'
    f.mkdir(exist_ok=True,parents=True)
    return f/f'{name}_{K}_{tag}.jsonl'
def readmore(name,K,tag='A'):
    f=path(name,K,tag)
    return list(map(json.loads,open(f))) if f.exists() else []
def run(names='G0A0,large,current,orbit',K=10,N=54,tag='A',fields='345',deltas='0,.01,.15',n=1341,mp=352,e=2,check=1):
    K,N,mp,n,e,check=map(int,[K,N,mp,n,e,check])
    t0=perf_counter()
    for what in names.split(','):
        name,c,H=examples(what)
        f=path(name,K,tag)
        done={(q['label'],q['offset']) for q in readmore(name,K,tag)}
        D=[(j,d) for j in map(int,fields) if e<j<=len(H) for d in map(float,deltas.split(',')) if (j,d) not in done]
        if not D:continue
        lo=H[e]+min(0.,min(d for j,d in D))
        env=Envelope(c,H[:e],lo,K,N,mp,n)
        print('prepared %.1fs'%(perf_counter()-t0),name,c,H[:6],K,env.jac,flush=True)
        for j,t in D:
            u=env.solve(H[j-1]+t,verbose=False,tight=False,min_t=1.e-10,finish=.18,allowed=H[e:j-1])
            u.update(name=name,label=j,offset=t,control_start=H[j-1],tag=tag)
            print('%s h%d %.9f margin %.4g final %.4g n%d t%.1f'%(name,j,u['gap'],u['margin'],u['steps'][-1]['t'],len(u['steps']),u['time']),flush=True)
            if u['margin']>1.e-10 and (check==2 or check==1 and (t==0. or j==4 and t<.025)):
                u['proof']=verify(u,bits=960)
            with open(f,'a') as fh:print(json.dumps(u,allow_nan=False),file=fh)
if __name__=='__main__':run(*sys.argv[1:])
