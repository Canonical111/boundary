"""Diagnose a possible positivity edge, conditional on a longer
spectrum. Exchange 20 may have either sign in this diagnostic. Use a
common signed (rank-one) product, and vary its position and direction.
A negative answer cannot itself be a physical solution. Varying the
number of explicit fields, the regulator and the probe set is essential.
"""
from residue import OneMass,from_smooth,fromlong
from challenge4 import *
from profile_high import model,gap
def mass_input(c):
    if c>=1.1495:
        q=fromlong(c,K=40,eps=1.e-12)
        return dict(q,residue=1.)
    a=[q for name in ['mass2','mass3'] for q in readrows(fits/(name+'.jsonl'))
       if q['c']==c and not q['omitted'] and q['K']==40 and q['regularization']==1.e-12]
    if a:return a[-1]
    q=from_smooth(c,degree=4)
    return dict(q,residue=q['pred'])
def base(c,e,large):
    if e==3:
        if large:return b56(c)
        return B4(c)
    if e==4:return b4large(c) if large else B4(c)
    raise ValueError(e)
def seed(c,n,s,K,ep,source='lift'):
    if source=='lift':
        q=mass_input(c)
        if n<24:q=trim(q,n)
        negative=mass_input(c)['residue']<0
        if s.E.e==3:return q,negative
        assert s.E.e==4
        d=seed4(s,q,reg=1.e-10)
        mov=[i for k,i in d.m.keys.items() if k[1]==4 and k[2]==20]
        if negative:d.y[mov]*=-1.
        d.y[mov]=np.clip(d.y[mov],-1.,1.)
        # Its magnitude, position and direction are all released below.
        q=dict(**d.m.export(d.m.unpack(d.y)),base=q['base'],anti=d.anti.tolist(),sign=d.sign.tolist())
        return q,negative
    if source=='direct':
        q=model(c,s.E.e,n)
        assert q['n']==n and q['anti'][19]==1
        return q,False
    raise ValueError(source)
def run(c,e=4,large=0,n=24,ks=(24,28,32),eps=(1.e-9,1.e-10,1.e-11,1.e-12),
        source='lift',tag=None,cut=19.68,steps=88,repeat=1):
    if tag is None:tag='mass_%d_%s_%d_%d_%s'%(e,sub(c),n,large,source)
    B=base(c,e,large)
    E=env(B,cut,max(ks),e)
    for K in ks:
        s=system(E,K)
        a,negative=seed(c,n,s,K,eps,source)
        print(c,e,n,K,source,'seed',np.round(a['v'][16:24],5),'anti',a['anti'][19],negative,flush=True)
        for omit in (False,True) if repeat else (False,):
            d=OneMass(E.b,a,n,K,20,omit,negative=negative)
            # Use a pivot in a well-measured three-probe entry. The
            # fourth-probe columns are still preliminary at this point.
            if e==4 and not omit:
                keep=[i for i in d.ix if d.D.m.zerokeys[d.D.active[i]-n][1]<4]
                d.piv=max(keep,key=lambda i:abs(d.D.y[d.D.active[i]]))
                d.piv2=int(d.D.active[d.piv])
            z=d.initial()
            for ep in eps:
                W=hat(s,ep)
                z,r=d.solve(W,z,s,steps=steps,box=.16,free=False)
                # Record common and new-probe pieces independently.
                v=np.array(r['X']).reshape(e,e)[:3,:3]
                t=float(np.sign(r['residue'])*np.sum(v*v))
                r.update(base=key_c(c),cut=cut,regularization=ep,common=t,source=source)
                saverec(tag,r)
                print(c,e,n,K,ep,'drop',omit,'score%.7g signed%.7g common%.7g h%.7g steps%d shift%.3g'%(
                    r['cost'],r['residue'],t,r['v'][19],r['steps'],max(map(abs,r['extshift']))),flush=True)
if __name__=='__main__':
    a=sys.argv
    for c in map(float,a[1].split(',')):
        for e in map(int,a[2].split(',')):
            run(c,e,*[t(s) for t,s in zip([int,int,lambda y:tuple(map(int,y.split(','))),
                lambda y:tuple(map(float,y.split(','))),str,str,float,int,int],a[3:])])
