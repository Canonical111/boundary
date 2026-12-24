"""If the effective even exchange near h=18 disappears, where does the
remaining spectrum place c? No constraint on c or any light h at the
solution. Re-optimize all labels and OPE coordinates at each profile
point, then take a Newton step in the complementary direction. Compare
with a fully simultaneous least-squares release. Absence of the exchange
is an extra structural assumption, never a consequence of this fit.
"""
from free4 import *
from oblique import Tilt,spec5,big5,big4,args4,ints,floats
from find_edge import drop,selected
def start(e,n=23,K=32):
    if n==23:
        q=selected('m4dev',1.1481,min(e,4),32,1.e-12,omitted=True)
        return drop(q)
    if n<=16:
        if e==3:return ladder_row(1.1481,n,32,'3',1.e-11)
        return ladder_row(1.1481,n,32,'full',1.e-11)
    raise ValueError(n)
def fitted_model(T,K,n=23,nh=138,cut=None,kind='sym',source=None):
    e=T.m.e
    if source is None:source=start(e,n)
    if cut is None:cut=source['cut']
    init_reg=0 if e==source['e'] else 1.e-10
    A,x=begin(T,'near',n,K,nh,cut,kind,low=source,init_reg=init_reg)
    if isinstance(T,Tilt):
        A.box=np.r_[np.repeat(T.step[-1]*32,e),T.step[-1]]
    return A,x
def score(A,x,ep,tag,kind,when,hold=True,limit=66,width=1.54,verbose=True):
    x,q=A.solve(ep,x,hold=[A.m.nx] if hold else [],steps=limit,window=width)
    v,d=info(A,x,len(x)-1)
    dc=d['naive_dc']
    q.update(test=kind,iteration=when,free=not hold,obs=d,dc=dc,nh=len(A.grams[0].grid),
             nhigh=23,reference='near',maxcorr=float(max(abs(x[:A.m.e]-A.T.u[:A.m.e]))))
    if verbose:
        print(kind,when,A.m.e,A.K,A.cut,ep,'c%.13f cost%.7g J%.4g dc%+.3g dx%.3g b%d'%(
           q['c'],q['cost'],q['profile'],dc,q['maxcorr'],sum(map(abs,q['active']))),flush=True)
    if tag:saverec(tag,q)
    return x,v,dc,q
def follow(A,x,ep,tag,kind,limit=7,window=1.54,fixed=False,offsets=()):
    for j in range(limit):
        x,d,dc,q=score(A,x,ep,tag,kind,j,width=window)
        if fixed or abs(dc)<8.e-12 or j==limit-1:break
        cap=A.box[-1]*min(1.38,window*.91)
        dc=np.clip(dc,-5.e-6,5.e-6)
        c0=A.T.u[-1]
        dc=np.clip(x[-1]+dc,c0-cap,c0+cap)-x[-1]
        if abs(dc)<1.e-11:break
        x=x+d*dc
    if not fixed:
        y,v,step,z=score(A,x,ep,tag,kind,'simultaneous',hold=False,width=window)
        for t in offsets:
            score(A,x+d*t*1.e-6,ep,tag,kind,'offset%g'%t,width=window)
        return y
    return x
def test(T,K,eps,tag,n=23,nh=138,cut=None,offsets=(),iterations=7,kind='sym',fixed=False):
    a,x=fitted_model(T,K,n,nh,cut,kind)
    name=('%s_d%d'%(T.case,T.degree))
    for j,ep in enumerate(eps):
        xv=x.copy()
        if j==0:
            xv,_,_,_=score(a,xv,1.e-9,tag,name,'initial',width=1.54)
        x=follow(a,xv,ep,tag,name,iterations,offsets=offsets if j+1==len(eps) else (),fixed=fixed)
def batch(kind,degree,es,ks,tag,eps=(1.e-10,1.e-11,1.e-12),nh=138,cut=19.68,offsets=(-1.,1.),iterations=7):
    for e in es:
        if kind=='local':
            T=chart4('near',degree)
            if e==3:T=restrict3(T)
        else:
            T=Tilt(1.1481,e,degree,5.e-6,spec=globals()[kind])
            T.case=kind+'_near'
        for K in ks:test(T,K,eps,tag,nh=nh,cut=cut,offsets=offsets,iterations=iterations)
        del T
if __name__=='__main__':
    a=sys.argv
    batch(*[t(s) for t,s in zip([str,int,ints,ints,str,floats,int,float,floats,int],a[1:])])

