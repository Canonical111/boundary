"""Remove a weak effective level and locate the best rank-one
replacement *without* using its previous h or direction. Include the
unphysical sign to diagnose a possible violation of positivity.
"""
from residual_scan import *
def drop(q,level=20):
    a,u=Natural.load(q)
    if q['n']==23:return q
    assert a.n==24 and level>a.e
    m=Natural(a.c,a.e,a.e,23,a.K,a.N,True,True,H=a.H)
    keep=[i for i in range(1,a.n+1) if i!=level]
    v=m.from_model(a,u,keep)
    return dict(**m.export(v),anti=[q['anti'][i-1] for i in keep],sign=[q['sign'][i-1] for i in keep],
        base=q['base'],regularization=q['regularization'],cut=q['cut'])
def resolve(q,tag='edgepoint',large=False,lo=17.7,hi=18.45,step=.035,parities=(0,),steps=145):
    a=drop(q)
    ans=locate(a,tag+'_scan',(lo,hi,step),large=large,parities=parities,starts=2)
    for im in parities:
        for sign in (-1,1):
            t=max([r for r in ans if r['sg']==sign and r['parity']==1-2*im and r['size']<6],key=lambda t:t['gain'],default=None)
            if t is None or t['gain']<1.e-6:continue
            refit(a,t,tag,large,steps,box=.12)
if __name__=='__main__':
    a=sys.argv
    for c in map(float,a[2].split(',')):
        for ep in map(float,a[5].split(',')):
            q=selected(a[1],c,int(a[3]),int(a[4]),ep,omitted=True)
            resolve(q,*[t(s) for t,s in zip([str,int,float,float,float,lambda a:tuple(map(int,a.split(','))),int],a[6:])])
