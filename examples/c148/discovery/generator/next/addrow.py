from centers import *
from higher_rows import row
def best(e,n,name,trial='two'):
    if e==3:return baseline('starts/a'+Path(name).stem+'.json')
    p=fits/f'newrow{e}_{Path(name).stem}.jsonl'
    qs=[s for s in readrows(p) if s['n']==n and s['trial']==trial and s['regularization']<=1.1e-8 and s['cost']<2.e3]
    if not qs:raise RuntimeError(('no fit',p,n,trial))
    return max(qs,key=lambda s:(s['K'],-s['regularization']))
def extendrow(name,e,ns=(16,12),Ks=None,modes=('frozen','two','full'),steps=70):
    out=f'newrow{e}_{Path(name).stem}'
    b=bank_c(name,e)
    if Ks is None:Ks=[14,20,26]+([30] if e==4 else [])
    for n in ns:
        if e==3:raise ValueError()
        q=best(e-1,n,name)
        seed=lift(q,e)
        seed['v'][:e]=b.ext.tolist()
        cut={10:12.75,12:14.04,13:14.96,15:15.92,16:16.55}[n]
        print('lift',name,e,n,cut,'K',Ks,'external',b.ext,flush=True)
        row(name,e,n,Ks,steps=steps,out=out,modes=modes,bank=b,seed=seed,cut=cut)
if __name__=='__main__':
    a=sys.argv
    for name in a[1].split(','):
        extendrow(name,int(a[2]),*[t(s) for t,s in zip([lambda a:list(map(int,a.split(','))),lambda a:list(map(int,a.split(','))),lambda a:a.split(','),int],a[3:])])

