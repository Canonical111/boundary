"""Additional probes with better interpolation conditioning. Compare
only the 3-probe spectral input, 10 and 16 resolved states and (optionally)
24.  The fits using at most two of field e are saved separately.
"""
from addrow import *
from levelbank import improved
from levelset import fromlong,trim
def tag(name,e,n):return 'wide%d_n%d_'%(e,n)+Path(name).stem
def getrow(name,e,n,trial='two',reg=1.e-11,k=None):
    rows=readrows(fits/(tag(name,e,n)+'.jsonl'))
    qs=[s for s in rows if s['trial']==trial and (k is None or s['K']==k) and s['regularization']==reg]
    return max(qs,key=lambda s:s['K'])
def more(c,n,es=(4,5,6),modes=('two','full'),steps=68,levels=None):
    name=key_c(c)
    for e in es:
        B=improved(name,e)
        if e==4:
            if n>16:q=fromlong(c,K=40,eps=1.e-12)
            else:q=trim(baseline('starts/a'+Path(name).name),n)
        else:q=getrow(name,e-1,n)
        z=lift(q,e);z['v'][:e]=B.ext.tolist()
        cut={8:11.5,10:12.74,12:14.04,16:16.55,24:19.68}[n]
        if n==10:cut=min(12.74,12.74-.04*max(0.,1000*(c-1.15)))
        print('newrow',c,e,n,cut,'K',B.full.K,'displacement',np.round(np.array(q['v'][:e])-B.ext,12),flush=True)
        ks=[16,22,B.full.K] if levels is None else levels
        row(name,e,n,ks,steps=steps,out=tag(name,e,n),modes=modes,bank=B,seed=z,cut=cut)
if __name__=='__main__':
    a=sys.argv
    for c in map(float,a[1].split(',')):
        for n in map(int,a[2].split(',')):
            more(c,n,[int(s) for s in a[3].split(',')],*[t(s) for t,s in zip([lambda a:a.split(','),int,lambda a:list(map(int,a.split(',')))],a[4:])])

