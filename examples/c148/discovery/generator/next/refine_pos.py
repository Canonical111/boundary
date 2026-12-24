"""High order continuation and independent high-order moments on a
positive model. Intermediate whiteners improve conditioning. Retain
only explicit factorized spectra, without a residual signed completion.
"""
from higher_k import *
def sub(c):
    return 'orb' if c=='orb' else str(round(float(c)*1.e4))
def extend(c,out=None,source='stable',weights=(.72,.47,.30,.15),steps=155,K=50,reg=1.e-10,spacing=.048):
    bank=b56(c)
    name=fname(c)
    if out is None:out='high'+sub(c)
    q=readresult(source+sub(c),name)
    def log(q):
        z=allstats(q,bank)
        print(name,q['weight'],'norm',np.round(np.log10([u['rms'] for u in z]),2),'rel',np.round(np.log10([u['ratio'] for u in z]),2),flush=True)
    log(q)
    for w in weights:
        y=solve_atoms(name,out,e=3,n=q['low'],K=K,reg=reg,base='z',steps=steps,weight=w,
                      passes=1,spacing=spacing,quiet=True,low=q,prior=q,cut=q['cut'],bank=bank,lam=.00016*10**(-8*(1.-w)),
                      minlam=10**(-13.-14.*(1.-w)))
        log(y)
        if y['rms']>1.3*q['rms']:break
        q=y
if __name__=='__main__':
    a=sys.argv
    for s in a[1].split(','):
        c=s if s=='orb' else float(s)
        extend(c,*[t(s) for t,s in zip([str,str,lambda x:tuple(map(float,x.split(','))),int,int,float,float],a[2:])])

