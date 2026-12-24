"""Reduce the dynamic range of moment weights on a positive, already
fitted spectrum. Use extra Taylor directions to check extrapolation."""
from centers import *
def readresult(pattern,name):
    qs=[s for p in (fits).glob(pattern+'.jsonl') for s in readrows(p) if s['base']==name]
    return qs[-1]
def allstats(q,bank=None,K=None):
    if bank is None:bank=anchor_bank(q['base'])
    if K is None:K=bank.full.K
    m,v=Natural.load(q,K=K)
    b=bank.restrict(m)
    U=m.array(v);a,z=m.amps(U)
    F,scale=b.tensors(v[:m.e],v[:m.n],m.c)
    X=a[:,:,None]*F[m.fs]/scale[:,None,:]
    Y=z[:,:,None]*F[m.ft]/scale[:,None,:]*m.sg
    r=X.sum(axis=1)-Y.sum(axis=1)
    g=abs(X).sum(axis=1)+abs(Y).sum(axis=1)
    blocks=[]
    for j in range(0,K,4):
        M=r[:,2*j:2*j+8];G=g[:,2*j:2*j+8]
        blocks.append(dict(start=2*j,rms=float(np.mean(abs(M)**2)**.5),peak=float(np.max(abs(M))),
                       ratio=float(la.norm(M)/la.norm(G)),worst=key(m.words[la.norm(M,axis=1).argmax()])))
    return blocks
def cycle(name,out,source='h36*',weights=(.7,.45,.25),steps=120,K=None):
    bank=anchor_bank(name)
    q=readresult(source,name)
    a=allstats(q,bank)
    print(name,'raw',np.round(np.log10([b['rms'] for b in a]),2),flush=True)
    if K is None:K=q['K']
    for w in weights:
        y=solve_atoms(name,out,e=q['e'],n=q['low'],K=K,reg=q['reg'],base='a',steps=steps,weight=w,
                      passes=1,spacing=.04,quiet=True,low=q,prior=q,cut=q['cut'],lam=.00016*10**(-8*(1.-w)),
                      minlam=10**(-13.-14.*(1.-w)))
        a=allstats(y,bank)
        print(name,w,'norm',np.round(np.log10([b['rms'] for b in a]),2),'rel',np.round(np.log10([b['ratio'] for b in a]),2),flush=True)
        if y['rms']>1.3*q['rms']:break
        q=y
if __name__=='__main__':
    a=sys.argv
    for name in a[1].split(','):cycle(name,*[t(s) for t,s in zip([str,str,lambda a:tuple(map(float,a.split(','))),int,int],a[2:])])

