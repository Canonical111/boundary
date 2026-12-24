"""One common positive high spectrum for four probes. Train on all
rows with <=b occurrences of field four. The rest are withheld, including
the high Gram blocks. Later stages may add those rows explicitly.
This is a harder test than refitting their integrated high nuisance terms.
"""
from probe_ladder import *
def ladder_row(c,n,K,stage='pair',ep=1e-10,large=False,tag=None):
    if tag is None:tag='lad%d_%s_%d'%(48 if large else 32,sub(c),n)
    data=readrows(fits/(tag+'.jsonl'))
    return next(t for t in reversed(data) if t['regularization']==ep and t['K']==K and t['stage']==stage)
def stats4(q,B,K=None,added=4):
    if K is None:K=B.full.K
    m,v=Natural.load(q,K=K)
    b=B.restrict(m)
    U=m.array(v);a,z=m.amps(U)
    F,scale=b.tensors(v[:m.e],v[:m.n],m.c)
    X=a[:,:,None]*F[m.fs]/scale[:,None,:]
    Y=z[:,:,None]*F[m.ft]/scale[:,None,:]*m.sg
    r=X.sum(axis=1)-Y.sum(axis=1)
    g=abs(X).sum(axis=1)+abs(Y).sum(axis=1)
    count=np.asarray([w.count(added) for w in m.words])
    out=[]
    bounds=sorted(set([0,8,2*q['K'],2*K]))
    for l,u in zip(bounds,bounds[1:]):
        if not (0<=l<u<=2*K):continue
        for k in range(5):
            if not (count==k).any():continue
            R=r[count==k,l:u];G=g[count==k,l:u]
            out.append(dict(count=k,lo=l,hi=u,rms=float(np.mean(abs(R)**2)**.5),peak=float(np.max(abs(R))),
                       ratio=float(la.norm(R)/la.norm(G)),worst=key(m.words[np.flatnonzero(count==k)[la.norm(R,axis=1).argmax()]])))
    return out
def report(q,B,added=4):
    a=stats4(q,B,added=added)
    for l in sorted(set(t['lo'] for t in a)):
        print('order',l,'log10 r/sum',np.round(np.log10([t['ratio']+1.e-30 for t in a if t['lo']==l]),3),flush=True)
def experiment(c,n=10,K=24,occ=2,steps=152,ep=1e-10,tag=None,weights=(1.,.65,.32,.13),large=0,grid=1550,ng=17,
               source='',base=''):
    if not tag:tag='pos_%s_n%d_k%d_i%d'%(sub(c),n,K,occ)
    B=b4large(c) if large else B4(c)
    low=ladder_row(c,n,K,'full' if occ==4 else 'pair',ep,large,tag=base or None)
    if source:
        q=readrows(fits/(source+'.jsonl'))[-1]
        assert q.get('occurrences',4)<=occ and q['c']==low['c'] and q['e']==4 and q['low']==n
        low=q
    else:q=None
    for j,w in enumerate(weights):
        opt=dict(lam=.00016*10**(-8*(1.-w)),minlam=10**(-13.-14.*(1.-w))) if w<1. else {}
        print('fit',c,n,K,occ,w,flush=True)
        q=solve_atoms(fname(c),tag,e=4,n=n,K=K,reg=ep,base='r4',steps=steps,weight=w,passes=1,
          cut=low['cut'],low=low,prior=q,gridsteps=grid,bank=B,gauss=ng,slope=.79,occurrences=occ,mode='rev',
          quiet=False,spacing=.049,**opt)
        report(q,B)
        low=q
    return q
if __name__=='__main__':
    a=sys.argv
    for label in a[1].split(','):
        c=label if label=='orb' else float(label)
        experiment(c,*[t(s) for t,s in zip([int,int,int,int,float,str,lambda y:tuple(map(float,y.split(','))),int,int,int,str,str],a[2:])])

