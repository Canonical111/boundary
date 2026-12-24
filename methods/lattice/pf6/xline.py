"""Passive SU(2)_7 integer fusion selection tests for unrestricted TNR.
Uses saved lattice responses in the working directory.
"""
import csv,itertools as it,sys
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
from vactune import factor

T=np.array(list(it.combinations_with_replacement(range(13),3)),int)
NL=(T<5).sum(axis=1)
PERMS=np.array(list(it.permutations(range(3))))
LABELS='IMNLQZ' # integer spins 0,1,2,3
ROOT=Path.cwd()

def extract(tag):
    with np.load(ROOT/f'runs/{tag}.npz') as z:
        G=z['G']; R=z['R']; O=z['O0']; n=z['n']
    assert G.shape[1]==13
    M=factor(G[:,:,None])*R
    B=(O[:,1:,1:]@np.linalg.inv(M)[:,None])*factor(G[:,:,None]-G[:,None,:])[:,:,:,None]
    return n,G,np.abs(B),np.linalg.cond(M)

def reps(B,idx):
    # All six index permutations, including repeats, per unordered triple.
    return np.median(B[:, *T[idx][:,PERMS].transpose(2,0,1)],axis=(0,2))

def fusion(g,t=T,k=7):
    x,y,z=np.moveaxis(g[...,t.T],-2,0)
    return (np.abs(x-y)<=z)&(z<=x+y)&(x+y+z<=k)

def scoremat(P):
    S=P.astype(float)-P.mean(axis=-1,keepdims=True)
    return S/np.maximum(np.linalg.norm(S,axis=-1,keepdims=True),1.e-12)
def zscore(v):
    log=np.log(np.maximum(v,1.e-12)); log=log-log.mean()
    return log/np.linalg.norm(log)
def lightbank(k=7):
    opts=np.array(list(it.product(range(k//2+1),repeat=5)))
    return opts,scoremat(fusion(opts,T[NL==3],k))

def infer(B,verbose=False,k=7):
    opts,S=lightbank(k)
    v=reps(B,NL==3)
    scores=S@zscore(v)
    order=np.argsort(-scores)
    g=opts[order[0]]
    if verbose:
        print('Light:',[(fmt(opts[i]),round(float(scores[i]),4)) for i in order[:10]])
    a=np.stack([np.r_[g,np.full(8,q)] for q in range(k//2+1)])
    P=fusion(a,T[(NL==2)&(T[:,2]==5)],k)
    H=scoremat(P)
    hs=[]
    for j in range(5,13):
        v=reps(B,(NL==2)&(T[:,2]==j))
        s=H@zscore(v)
        hs.append(s)
        if verbose:print(j+1,s.round(4))
    return np.r_[g,np.argmax(hs,axis=1)],scores,np.array(hs)
def fmt(g):
    return ''.join(LABELS[x] for x in g)

# Frozen before opening held-out triples. No labels are optimized on the runs below.
FROZEN=np.array([2,1,3,2,1,2,3,1,0,2,3,1,2])
ALL=np.ones(len(T),bool)
SETS={'train_light':NL==3,'train_two_light':NL==2,'held_one_light':NL==1,
      'held_heavy':NL==0,'held_all':NL<=1,'held_distinct':(NL<=1)&(T[:,0]!=T[:,1])&(T[:,1]!=T[:,2])}
DEFAULT='h6 t6 h9 xhard24 xhard28 xsoft50 xsoft75 xsoft90'.split()

def statistics(v,P):
    a=v[P]; f=v[~P]
    if min(len(a),len(f))==0:return dict(nforbid=len(f),nallow=len(a),auc=np.nan)
    r=rankdata(v)
    auc=(r[P].sum()-len(a)*(len(a)+1)/2)/(len(a)*len(f))
    return dict(nforbid=len(f),nallow=len(a),medforbid=np.median(f),medallow=np.median(a),
                ratio=np.median(f)/np.median(a),auc=auc,corr=scoremat(P)@zscore(v))

def null_heavy(g):
    perms=np.array(sorted(set(it.permutations(g[5:]))))
    return fusion(np.column_stack((np.broadcast_to(g[:5],(len(perms),5)),perms)))
def auc_tail(v,masks,obs):
    m=masks.sum(axis=1)
    assert m.min()==m.max()
    aucs=(masks@rankdata(v) - m*(m+1)/2)/(m*(len(v)-m))
    return dict(perms=len(m),ge=np.count_nonzero(aucs>=obs-1e-10),median_null=np.median(aucs),
                max_null=np.max(aucs))
def null_light(v,obs,draws=8192,seed=873):
    # Reoptimize all 1024 possible light labels after each constrained shuffle.
    cls=np.array([len(set(t)) for t in T[NL==3]])
    Z=np.tile(zscore(v),(draws,1)); rng=np.random.default_rng(seed)
    for i in [1,2,3]: Z[:,cls==i]=rng.permuted(Z[:,cls==i],axis=1)
    S=lightbank()[1]
    mx=np.concatenate([(b@S.T).max(1) for b in np.array_split(Z,16)])
    return dict(draws=draws,seed=seed,ge=int((mx>=obs-1.e-10).sum()),p=(1+(mx>=obs-1.e-10).sum())/(1+draws),
                median=np.median(mx),p95=np.quantile(mx,.95))
def save(name,rows):
    if not rows:return
    fields=dict.fromkeys(k for r in rows for k in r)
    with (ROOT/f'results/xline_{name}.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields)
        w.writeheader();w.writerows(rows)

def report(tags):
    n,G,B,cond=extract('h6')
    g,ls,hs=infer(B[n>=11]);assert np.array_equal(g,FROZEN)
    save('train',[dict(rank=i+1,label=fmt(g)[i],j=q,**({f'corr{l}':s for l,s in enumerate(hs[i-5])} if i>=5 else {})) for i,q in enumerate(g)])
    gmask=fusion(g)
    perms=null_heavy(g)
    summary=[];steps=[];triples=[];checks=[];alts=[];lights=[]
    for tag in tags:
        if not (ROOT/f'runs/{tag}.npz').exists(): print(tag,'absent');continue
        n,G,B,cond=extract(tag)
        print(tag,'steps',n[0],n[-1])
        for window,idx in [('early',n<5),('mid',(n>=5)&(n<11)),('late',n>=11)]:
            if not np.any(idx):continue
            base=dict(tag=tag,window=window,first=n[idx].min(),last=n[idx].max(),condmax=cond[idx].max())
            v=reps(B[idx],ALL)
            for name,m in SETS.items():
                stat=statistics(v[m],gmask[m])
                if name.startswith('held_'):stat.update(auc_tail(v[m],perms[:,m],stat['auc']))
                summary.append(dict(**base,subset=name,**stat))
                if name=='held_all':
                    print(' ',window,'held_all %.4f : %.4f AUC %.4f ge %d/%d'%(stat['medforbid'],stat['medallow'],stat['auc'],stat['ge'],stat['perms']))
            for t,y,allowed,h in zip(T,v,gmask,NL):
                triples.append(dict(**base,i=t[0]+1,j=t[1]+1,k=t[2]+1,light=h,allowed=int(allowed),absC=y))
            if window!='late':continue
            if tag in ['h6','h9']:
                for k in [3,5,7,9,11]:
                    ga,sc,_=infer(B[idx],k=k)
                    allowed=fusion(ga,k=k)
                    for name,m in SETS.items():
                        alts.append(dict(**base,k=k,labels=fmt(ga),subset=name,**statistics(v[m],allowed[m])))
                for subset in ['even','odd','all']:
                    ix=idx.copy()
                    if subset!='all':ix &= (n%2==int(subset=='odd'))
                    if not np.any(ix):continue
                    ge,sc,_=infer(B[ix])
                    checks.append(dict(**base,subset=subset,labels=fmt(ge),corr=sc.max()))
                lights.append(dict(**base,labels=fmt(ge[:5]),obs=sc.max(),**null_light(v[NL==3],sc.max())))
        for j,step in enumerate(n):
            v=reps(B[j:j+1],ALL)
            for name,m in SETS.items():
                steps.append(dict(tag=tag,n=step,cond=cond[j],subset=name,**statistics(v[m],gmask[m])))
    for name,rows in [('summary',summary),('steps',steps),('triples',triples),('checks',checks),
                      ('alternatives',alts),('lightnull',lights)]:save(name,rows)
if __name__=='__main__':report(sys.argv[1:] or DEFAULT)
