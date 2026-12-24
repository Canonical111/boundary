"""Vary the number of simple low fields, external labels and Taylor truncation.
The scores use signed nuisance contributions above cut and are diagnostics only.
"""
from profile_tail import *
from pathlib import Path
import argparse
fits=work/'fits'
fits.mkdir(exist_ok=True)
def saverec(name,q):
    with open(fits/(name+'.jsonl'),'a') as f:f.write(json.dumps(q)+'\n')

def settings(name,n):
    if name.startswith('G1A') or name.startswith('orb'):
        return {5:6.5,6:7.7,7:8.6,8:9.6,10:10.70,11:11.59,14:12.67}[n]
    return {3:6.5,4:7.8,5:8.94,6:9.96,7:10.83,8:11.8,9:12.56,10:13.30,11:13.83,12:14.40,13:14.94,14:15.28,15:15.9,16:16.5}[n]

def project(P,K,eps,sv=None):
    idx=P.jj<2*K
    return P.projector(K,eps,s0=sv)[:,idx],P.T[:,idx]

def data(q,D,W,eps,cut,mode,name,sv,rows):
    s,V=sv
    r=W@D.res;m=D.m
    # diagnostic pull binned by decade of tail scale
    band=np.round(np.log10(np.maximum(s,1.e-28)))
    q.update(regularization=float(eps),cut=cut,mode=mode,nlow=D.n,base=name,
           maxpull=float(np.max(abs(r))),bydec={str(int(a)):float(la.norm(r[band==a])) for a in np.unique(band)},
           byrow=[float(la.norm(r[I])) for I in rows],
           parity=D.anti.tolist() if D.anti is not None else None)
    return q

def clean_seed(q,name):
    if name in ['G0A7','G0A-7']:
        m,v=Natural.load(q)
        # The input export stores persistent lineage labels. At this
        # point one weak high slot has migrated into the first ten by
        # weight. Use only the first ten lineage labels as initialization.
        v[10:m.n]=np.maximum(v[10:m.n],14.01)
        return dict(q,v=v.tolist())
    if name in ['G0A7','G0A-7'] or name.startswith('G1A') and name!='G1A0':
        # Follow the same physical slots without counting split high poles
        near=baseline(dict(G0A7='G0A6',**{'G0A-7':'G0A-6'}).get(name,'G1A0'))
        r,x=Natural.load(near);m,v=Natural.load(q)
        y=m.pack(v)
        z=r.pack(x)
        # Match by normalized Gram vectors, dealing with basis signs
        A=m.array(y)[:,:,1:].reshape(m.e*m.e,m.n);R=r.array(z)[:,:,1:].reshape(m.e*m.e,r.n)
        from scipy.optimize import linear_sum_assignment
        score=abs(R.conj().T@A)/(np.linalg.norm(R,axis=0)[:,None]*np.linalg.norm(A,axis=0)[None,:]+1.e-15)
        rr,ii=linear_sum_assignment(((v[None,:m.n]-x[:r.n,None])/.34)**2-6*score)
        pairs=sorted([(j,u) for j,u in zip(rr,ii) if j<12])
        chosen=[i for j,i in pairs]
        if chosen[:3]==[0,1,2]:
            rest=np.setdiff1d(np.arange(m.n),chosen)
            v[rest]=np.maximum(v[rest],15.5)
            return dict(q,v=v.tolist())
    return q
def scan(name,out,ns=(10,8,12),Ks=(20,28,16,24,12,30),regs=(1.e-6,1.e-8,1.e-10,1.e-12),
         mode='auto',e=3,steps=44,skip=True,cutshift=0.,seed=None,bank=None,**kw):
    q=clean_seed(baseline(name),name) if seed is None else seed
    B=Bank(name) if bank is None else bank
    if mode=='auto':mode='orb' if name.startswith('G1') else 'rev'
    done=[]
    if skip and (fits/(out+'.jsonl')).exists():
        done=[(z['base'],z['nlow'],z['K'],z['mode'],z['e']) for z in readrows(fits/(out+'.jsonl')) if z['regularization']==regs[-1]]
    for n in ns:
        cut=settings(name,n)+cutshift
        left=[k for k in Ks if (name,n,k,mode,e) not in done]
        if not left:continue
        m=Natural(B.c,e,e,e+1,max(left),B.full.N,True,True,H=B.full.H)
        b=B.restrict(m)
        P=Tail(b,cut)
        for K in left:
            sv=P.spectral(K)
            D=Low(b,q,n,K,mode=mode)
            t0=perf_counter()
            span=np.cumsum([0]+[int(sum(P.jj[I]<2*K)) for I,A in P.blocks])
            rows=[slice(a,u) for a,u in zip(span,span[1:])]
            for eps in regs:
                W,T=project(P,K,eps,sv)
                z=D.solve(W,T,gap=cut,steps=steps,**kw)
                z=data(z,D,W,eps,cut,mode,name,sv,rows)
                saverec(out,z)
                print(name,n,K,eps,'%.2fs'%(perf_counter()-t0),'cost %.5g max %.4g'%(z['cost'],z['maxpull']),np.round(z['v'][:4],11),
                    '%d steps %d bounds'%(z['steps'],np.count_nonzero(z['active'])),flush=True)
if __name__=='__main__':
    A=argparse.ArgumentParser()
    A.add_argument('names');A.add_argument('out')
    A.add_argument('--ns',default='10,8,12')
    A.add_argument('--Ks',default='20,28,16,24,12,30')
    A.add_argument('--regs',default='1e-6,1e-8,1e-10,1e-12')
    A.add_argument('--mode',default='auto');A.add_argument('--steps',type=int,default=44)
    A.add_argument('--e',type=int,default=3);A.add_argument('--shift',type=float,default=0.)
    A.add_argument('--bound',type=float,default=.0008)
    a=A.parse_args()
    for name in a.names.split(','):
        if loc(name,3,30,93,448,61,9).exists():
            scan(name,a.out,list(map(int,a.ns.split(','))),list(map(int,a.Ks.split(','))),list(map(float,a.regs.split(','))),a.mode,a.e,a.steps,True,a.shift,bound=a.bound)
        else:print('tables missing',name,flush=True)

