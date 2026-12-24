"""Lift three probes to four. Estimate the extra couplings from rows
with at most two occurrences of 4. Reserve 4444 and the three 444i rows."""
from bring import *
def selected(P,K):
    m=P.b.m
    # Row counts are unchanged by the whitening rotations, which
    # operate only inside a single unordered external multiset.
    masks=[];tags=[]
    for I,A in P.blocks:
        word=m.words[P.iw[I[0]]]
        nw=sum(P.jj[I]<2*K)
        masks.extend([word.count(m.e)]*nw)
        tags.extend([''.join(map(str,sorted(word)))]*nw)
    return np.array(masks),np.array(tags)
def solve(name='G0A0',Ks=(21,27),ns=(10,12),steps=120,reg=(1.e-5,1.e-7,1.e-9,1.e-11),out='quad',testmodes=('frozen','joint','full'),e=4):
    loc='starts/bank'+name+'.json'
    seed=baseline(loc)
    B=Bank(loc,e,bits=672,degree=0)
    for n in ns:
        if n>seed['n']:continue
        cut=settings(name,n)
        mode='orb' if name.startswith('G1') else 'rev'
        m=Natural(B.c,e,e,e+1,max(Ks),B.full.N,True,True,H=B.full.H)
        b=B.restrict(m)
        P=Tail(b,cut)
        continuation={}
        for K in Ks:
            sv=P.spectral(K)
            count,tags=selected(P,K)
            d=Low(b,seed,n,K,mode=mode)
            a=d.m
            frozen=np.r_[np.arange(a.n),np.array([j for t,j in a.keys.items() if t[1]<e])]
            allext=list(range(a.e))
            t0=perf_counter()
            # First fit only linear rows, with all earlier data fixed.
            # Their coefficients can be found by a single least-squares solve.
            W,T=project(P,K,reg[0],sv)
            d.T=T
            r,J=d.raw(d.y[d.active],True)
            new1=np.array([j for j,i in enumerate(d.active) if i>=a.n and a.zerokeys[i-a.n][1]==e and a.zerokeys[i-a.n][0]<e])
            sub=W[count==1]
            L=sub@J[:,new1]
            step=la.lstsq(L,-sub@r,cond=1.e-10)[0]
            print(name,n,K,mode,len(new1),'first',la.norm(sub@r),la.norm(L@step+sub@r),'dx',max(abs(step)),flush=True)
            d.y[d.active[new1]]+=np.clip(step,-7,7)
            for test in testmodes:
                # Continue only the same test across moment orders so
                # reserved products cannot seed a held-out prediction.
                if test in continuation:
                    d.y=continuation[test].copy()
                hold=frozen if test=='frozen' else allext
                rows=count<=2 if test in ['frozen','joint'] else (count<=3 if test=='third' else count<=4)
                for eps in reg:
                    W,T=project(P,K,eps,sv)
                    z=d.solve(W[rows],T,gap=cut,steps=steps,hold=hold,limit=.75,cap=14.)
                    fit=W@d.res
                    vals={t:float(la.norm(fit[tags==t])) for t in np.unique(tags)}
                    v=np.array(z['v']);C=a.array(v)[:,-1,e];X=a.array(d.y)[:,-1,e]
                    z.update(base=name,nlow=n,cut=cut,mode=mode,trial=test,regularization=eps,
                             byword=vals,bycount=[float(la.norm(fit[count==j])) for j in range(5)],
                             raw44=C.real.tolist(),scaled44=X.real.tolist())
                    saverec(out,z)
                    print(name,n,K,test,eps,'%d t%.1f'%(z['steps'],perf_counter()-t0),'cost',np.round(z['bycount'],1),
                          'C',np.round(C.real,8),'X',np.round(X.real,4),'bounds',np.count_nonzero(z['active']),flush=True)
                if z['cost']<1.e3:continuation[test]=d.y.copy()
if __name__=='__main__':
    A=argparse.ArgumentParser()
    A.add_argument('names');A.add_argument('out');A.add_argument('--ns',default='10,12')
    A.add_argument('--Ks',default='20,28');A.add_argument('--steps',type=int,default=80)
    A.add_argument('--regs',default='1e-5,1e-7,1e-9,1e-11')
    A.add_argument('--modes',default='frozen,joint,third,full')
    a=A.parse_args()
    for name in a.names.split(','):
        solve(name,list(map(int,a.Ks.split(','))),list(map(int,a.ns.split(','))),a.steps,list(map(float,a.regs.split(','))),a.out,a.modes.split(','))

