"""One more simple even probe. Linear one-occurrence solve, then
quadratic two-occurrence fit. Entire three- and four-occurrence
multisets can be predicted before inclusion."""
from quad import *
import scipy.sparse as sp
def sparse_projector(P,K):
    mask=P.jj<2*K
    rows=[];cols=[];sigs=[];vals=[];tags=[]
    row=0;m=P.b.m
    for I,A in P.blocks:
        J=I[mask[I]]
        U,s,V=la.svd(A[:,mask[I]],full_matrices=False)
        sigs.extend(s)
        ids=np.cumsum(mask)[J]-1
        rows.extend(np.repeat(np.arange(row,row+len(J)),len(J)))
        cols.extend(np.tile(ids,len(J)));vals.extend(V.ravel())
        tags.extend([''.join(map(str,sorted(m.words[P.iw[J[0]]])))]*len(J))
        row+=len(J)
    return sp.csr_matrix((vals,(rows,cols)),shape=(row,row)),np.array(sigs),np.asarray(tags),P.T[:,mask]
def previous(name,e=4,n=10):
    paths='quad672*' if e==4 else f'row{e}*'
    qs=[q for p in (fits).glob(paths+'.jsonl') for q in readrows(p) if q['base']==name and q['n']==n and q['trial'] in ['joint','frozen','two'] and q['regularization']<=1.1e-10 and q['cost']<2000]
    if name.startswith('G1'):qs=[q for q in qs if q['trial'] in ['joint','two']]
    qs.sort(key=lambda q:(q['K'],-q['regularization'],q['trial']=='joint'))
    return qs[-1]
def row(name='G0A0',e=5,n=10,Ks=(16,22,26),regs=(1.e-5,1.e-7,1.e-9,1.e-11),steps=60,out='row5',modes=('frozen','two','full'),bank=None,seed=None,cut=None):
    if bank is None:bank=Bank('starts/bank'+str(e)+Path(name).stem+'.json',e,26,88,800,59.,0)
    if seed is None:seed=lift(previous(name,e-1,n),e,name=='G1A0',e)
    mode='orb' if name.startswith('G1') else 'rev'
    m=Natural(bank.c,e,e,e+1,max(Ks),bank.full.N,True,True,H=bank.full.H)
    b=bank.restrict(m)
    if cut is None:cut=settings(name,n)
    P=Tail(b,cut)
    continuation={}
    for K in Ks:
        Q,s,tags,T=sparse_projector(P,K)
        count=np.array([t.count(str(e)) for t in tags])
        d=Low(b,seed,n,K,mode=mode)
        a=d.m
        t0=perf_counter()
        frozen=np.r_[np.arange(a.n),np.array([j for t,j in a.keys.items() if t[1]<e])]
        d.y[:e]=bank.ext
        d.T=T
        r,J=d.raw(d.y[d.active],True)
        idx1=[j for j,i in enumerate(d.active) if i>=a.n and a.zerokeys[i-a.n][1]==e and a.zerokeys[i-a.n][0]<e]
        W=sp.diags(1./np.hypot(s,regs[0]))@Q
        sub=W[count==1]
        A=sub@J[:,idx1]
        step=la.lstsq(A,-sub@r,cond=1.e-9)[0]
        d.y[d.active[idx1]]+=np.clip(step,-7,7)
        print(name,e,n,K,'linear',len(idx1),la.norm(sub@r),la.norm(A@step+sub@r),'dx',max(abs(step)),flush=True)
        for test in modes:
            if test in continuation:d.y=continuation[test].copy()
            rows=count<=2 if test in ['frozen','two'] else (count<=3 if test=='third' else count<=4)
            hold=frozen if test=='frozen' else list(range(e))
            if test=='frozen':rows&=count>0
            for eps in regs:
                W=sp.diags(1./np.hypot(s,eps))@Q
                z=d.solve(W[rows],T,gap=cut,steps=steps,hold=hold,limit=.75,cap=14.)
                fit=W@d.res
                vals={t:float(la.norm(fit[tags==t])) for t in np.unique(tags)}
                v=np.array(z['v']);C=a.array(v)[:,-1,e];X=a.array(d.y)[:,-1,e]
                z.update(base=name,nlow=n,cut=cut,mode=mode,trial=test,regularization=eps,
                             byword=vals,bycount=[float(la.norm(fit[count==j])) for j in range(5)],
                             rawlast=C.real.tolist(),scaledlast=X.real.tolist())
                saverec(out,z)
                print(name,n,K,test,eps,'%d t%.1f'%(z['steps'],perf_counter()-t0),'cost',np.round(z['bycount'],1),
                          'C',np.round(C.real,8),'X',np.round(X.real,4),'bounds',np.count_nonzero(z['active']),flush=True)
            if z['cost']<2.e3:continuation[test]=d.y.copy()
if __name__=='__main__':
    A=argparse.ArgumentParser()
    A.add_argument('names');A.add_argument('out');A.add_argument('--ns',default='10,12')
    A.add_argument('--Ks',default='16,22,26');A.add_argument('--steps',type=int,default=50)
    A.add_argument('--regs',default='1e-5,1e-7,1e-9,1e-11')
    A.add_argument('--modes',default='frozen,two,full')
    a=A.parse_args()
    for name in a.names.split(','):
        for n in map(int,a.ns.split(',')):
            if name.startswith('G1') and n>10:continue
            row(name,5,n,list(map(int,a.Ks.split(','))),list(map(float,a.regs.split(','))),a.steps,a.out,a.modes.split(','))

