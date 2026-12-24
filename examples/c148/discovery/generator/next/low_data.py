"""Export comparisons in a common primary-sign convention. A spread
is an observed method dependence at fixed c, not a confidence interval.
"""
from challenge4 import *
from newrows import getrow
import csv
delivery=work/'results'
delivery.mkdir(exist_ok=True)
def write_table(stem,data):
    if not data:return
    with (delivery/(stem+'.csv')).open('w',newline='') as fp:
        wr=csv.DictWriter(fp,fieldnames=data[0].keys());wr.writeheader();wr.writerows(data)
def readtag(tag):
    return readrows(fits/(tag+'.jsonl'))
def row32(c):return ladder_row(c,16,32,'full',1e-11)
def cutn(q):return min(16,q.get('low',q.get('nlow',q['n'])))
@lru_cache(maxsize=1)
def refX():
    m,v=Natural.load(row32(1.15))
    return m.array(m.pack(v))[:3,:3,1:]
def payload(q):
    n=cutn(q)
    if n<q['n']:q=trim(q,n)
    m,v=Natural.load(q)
    X=m.pack(v)
    # First three signs are fixed by the 11i coupling convention.
    a=m.array(X)[:3,:3,1:];ref=refX()[:,:,:n]
    s=np.ones(n,dtype=int)
    s[:3]=np.sign(np.real(a[0,0,:3]*ref[0,0,:3].conj())).astype(int)
    a=a*s[:3,None,None]*s[None,:3,None]
    s[3:]=np.sign(np.real((a*ref.conj()).sum(axis=(0,1)))[3:]).astype(int)
    assert np.all(abs(s)==1)
    parity=np.array(q['anti'][:n])
    v[n:]*=np.prod(s[m.indices],axis=1);X[n:]*=np.prod(s[m.indices],axis=1)
    C={};Z={}
    for key0,j in m.keys.items():
        t=key0[:3]
        p=np.prod(parity[np.asarray(t)-1])
        if (len(key0)==3)!=(p==1):
            assert abs(X[j])<1e-10
            continue
        C[t]=v[j];Z[t]=X[j]
    return SimpleNamespace(c=q['c'],n=n,e=m.e,h=v[:n],C=C,X=Z,p=parity,phase=s)
def signed(c,M=32):
    ns=[10,16]+([8] if c==1.15 else [])
    for big in [32,48]:
        if big>M:continue
        for n in ns:
            tag='lad%d_%s_%d'%(big,sub(c),n)
            if not (fits/(tag+'.jsonl')).exists():continue
            for q in readtag(tag):yield dict(q,bank4=big)
def positive(c):
    for t in ['stable','high','full','washed','pos4_','val4']:
        f=t+sub(c)
        if (fits/(f+'.jsonl')).exists():
            d=readtag(f)
            if d:yield d[-1]
def ensemble(c,M):
    for q in signed(c,M):
        if q['K']<24 or q['regularization']>1.1e-10 or q['stage'] not in ['3','pair','full'] or sum(abs(np.array(q['active']))):continue
        yield payload(q)
    for q in positive(c):yield payload(q)
def export(M=32,K=None):
    if K is None:K=M
    def at(c):return payload(ladder_row(c,16,K,'full',1e-11,M==48))
    v=at(1.15)
    others=[at(c) for c in [1.1481,1.153]]
    allfits=list(ensemble(1.15,M))
    print('conditional fits',len(allfits))
    spectra=[]
    for i,x in enumerate(v.h):
        d=dict(i=i+1,parity=int(v.p[i]),h=float(x))
        for k in (8,10,16):
            vals=[abs(t.h[i]-x) for t in allfits if t.n>=k and t.n>i]
            d['max_shift_n_ge_%d'%k]=max(vals)
        d.update(h_at_1p1481=others[0].h[i],h_at_1p153=others[1].h[i])
        spectra.append(d)
    terms=[]
    for t,y in v.C.items():
        i,j,k=t;im=np.prod(v.p[np.asarray(t)-1])<0
        d=dict(i=i,j=j,k=k,component='imag' if im else 'real',C=y,X=v.X[t])
        for r in (8,10,16):
            d['max_shift_C_n_ge_%d'%r]=max(abs(z.C[t]-y) for z in allfits if z.n>=r and t in z.C)
        d.update(C_at_1p1481=others[0].C[t],C_at_1p153=others[1].C[t])
        terms.append(d)
    write_table('dimensions',spectra);write_table('couplings4',terms)
    # Gauge-stable extension through all triples of the first six,
    # including couplings unavailable with four probes.
    p=key_c(1.15)
    u=payload(getrow(p,6,16,'full'))
    f=[payload(getrow(p,6,n,t)) for n in [10,16] for t in ['two','full']]
    v6=[]
    for t,y in u.C.items():
        i,j,k=t
        if k>6:continue
        v6.append(dict(i=i,j=j,k=k,component='real',C6=y,X6=u.X[t],C4=v.C.get(t,''),max_shift_6=max(abs(y-z.C[t]) for z in f)))
    write_table('first_six',v6)
    return spectra,terms
def paired(M=32):
    def measure(A,B,n):
        return max(abs(A.h[:n]-B.h[:n]))
    out=[]
    for c in (1.1481,1.15,1.153):
        data={}
        for q in signed(c,M):
            key0=(q['bank4'],q['n'],q['K'],q['regularization'])
            data.setdefault(key0,{})[q['stage']]=q
        for (bank4,n,K,ep),d in sorted(data.items()):
            if not all(j in d for j in ('3','new','pair','full')):continue
            U,F,R,T=map(lambda k:payload(d[k]),['3','new','pair','full'])
            a=d['pair'];b=d['full']
            z=dict(c=c,N3=d['3']['gridN'],N4=a['gridN'],n=n,K=K,max_order=2*K-1,epsilon=ep,
             h1=T.h[0],h2=T.h[1],h3=T.h[2],h4=T.h[3],delta_h1_4=measure(U,T,4),delta_h1_6=measure(U,T,6),delta_h1_8=measure(U,T,8),
             delta_all=measure(U,T,n),delta_C_1_3=max(abs(y-T.C[k]) for k,y in U.C.items() if k[2]<=3),
             delta_X_1_3=max(abs(y-T.X[k]) for k,y in U.X.items() if k[2]<=3),
             C444_fixed=F.C[4,4,4],C444_pair=R.C[4,4,4],C444_full=T.C[4,4,4],
             projected_hold_before=a['holdscore'],projected_hold_after=b['holdscore'],
             projected_train_before=a['cost'],projected_all_after=b['cost'],ntrain=a['train'],nhold=a['heldrows'],
             train_params=a['nfree'],bounds=sum(map(lambda q:sum(map(abs,q['active'])),d.values())),
             max_extshift=float(max(max(map(abs,q['extshift'])) for q in d.values())))
            out.append(z)
    write_table('probe_convergence',out)
    return out
if __name__=='__main__':
    k=int(sys.argv[1]) if len(sys.argv)>1 else 32
    p=paired(k);s,t=export(k)
    print('paired runs',len(p),'h',len(s),'C',len(t))
    for d in s:print(d['i'],'%.11f'%d['h'],[float('%.3g'%d['max_shift_n_ge_%d'%i]) for i in [8,10,16]])

