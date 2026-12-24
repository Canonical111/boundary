"""Locate necessary spectral weight in a bounded interval.

Forbid all primary weights in (b,g), with an arbitrary positive matrix
measure on [a,b] and on [g,infinity). If the separating test succeeds a
state is needed in (b,g), conditional on the specified isolated fields
and lower gap a. Multiple disjoint allowed bands are supported as well.
"""
from highergap import *
from bernstein import *
def split_at(X,t):
    """de Casteljau split at an arbitrary parameter in [0,1]."""
    u=np.empty_like(X);v=np.empty_like(X)
    u[0]=X[0];v[-1]=X[-1];w=R(1)-t
    for j in range(1,len(X)):
        X=X[:-1]*w+X[1:]*t
        u[j]=X[0];v[-1-j]=X[-1]
    return u,v
def region(X,a,b):
    if b<1:X=split_at(X,b)[0]
    if a>0:X=split_at(X,a/b)[1]
    return X
def certify_piece(X,depth=22,tol=2.e-10):
    q=[(0.,1.,0,X)]
    minimum=np.inf;levels=0;cells=0
    while q:
        a,b,j,Y=q.pop()
        v=sign_controls(Y)
        worst=float(np.min(v))
        levels=max(levels,j)
        if worst>tol:
            minimum=min(minimum,worst);cells+=1;continue
        if min(v[0],v[-1])<-tol or j>=depth:
            return dict(positive=False,min_control=worst,left=a,right=b,depth=levels,cells=cells)
        l,r=subdivide(Y);h=(a+b)*.5
        q.append((h,b,j+1,r));q.append((a,h,j+1,l))
    return dict(positive=True,min_control=minimum,depth=levels,cells=cells)
def verify_intervals(row,N=None,bits=960,level=22):
    t0=perf_counter()
    if N is None:N=row['N']
    assert row['source']=='unknown' and 'sector' not in row
    y=np.array(row['dual']);gap=row['gap'];bands=row.get('bands',[])
    windows=sorted(list(bands)+[[gap,None]],key=lambda t:t[0])
    fixed=np.asarray(row.get('allowed',[]))
    g=windows[0][0]
    p=np.r_[g+np.array([0.,.001,.013,.21,.76,1.52,2.77]),np.geomspace(g+3.,126.,22),gap]
    h=np.unique(np.r_[fixed,p,np.asarray(bands).ravel()])
    M=MatrixGrid(row['c'],row['ext'],h,row['K'],N,mp=max(row['bits'],352))
    if not np.array_equal(M.mask,row['order']):raise ValueError('incompatible mask')
    M.projection=row.get('projection')
    M.scales();low=M.evaluate(y)
    discrete=low[2][:,np.searchsorted(h,fixed)].min(axis=0).tolist() if len(fixed) else []
    P,D,s=polynomial(M,y,g,bits=bits)
    err,peak=checkpoly(M,y,g,P,D,bits=bits)
    details=[]
    with gm.context(precision=bits):
        X=ctrl(P,s)
        def compact(h):
            if h is None:return R(1)
            t=R(h)-R(g)
            return t/(t+s)
        for a,b in windows:
            W=region(X,compact(a),compact(b))
            v=certify_piece(W,depth=level)
            v.update(start=a,end=b)
            details.append(v)
    end=all(x['positive'] for x in details)
    result=dict(name=row['name'],K=row['K'],N=N,ref=row['N'],ext=row['ext'],gap=gap,bands=bands,bits=bits,c=row['c'],
       positive=end,all_positive=bool(end and min(discrete+[low[0],low[1]])>2.e-12),intervals=details,degree=len(P)-1,
       min_control=min(q['min_control'] for q in details),depth=max(q['depth'] for q in details),cells=sum(q['cells'] for q in details),
       vacuum=low[0],low=low[1],sample_err=err,sample_abs=peak,allowed=fixed.tolist(),discrete=discrete,sec=perf_counter()-t0)
    print(row['name'],'windows',windows,'test',result['all_positive'],'min%.3g err%.3g sec%.1f'%(result['min_control'],err,result['sec']),flush=True)
    return result
def outname(name,K,tag):
    folder=root/'diagnostic'/'windows';folder.mkdir(exist_ok=True,parents=True)
    return folder/f'{name}_{K}_{tag}.jsonl'
def read(name,K,tag):
    f=outname(name,K,tag)
    return list(map(json.loads,open(f))) if f.exists() else []
def build(name,H,labels,low,delta,nextstep,scale=False):
    for j in map(int,labels):
        if j>len(H)-1 or j<3:continue
        start=H[j-1];extra=H[j]
        for window in low:
            a=max(H[j-2]+1.e-7,start-window)
            for d in delta:
                if start-d<=a:continue
                for d2 in nextstep:
                    g=extra-d2
                    if g<=start:continue
                    yield dict(label=j,allowed=H[2:j-1].tolist(),bands=[[float(a),float(start-d)]],gap=float(g),
                               trial=float(start),delta=d,window=window,step=d2)
def run(names='G0A0,large',K=12,N=62,tag='A',labels='3',lower='.5,100',delta='.1,.01,.001',rise='.05,1',n=1411,mp=352,check=0):
    K,N,n,mp,check=map(int,[K,N,n,mp,check])
    val=lambda s:list(map(float,s.split(',')))
    lo,d,s=map(val,[lower,delta,rise])
    for name in names.split(','):
        what,c,H=examples(name)
        f=outname(what,K,tag)
        key0=lambda x:(x['label'],x['delta'],x['step'],x['window'])
        done={key0(x) for x in read(what,K,tag)}
        jobs=[q for q in build(what,H,labels,lo,d,s) if key0(q) not in done]
        if not jobs:continue
        a=min(min(q['allowed']+[q['bands'][0][0]]) for q in jobs)
        env=Envelope(c,H[:2],a,K,N,mp,n)
        for cfg in jobs:
            z=env.solve(cfg['gap'],bands=cfg['bands'],allowed=cfg['allowed'],tight=False,verbose=False,finish=.14)
            z.update(name=what,tag=tag,**cfg)
            print(what,'h%d'%cfg['label'],np.round(cfg['bands'][0],8),round(z['gap'],7),
                 'margin %.3g last%.2g sec%.1f'%(z['margin'],z['steps'][-1]['t'],z['time']),flush=True)
            if check and z['margin']>3.e-9:z['proof']=verify_intervals(z,bits=max(960,N*15))
            with open(f,'a') as fp:print(json.dumps(z,allow_nan=False),file=fp)
def again(name,K,tag,selection,N=0,bits=960):
    rows=read(name,int(K),tag)
    N,bits=int(N),int(bits)
    outfile=outname(name,K,tag+f'_proof{N}_{bits}')
    old={x['index'] for x in read(name,K,tag+f'_proof{N}_{bits}')}
    for i in map(int,selection.split(',')):
        if i in old:continue
        r=rows[i]
        assert r['margin']>1.e-11
        s=verify_intervals(r,N or None,bits)
        with open(outfile,'a') as fp:print(json.dumps(dict(**r,index=i,repeat=s),allow_nan=False),file=fp)
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='verify':again(*sys.argv[2:])
    else:run(*sys.argv[1:])
