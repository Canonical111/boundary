"""Continuum tests on whole intervals of the low cubic direction.

Choose the signs of generators 1 and 2 independently so U=C111,V=C112
are nonnegative. Put r=U/(U+V). On [a,b] the quadratic
 ((1-a)U-aV) (bV-(1-b)U) is nonnegative, also when U=V=0.
One dual scalar subtracts a positive multiple of this quadratic from
the low matrix. Covering [0,1] excludes every physical ratio, without
fixing the low coefficients or dividing by a possibly zero vertex.
"""
from strength import *
from angles import spectrum
def quadrant(M,a,b,pair=(0,1)):
    assert M.e==2 and 0<=a<=b<=1 and pair[0]!=pair[1]
    i,j=pair;I=np.eye(len(M.low))
    x=((1-a)*I[i]-a*I[j])/M.scale_lo
    y=(b*I[j]-(1-b)*I[i])/M.scale_lo
    S=.5*(np.outer(x,y)+np.outer(y,x))
    return S/np.linalg.norm(S)
class Sector:
    def __init__(self,a,b,pair=(0,1)):
        self.a=a;self.b=b;self.pair=tuple(pair)
    def augment(self,M,A,b,cones):
        assert len(M.LS)==1 and len(M.LS[0][0])==len(M.low) and M._basis is None
        n=M.size
        self.S=S=quadrant(M,self.a,self.b,self.pair)
        s=svec(S[...,None])[:,0]
        col=np.zeros(len(b)-n-1)
        col[1:1+len(s)]=s
        row=np.r_[np.zeros(n),-1.,0.][None,:]
        orig=A[n+1:]
        data=sparse.hstack([orig[:,:n],sparse.csc_matrix(col[:,None]),orig[:,-1:]])
        norm=sparse.csc_matrix(np.eye(n+2,n+2,k=-1)*-1.)
        matrix=sparse.vstack([norm,data,sparse.csc_matrix(row)],format='csc')
        P=sparse.csc_matrix((n+2,n+2))
        rhs=np.r_[1.,np.zeros(matrix.shape[0]-1)]
        return P,np.r_[np.zeros(n+1),-1.],matrix,rhs,[cl.SecondOrderConeT(n+2)]+cones[1:]+[cl.NonnegativeConeT(1)]
    def multiplier(self,z):self.coef=float(z)
    def modified(self,M,y):
        if self.coef<0:return -abs(self.coef),-abs(self.coef)
        A=M.lowunit@y-self.coef*self.S
        return float(M.unit0@y),float(np.linalg.eigvalsh(A)[0])
    def details(self):
        return dict(sector=dict(a=self.a,b=self.b,pair=list(self.pair),coef=self.coef))
def validate_sector(u,N=None,bits=960):
    s=u['sector'];y=np.array(u['dual']);g=u['gap']
    if N is None:N=u['N']
    v=verify(u,N=N,bits=bits)
    M=MatrixGrid(u['c'],u['ext'],g+np.arange(12),u['K'],N,mp=352)
    M.scales()
    S=quadrant(M,s['a'],s['b'],s['pair'])
    eig=float(np.linalg.eigvalsh(M.lowunit@y-s['coef']*S)[0])
    v.update(test_low=eig,test_coef=s['coef'],test_positive=bool(v['positive'] and
        min([v['vacuum'],eig]+v.get('discrete',[]))>2e-12 and s['coef']>=0))
    return v
def cover(intervals):
    s=0.
    for a,b in sorted(intervals):
        if a>s:break
        s=max(s,b)
    return float(s)
def folder(name,K,tag):
    f=root/'diagnostic'/'arccone'/f'{name}_{K}_{tag}'
    f.mkdir(exist_ok=True,parents=True)
    return f
def readtree(name,K,tag,gap):
    f=folder(name,K,tag)/f'{gap:.12f}.jsonl'
    return list(map(json.loads,open(f))) if f.exists() else []
def search(env,gap,name,tag,maxd=13,cap=45,threshold=3e-10,ref=.12,pair=(0,1)):
    M=env.M
    file=folder(name,M.K,tag)/f'{gap:.12f}.jsonl'
    old={(r['sector']['a'],r['sector']['b']):r for r in readtree(name,M.K,tag,gap)}
    todo=[(0.,1.,0)]
    accepted=[];stuck=[];it=0
    while todo and it<cap:
        a,b,d=todo.pop();s=Sector(a,b,pair)
        if (a,b) in old:r=old[a,b]
        else:
            r=env.solve(gap,side=s,tight=False,finish=.11,min_t=threshold*.5,verbose=False)
            r.update(name=name,tag=tag,depth=d,ref=ref)
            with open(file,'a') as f:print(json.dumps(r,allow_nan=False),file=f)
        it+=1
        print(name,'%.9f'%gap,d,'%.7f..%.7f'%(a,b),'margin %.3g last %.3g sec %.2f'%(r['margin'],r['steps'][-1]['t'],r['time']),flush=True)
        if r['margin']>threshold:
            accepted.append(r)
        elif d==maxd:
            stuck.append((a,b));break
        else:
            z=.5*(a+b)
            new=[(a,z,d+1),(z,b,d+1)]
            todo.extend(sorted(new,key=lambda t:abs(ref-.5*(t[0]+t[1])),reverse=True))
    done=cover([(q['sector']['a'],q['sector']['b']) for q in accepted])
    result=dict(name=name,K=M.K,N=M.N,gap=gap,tag=tag,threshold=threshold,pair=list(pair),
               covered=done,proposals=len(accepted),count=it,stuck=stuck,unexplored=todo,ref=ref,
               selected=[q['sector'] for q in accepted])
    print('result',name,'%.10f'%gap,'covered %.5f'%done,'proposals',len(accepted),'first pending',stuck,flush=True)
    (file.with_suffix('.json')).write_text(json.dumps(result,allow_nan=False))
    return result,accepted
def recheck(name,K,tag,gap,N=0,bits=960):
    K,N,bits=int(K),int(N),int(bits);gap=float(gap)
    f=folder(name,K,tag)/f'{gap:.12f}.json'
    info=json.loads(f.read_text())
    allrows=readtree(name,K,tag,gap)
    r=[z for z in allrows if z['sector'] in info['selected']]
    assert info['covered']==1. and len(r)==len(info['selected'])
    out=f.with_name(f.stem+f'_proof{N}_{bits}.jsonl')
    done=list(map(json.loads,open(out))) if out.exists() else []
    for z in r:
        if any(u['sector']==z['sector'] for u in done):continue
        z['proof']=validate_sector(z,N=N or None,bits=bits)
        done.append(z)
        with open(out,'a') as fp:print(json.dumps(z,allow_nan=False),file=fp)
        if not z['proof']['test_positive']:break
    end=cover([(u['sector']['a'],u['sector']['b']) for u in done if u['proof']['test_positive']])
    print('verified',name,K,N or info['N'],gap,'covered',end,'rows',len(done),flush=True)
    return end
def run(names='G0A0',K=12,N=60,tag='A',deltas='.0014,.0005,.00025,.0',n=1411,mp=352,maxd=13,cap=45):
    K,N,n,mp,maxd,cap=map(int,[K,N,n,mp,maxd,cap])
    for name in names.split(','):
        c,h,u=spectrum(name)
        env=Envelope(c,h[:2],h[2]+min(0.,min(map(float,deltas.split(',')))),K,N,mp,n)
        ref=float(abs(u[0])/(abs(u[0])+abs(u[1])))
        for d in map(float,deltas.split(',')):
            res,sol=search(env,h[2]+d,name,tag,maxd,cap,ref=ref)
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='verify':recheck(*sys.argv[2:])
    else:run(*sys.argv[1:])
