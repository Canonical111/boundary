"""Bounds on a shared squared cubic at given c, h1, h2 and a third gap.

For xi = C_ijk let sigma = +1 for an upper bound or -1 for a lower.
Find y and a >= 0 such that
 B0.y + sigma a target^2 > 0,
 L.y - sigma a E_ii >= 0 and H(h).y >= 0.
Then sigma (xi^2 - target^2) must be negative. A finite relaxation
can preprocess approximate y. Positivity on a half-line is tested
separately, along with the low matrix and vacuum.
"""
from envelope import *
import twogap
def low_test(M,y,i,sigma,target,coef):
    v=float(M.B0@y)
    A=M.L@y
    A[i,i]-=sigma*coef
    z=M.scale_lo
    eig=float(np.linalg.eigvalsh(A/z[:,None]/z)[0])
    return (v+sigma*coef*target**2)/M.norm,eig
class Side:
    def __init__(self,pos,sign,target):
        self.pos=int(pos);self.sign=int(sign);self.target=float(target)
        assert self.sign in (-1,1)
    def augment(self,M,A,b,cones):
        # Add z to the unit-norm ball and require z>=0.
        assert len(M.LS)==1 and len(M.LS[0][0])==len(M.low)
        n=M.size
        s=M.scale_lo[self.pos]**2
        a=self.sign*s*self.target**2/M.norm
        self.factor=fac=1./np.hypot(1.,a)
        self.physical=s*fac
        col=np.zeros(len(b)-n-1)
        col[0]=-a*fac
        # The scalar in the low diagonal is subtracted from the PSD slack.
        col[1+(self.pos+1)*(self.pos+2)//2-1]=self.sign*fac
        row=np.r_[np.zeros(n),-1.,0.][None,:]
        orig=A[n+1:]
        data=sparse.hstack([orig[:,:n],sparse.csc_matrix(col[:,None]),orig[:,-1:]])
        norm=sparse.csc_matrix(np.eye(n+2,n+2,k=-1)*-1.)
        matrix=sparse.vstack([norm,data,sparse.csc_matrix(row)],format='csc')
        P=sparse.csc_matrix((n+2,n+2))
        rhs=np.r_[1.,np.zeros(matrix.shape[0]-1)]
        return P,np.r_[np.zeros(n+1),-1.],matrix,rhs,[cl.SecondOrderConeT(n+2)]+cones[1:]+[cl.NonnegativeConeT(1)]
    def multiplier(self,z):
        self.coef=float(self.physical*z)
    def modified(self,M,y):
        if self.coef<0:return -abs(self.coef),-abs(self.coef)
        return low_test(M,y,self.pos,self.sign,self.target,self.coef)
    def details(self):
        return dict(side=dict(i=self.pos,sigma=self.sign,target=self.target,coef=self.coef))
def validate_side(u,N=None,bits=960):
    s=u['side'];y=np.array(u['dual'])
    g=u['gap']
    if N is None:N=u['N']
    v=verify(u,N=N,bits=bits)
    M=MatrixGrid(u['c'],u['ext'],g+np.arange(12),u['K'],N,mp=352)
    M.scales()
    a,b=low_test(M,y,**s)
    v.update(test_vacuum=float(a),test_low=float(b),test_coef=s['coef'],test_positive=bool(v['positive'] and
        a>1e-12 and b>1e-12 and s['coef']>0))
    return v
def where(name,K,tag):
    folder=root/'diagnostic'/'strength'
    folder.mkdir(exist_ok=True,parents=True)
    return folder/f'{name}_{K}_{tag}.jsonl'
def readall(name,K,tag='A'):
    f=where(name,K,tag)
    return list(map(json.loads,open(f))) if f.exists() else []
def run(ids='10',K=13,N=62,tag='A',which='10',check=1,n=1361,bits=960):
    K,N,check,n,bits=map(int,[K,N,check,n,bits])
    t0=perf_counter()
    for i in map(int,ids):
        name,c,h,lo=DEFAULTS[i];file=where(name,K,tag)
        old={(q['side']['i'],q['side']['sigma']) for q in readall(name,K,tag)}
        q=twogap.read(name,13,'C')[0]
        amp=np.sqrt(np.diag(np.array(q['low'])))
        widths=[.016,.00037,.014,.028] if i==1 else [.011,.00021,.03,.008]
        spec=[(int(u),k) for u in which for k in (1,-1) if (int(u),k) not in old]
        if not spec:continue
        env=Envelope(c,h,lo,K,N,352,n)
        print('prepared %.1fs'%(perf_counter()-t0),name,c,h,K,env.M.low,amp,flush=True)
        for pos,sigma in spec:
            history=[]
            for factor in [1.,2.,4.,8.,16.]:
                side=Side(pos,sigma,amp[pos]*(1.+sigma*factor*widths[pos]))
                u=env.solve(lo,verbose=False,tight=False,min_t=1.e-10,finish=.23,side=side)
                u.update(name=name,offset=0.,tag=tag,center=float(amp[pos]),factor=factor)
                history.append([side.target,u['margin'],u['steps'][-1]['t']])
                print('%.1fs'%(perf_counter()-t0),name,K,pos,sigma,'C %.9g m %.3g/%.3g'%(side.target,u['margin'],u['steps'][-1]['t']),flush=True)
                if u['margin']<5e-10:continue
                if check:
                    u['proof']=validate_side(u,bits=bits)
                    print('vac %.3g low %.3g'%(u['proof']['test_vacuum'],u['proof']['test_low']),
                           'OK',u['proof']['test_positive'],flush=True)
                    if not u['proof']['test_positive']:continue
                break
            u['history']=history
            with open(file,'a') as f:print(json.dumps(u,allow_nan=False),file=f)
if __name__=='__main__':run(*sys.argv[1:])
