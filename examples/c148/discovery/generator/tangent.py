"""Correct the external weights by a small physical tangent step.

Differentiate the contribution of the WHOLE previous model in the
external labels and charge. Fit a new low-rank light part and a positive
tail to the linearized system. Replay the candidate at the new positions
with no differential approximation. The original high support contributes
to slopes and to proposed quadrature nodes and can be replaced completely.
"""
from lightcone import *
from safechart import Precise
from model import i32
def physical_derivatives(env,q,freedom,eps=1.5e-6):
    M=env.M;e=M.e
    a,u=Natural.load(q)
    m=Natural(M.c,e,e,a.n,M.K,M.N,True,True,H=a.H)
    v=m.from_model(a,u)
    A,B=m.amps(m.array(v))
    alpha=np.r_[M.ext,M.c];step=eps*np.r_[np.ones(e),.10]
    def output(d):
        Z=alpha+d;ext=Z[:-1];c=Z[-1]
        h=np.r_[0.,ext,u[e:a.n]]
        R=Precise(c,M.N,m.L,i32(m.recs)-1,bits=M.mp)
        F=R(ext,h)[0]
        return (m.sums(A,B,F).real/M.scale).ravel()[M.mask]/np.linalg.norm(M.B0)
    E=np.eye(e+1)
    J=[]
    for i in freedom:
        y=E[i]*step[i]
        J.append((output(y)-output(-y))/(2*step[i]))
    return np.array(J).T
class Tilt(LightCone):
    def __init__(self,env,q,indices,axes,*,step=.07,**kw):
        super().__init__(env,q,indices,**kw)
        self.derivatives,self.freedom=axes
        self.reserve=len(self.start)
        self.start=np.r_[self.start,np.zeros(len(self.freedom))]
        self.move=np.r_[self.move,np.where(self.freedom==self.M.e,.18*step,step)]
    def map(self,x):
        r,J=super().map(x)
        r+=self.derivatives@x[self.reserve:]
        J[:,self.reserve:]=self.derivatives
        return r,J
    def save(self,x,U,ids,name,tag,history):
        out=super().save(x,U,ids,name,tag,history)
        shift=np.zeros(self.M.e+1)
        shift[self.freedom]=x[self.reserve:]
        out.update(axes=self.freedom.tolist(),shift=shift.tolist(),slopes=self.derivatives.tolist())
        return out
def replay_solution(z,bits=488,thresh=3e-12,more=3,store_path=None):
    q=factor(z,cap=z['upper']+.01,threshold=thresh,eig=thresh,mp=bits)
    delta=np.asarray(z['shift']);q['c']+=delta[-1]
    q['v'][:len(delta)-1]=(np.array(q['v'][:len(delta)-1])+delta[:-1]).tolist()
    m,u=Natural.load(q)
    r=precise_fit(m,u,K=more,N=m.N+8,bits=bits+40)
    amp=np.linalg.norm(m.array(m.pack(u))[:,:,1:],axis=(0,1))
    seq=u[:m.n][amp>.39]
    q.update(r,visible=seq.tolist(),xnorm=amp.tolist(),maxX=max(abs(m.pack(u)[m.n:])),record=(z['name'],z['tag']),shift=delta.tolist())
    if store_path is not None:store_path.write_text(json.dumps(q,allow_nan=False))
    print('factor',z['name'],z['K'],z['label']-1,z['tag'],m.n,'%.4g/%.4g X%.3g'%(r['fit'],r['extra'],q['maxX']),np.round(seq[:10],8),flush=True)
    return q
def locate(name,tag,K,count):
    d=root/'diagnostic'/'tangent'/f'{name}_{K}_{tag}_l{count}'
    d.mkdir(exist_ok=True,parents=True)
    return d
def get(name,tag,K,count,i='last',result=True):
    path=locate(name,tag,K,count)
    f=sorted(path.glob(('factor_' if result else '')+'solution*.json'))
    return json.loads((f[-1] if i=='last' else f[int(i)]).read_text())
def run(name='G0A0',K=15,N=68,tags='AB',counts='6',wt=1.e-10,top=39.,pattern='.0004,.00006,.000006,.000001',
        n=1633,mp=352,power=.35,rounds=10,verbose=0,eps=1.5e-6,probe=1,e=2,tol=2.e-11,base=''):
    K,N,n,mp,rounds,verbose,probe,e=map(int,[K,N,n,mp,rounds,verbose,probe,e])
    wt,top,power,eps,tol=map(float,[wt,top,power,eps,tol])
    if not base:q=source(name)
    else:
        t,k,ct=base.split('/')
        q=get(name,t,int(k),int(ct))
    m,x=Natural.load(q);sel=np.argsort(x[:m.n])
    assert np.all(sel[:e]==np.arange(e))
    H=x[sel]
    bottom=H[e]-.36
    start=perf_counter();env=Envelope(m.c,H[:e],bottom,K,N,mp,n,limit=max(78.,top+12.),rate=14.)
    print('ready %.1fs'%(perf_counter()-start),name,K,N,H[:7],flush=True)
    full=np.arange(e+1)
    JJ=physical_derivatives(env,q,full,eps)
    print('derivatives %.1fs'%(perf_counter()-start),np.linalg.norm(JJ,axis=0),flush=True)
    for count in map(int,counts):
        for tag in tags.split(',') if ',' in tags else list(tags):
            f=locate(name,tag,K,count)
            gap=H[count]-.30*(H[count]-H[count-1])
            axes=full[:-1] if tag[0] in 'ACEL' else full
            C=Tilt(env,q,(sel[e:count]+1).tolist(),(JJ[:,axes],axes),power=power,tol=tol,gap=gap,upper=top,wt=wt)
            z=C.start
            hist=[]
            print(name,K,tag,'count',count,'env',bottom,'gap',gap,'high',top,'seed',len(C.ids),flush=True)
            for j,t in enumerate(map(float,pattern.split(','))):
                z,U,ids,a=C.step(z,t,rounds=rounds,verbose=verbose,prune=2.2e-10)
                hist.append(a)
                out=C.save(z,U,ids,name,tag,hist)
                out.update(opts=dict(eps=eps,prec=tol,bits=mp,power=power,n=n,base=base))
                (f/f'solution{j:02d}.json').write_text(json.dumps(out,allow_nan=False))
                print(name,K,tag,count,j,'%.2fs'%a['elapsed'],len(ids),'reg%.2g step%.2g raw%.2g lin%.2g full%.2g curv%.2g trace%.2g'%
                    (t,a['norm'],a['absolute'],a['linear'],a['full'],a['curvature'],a['penalty']),
                    'shift',np.round(out['shift'],10),'h',np.round(z[C.pts],9),flush=True)
            if probe:replay_solution(out,bits=max(mp+120,488),store_path=f/f'factor_solution{j:02d}.json')
if __name__=='__main__':run(*sys.argv[1:])
