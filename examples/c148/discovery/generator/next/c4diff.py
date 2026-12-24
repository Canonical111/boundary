"""High order c-column tests. Re-evaluate the exact physical blocks
at displaced c, holding all h and physical three-point couplings fixed.
Subsequent projection can remove *every* dimension and vertex direction.
"""
from probe_ladder import *
def csfile(c,index,delta=8.e-7):
    return 'starts/c4_%s_%d_%+d.json'%(sub(c),round(delta*1.e10),index)
def source(c):return baseline(file4(c))
def generate(c,indices=(1,-1),delta=8e-7,spec=args4):
    q=source(c)
    for k in indices:
        name=csfile(c,k,delta)
        if not (work/name).exists():
            save_start(Path(name).stem,dict(q,c=q['c']+k*delta))
        produce(name,*spec[:-1],0)
def parse(s):return s if s=='orb' else float(s)
if __name__=='__main__' and sys.argv[1]=='generate':
    for c in map(parse,sys.argv[2].split(',')):generate(c,*[t(s) for t,s in zip([lambda a:list(map(int,a.split(','))),float],sys.argv[3:])])

from ablation import Table,rotation,Coupled
from matched_profile import check_J,fitted
from challenge4 import ladder_row
class LocalBank(Table):
    """At the center use the original external derivatives and a
    symmetric c difference. For local derivatives only. All four h's
    are independent. Evaluate the signed response including its motion.
    """
    def __init__(self,c,e=4,delta=8.e-7,spec=args4,side=0):
        name=file4(c)
        bank=Balanced(name,*spec)
        self.case='D4'+sub(c)
        _,K,N,bits,H,deg=spec
        self.degree=1
        self.m=m=Natural(bank.c,e,e,e+1,K,N,True,True,H=H)
        self.spec=(e,K,N,bits,H)
        b=bank.restrict(m)
        self.hs=bank.grid
        self.basis=bank.basis
        self.u=np.r_[bank.ext[:e],bank.c]
        self.step=np.r_[np.repeat(bank.step,e),delta]
        ix=np.r_[np.zeros((1,e+1),int),np.eye(e+1,dtype=int)]
        self.ix=np.vstack([ix,ix[-1]*2])
        self.points=self.ix.copy();self.points[-1,-1]=-1
        self.coords=self.u+self.points*self.step
        self.inv=np.linalg.inv(rotation(self.points[:,None,:],self.ix))
        self.dex=np.maximum(0,self.ix[:,None,:]-np.eye(e+1,dtype=int))
        iref=np.asarray([list(map(tuple,bank.full.refx)).index(tuple(t)) for t in m.refx])
        self.ref=bank.ref[iref]
        self.coef=bank.coeff[:,b.ids]
        self.off=bank.offset
        F=np.empty((len(self.ix),len(self.hs),len(m.recs),m.L))
        F[:e+1]=b.data.reshape(e+1,len(self.hs),len(m.recs),m.L)
        for j,k in [(e+1,1),(e+2,-1)]:
            if side!=0 and k!=side:continue
            p=Balanced(csfile(c,k,delta),*spec[:-1],0)
            assert np.array_equal(bank.ext,p.ext) and abs((p.c-bank.c)-k*delta)<1.e-14
            mh=Natural(p.c,e,e,e+1,K,N,True,True,H=H)
            bb=p.restrict(mh)
            # Kac interpolation nodes move with c.
            hi=self.hs[1:]
            G=bb.at(hi)[0]
            F[j,0]=p.F[0,0,b.ids]
            F[j,1:]=G*np.exp(self.logw(hi))[:,:,None]
        if side==1:F[e+2]=2*F[0]-F[e+1]
        if side==-1:F[e+1]=2*F[0]-F[e+2]
        F[e+1:]-=F[0]
        F[e+1],F[e+2]=(F[e+1]-F[e+2])*.5,(F[e+1]+F[e+2])*.5
        self.data=F

def summarize(A,x):
    J=A.ev(x,True)
    y=A.r
    h=J[:,-1];a=J[:,:-1]
    d=la.norm(a,axis=0)
    z=la.lstsq(a/d,-h,cond=2.e-13)[0]/d
    G=h+a@z
    vals=check_J(J,A.n)
    vals['4']=check_fixed(J,4)
    return dict(column=float(la.norm(h)),remaining=float(la.norm(G)),fraction=float(la.norm(G)/la.norm(h)),
        slope=z[:A.n].tolist(),naive_dc=float(-(G@y)/(G@G)),score=float(la.norm(y)),fixed_sensitivity=vals,
        score_gradient=float((G@y)/la.norm(y)),dc_per_unit_norm=float(1./la.norm(G)) if la.norm(G)>0 else None)
def check_fixed(J,k):
    a=J[:,k:-1];b=J[:,-1]
    B=a/np.maximum(la.norm(a,axis=0),1e-30)
    return float(la.norm(b+B@la.lstsq(B,-b,cond=2.e-13)[0]))
def local(c,e,ns=(10,),ks=(24,32),eps=(1e-9,1e-10,1e-11,1e-12),tag='dp4',delta=8e-7,nh=165,side=0,table=None):
    T=LocalBank(c,e,delta,side=side) if table is None else table
    for n in ns:
        for K in ks:
            if n>16:
                from profile_high import model,gap
                q0=model(c,e,n);q0['cut']=gap(c,n)
                assert q0['n']==n
            else:q0=ladder_row(c,n,K,'3' if e==3 else 'full',1e-11)
            cut=q0['cut']
            A=Coupled(T,n,K,'rev',cut=cut,nh=nh,seeddata=q0,amp=0,jitter=0,upper=0)
            A.box=np.r_[np.repeat(1.e-6,e),delta]
            x=fitted(A,q0);x[-1]=T.u[-1]
            for ep in eps:
                x,q=A.solve(ep,x,hold=[A.m.nx],steps=55,window=1.5)
                z=summarize(A,x)
                q.update(delta=delta,nh=nh,derivative=z,center=c,side=side,chart_steps=T.step.tolist())
                print(c,e,n,K,ep,'cost%.6g prof%.5g frac%.3g naive%.5g slope%.4g bound%d'%(
                    q['cost'],q['profile'],q['fraction'],z['naive_dc'],z['score_gradient'],sum(np.abs(q['active']))),np.round(z['slope'][:4],5),flush=True)
                saverec(tag,q)
if __name__=='__main__' and sys.argv[1]=='run':
    a=sys.argv
    for c in map(parse,a[2].split(',')):
        for e in map(int,a[3].split(',')):
            local(c,e,*[t(s) for t,s in zip([lambda a:list(map(int,a.split(','))),lambda a:list(map(int,a.split(','))),
                lambda a:list(map(float,a.split(','))),str,float,int,int],a[4:])])

