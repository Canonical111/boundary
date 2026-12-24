"""Learn support from just the first three external estimates and their
products. No use of any proposed higher h, coupling or internal symmetry.
Resolve the remainder by a positive measure, then read out peaks.
"""
from ablation import *
from light_positive import PSD, packed_from_mesh, compress_all, store_solution, Packed, improve_low
from jetbank import derivs, power
from fused import highmodel
class AtCenter(Balanced):
    def __init__(self,T):
        m=self.full=T.m
        self.ext=T.u[:3];self.c=m.c;self.base=self
        self.step=step[0];self.rad=step[:3]
        self.crad=0.;self.ref=T.ref
        self.grid=T.hs;self.powers=power(m,self.ext)
        self.basis=T.basis;self.offset=T.off;self.coeff=T.coef
        self.d=derivs(3,T.degree);self.degree=T.degree
        ind=[np.flatnonzero(np.all(T.ix==np.bincount(list(s),minlength=4),axis=1))[0] for s in self.d]
        self.F=T.data[ind]
        self.restrict_inplace(m)
def shortseed(t,K,noise=.008,seed=617):
    m,_,y,sign,anti=commonseed(t,3,K,amp=noise,seed=seed,jitter=0.)
    return dict(**m.export(m.unpack(y[:-1])),sign=sign,anti=anti,base=t.case)
def show(X,k=22,limit=1.):
    lines=[]
    for im,f in enumerate(X):
        for x in f:
            a=la.norm(x[1:])
            if a>limit:lines.append((x[0],('+' if not im else '-')+'%.2f'%a))
    return ' '.join('%.4f%s'%p for p in sorted(lines)[:k])
def estimate(case,degree=2,K=22,ep=1.e-8,grid=1800,steps=155,passes=2,power=1.,seed=617,noise=.008,cutshift=.25,out='mesh3'):
    tic=perf_counter();T=Table(case,degree);B=AtCenter(T)
    q=shortseed(T,K,noise,seed)
    cut=round(T.u[2],1)+cutshift
    S=PSD(B,q,3,K,3,ep,cut=cut,step=.95,order=8,mode='rev')
    F,_,hist=S.iterate(steps=grid)
    X=packed_from_mesh(S,F,merge=.14,minmass=.00008,overlap=.94)
    print(case,ep,'mesh',hist[-1]['loss'],show(X),flush=True)
    X=compress_all(X,17,17.,1.4)
    if power!=1.:
        norm=la.norm(S.W,axis=1)
        S.W*=norm[:,None]**(power-1)
        S.setdata()
    for j in range(passes+1):
        p=Packed(S,.043)
        if j:X,info=p.polish(X,steps,verbose=False,lam=.00026,goal=1.e-9)
        stat=improve_low(S,p.forward(X),iters=7)
        z=store_solution(S,X)
        r,wh=p.evaluate(z)
        z.update(phase=j,initial=q,cut=cut,ep=ep,noise=noise,seed=seed,degree=degree,grid=grid,
                 actual=la.norm(wh),rms=la.norm(r)/len(r)**.5,stat=stat)
        saverec(out,z)
        print(case,j,ep,'time%.2f norm%.4g shift'%(perf_counter()-tic,la.norm(wh)),np.round(S.D.y[:3]-T.u[:3],7),show(X,18),flush=True)
        if max(abs(S.D.y[:3]-T.u[:3]))>.0015:break
    return z
if __name__=='__main__':
    a=sys.argv
    for case in a[1].split(','):
        for ep in map(float,a[4].split(',')):
            estimate(case,int(a[2]),int(a[3]),ep,*[t(s) for t,s in zip([int,int,int,float,int,float,float,str],a[5:])])

