"""Joint spectral continuation diagnostics. The high field positions are
free and all their products are factorized. A low tangent solve precedes
nonlinear correction and the resulting full, positive tensor is exported."""
from quadrature import *
from anchor import *
def anchor_bank(name,K=40,N=115,bits=768,H=72.,degree=1,sub='a'):
    return Bank(f'starts/{sub}'+Path(name).stem+'.json',3,K,N,bits,H,degree)
def inputrec(name,n):
    if name.startswith('G1'):
        q=seeds(n=10)[name]
        # At a known charge, exact positions are available for validation.
        q=dict(q,v=[1.2,3.,3.2,4.,5.,7.2,8.,9.2,10.,10.2]+q['v'][10:])
    elif n>10:q=seeds(pattern='fuse*',n=16)[name]
    else:
        q=seeds(pattern='shift*')[name] if name in seeds(pattern='shift*') else seeds()[name]
    return q
def improve_low(S,high,iters=3,clip=True,verbose=False):
    D=S.D;act=D.active[S.use]
    report=[]
    for j in range(iters):
        raw=S.right+high
        dy=-S.inv@raw
        fac=1.
        if clip:
            mn=np.maximum(np.abs(dy),1.e-40)
            fac=min(1.,np.min(.12/mn),np.min(.06/mn[:D.m.n]))
        z=D.y.copy();z[act]+=dy*fac
        pred=la.norm(raw+S.J@(fac*dy))
        D.y[:]=z;S.setdata()
        report.append([float(la.norm(raw)),float(pred),float(la.norm(S.right+high)),float(la.norm(dy)),float(max(abs(dy))),float(fac)])
        if verbose:print('low',j,' '.join('%.4g'%x for x in report[-1]),flush=True)
        if max(abs(dy))<1.e-7:break
    return report
def prepare(name,e=3,n=16,K=24,reg=1.e-10,base='raw',cut=None,step=1.23,order=6,gridsteps=960,
            weight=1.,low=None,prior=None,gauss=23,merge=.19,slope=1.65,quiet=False,hold=(),bank=None,
            occurrences=4,mode=None,omitted=None):
    t0=perf_counter();B=bank if bank is not None else (Bank(name) if base=='raw' else anchor_bank(name,sub=base))
    if low is None and base!='raw':q=baseline('starts/'+base+Path(name).stem+'.json')
    else:q=inputrec(name,n) if low is None else low
    if cut is None:
        cut={10:12.80,12:14.05,13:14.99,15:15.92,16:16.55}[n]
        if name.startswith('G1'):cut=10.62
        cut=max(q['v'][n-1]+.06,cut)
    S=PSD(B,q,n,K,e,reg=reg,step=step,order=order,cut=cut,hold=hold,mode=mode)
    if occurrences<4:
        omitted=e if omitted is None else omitted
        assert 1<=omitted<=e
        # Delete complete unordered multisets BEFORE the positive
        # initialization. The SVD of each block is entirely local.
        skipped=0
        for I,idx,W in S.blocks:
            mask=[S.b.m.words[S.P.iw[i]].count(omitted)>occurrences for i in I]
            assert all(mask) or not any(mask)
            if mask[0]:
                S.W[I,:]=0.
                W[:]=0.
                skipped+=len(I)
        assert skipped>0
        S.setdata()
    initial=None
    if prior is None:
        F,_,hist=S.iterate(steps=gridsteps,verbose=False)
        initial=hist[-1]
        Y=packed_from_mesh(S,F,merge=merge,minmass=.00003,overlap=.94)
        X=compress_all(Y,gauss,max(21.,cut+3.),slope)
    else:
        X=packed_from_model(S,prior)
        for t in X:t[:,0]=np.clip(t[:,0],S.cut,S.b.basis.hi)
    if weight!=1.:
        norm=la.norm(S.W,axis=1)
        norm[norm==0.]=1.
        S.W*=norm[:,None]**(weight-1)
        S.setdata()
    if not quiet:print('setup',name,e,n,K,'%.2fs'%(perf_counter()-t0),'grid',None if initial is None else initial['loss'],
              'shape',[len(t) for t in X],'cut',cut,'range',max(max(abs(t[:,1:]).ravel()) for t in X),flush=True)
    return S,X,initial
def solve_atoms(name,out,e=3,n=16,K=24,reg=1.e-10,base='raw',steps=120,weight=1.,passes=2,spacing=.056,quiet=False,
                lam=.0008,minlam=1.e-13,fast_gram=False,**opts):
    t0=perf_counter()
    S,X,ini=prepare(name,e,n,K,reg,base,weight=weight,quiet=quiet,**opts)
    p=Packed(S,spacing)
    initial=S.D.y.copy()
    for j in range(passes):
        if j:p.prepare(spacing,ext=S.D.y[:e])
        X,info=p.polish(X,steps,verbose=not quiet,lam=lam,minlam=minlam,goal=1.e-12,fast_gram=fast_gram)
        if info['log']:lam=np.clip(info['log'][-1][3],1.e-9,1.e-3)
        low=improve_low(S,p.forward(X),iters=5,verbose=not quiet)
        z=store_solution(S,X)
        r,wh=p.evaluate(z);dy=S.D.y-initial
        z.update(K=K,N=S.b.full.N,H=S.b.full.H,reg=reg,low=n,cut=S.cut,conditional=info,step=dy.tolist(),actual=float(la.norm(wh)),rms=float(np.mean(r**2)**.5),
                  grid=ini,passid=j,corrections=low,weight=weight,anchor=base,sec=perf_counter()-t0)
        print('pass',j,name,e,n,K,'cost%.8g -> %.8g actual%.8g move%.4g rms%.3g'%(info['init'],info['final'],z['actual'],max(abs(dy)),z['rms']),
              't%.2f'%z['sec'],np.round(dy[:4],11),flush=True)
        z.update(occurrences=opts.get('occurrences',4),omitted=opts.get('omitted',e))
        saverec(out,z)
    return z
if __name__=='__main__':
    a=sys.argv
    for name in a[1].split(','):
        solve_atoms(name,*[t(s) for t,s in zip([str,int,int,int,float,str,int,float,int,float],a[2:])])

