"""Follow the critical surface with local periodic-vacuum corrections.

Start with a fixed set of couplings. At alternating (same-orientation) sizes,
compute the gradient of the two-size vacuum amplitude in six independent
tangents. Use a damped quasi-Newton estimate of the displacement of its
stationary point, and correct the last ring via the six variations of S.
One can inspect both the pre-correction and post-correction spectra.

This is a projected flow. Report it separately from fresh fixed-lattice runs.
The local correction is linearized in the underlying bare coordinates. Even if
the sum of corrections is small it is not an exact fixed microscopic action.
No odd, twisted, or external CFT spectrum is used in the correction.
"""
from pathlib import Path
from time import perf_counter as clk
import argparse
import numpy as np
from loop import Tensor,ring
from model import bonds
from tangent import extrap,chart,add
from impurity import readout,normalize,source,Tangent,diff_ring
from linearized import Variations
from vactune import factor,pair_amplitude
from series import opts


def mix(arrays,Z):
    # Return arrays in the new tangent basis, columns of Z.
    shp=arrays[0].shape
    return (Z.T@np.ascontiguousarray(arrays).reshape(len(arrays),-1)).reshape((-1,)+shp)


def frame(R,x):
    return R*factor(x[:,None])


def source_basis(p,site=8,tails=False):
    R,M,y=chart(p,L=site)
    if not tails: return np.linalg.inv(R)
    from strip import strip
    from model import CHINV
    if np.min(p)<=0: raise ValueError('eight log probes require positive weights')
    T=strip(site)
    w,v=T.solve(bonds(p),7)
    F=T.overlaps(w,v)[1:]@CHINV
    D=np.eye(8)
    D[:6,:6]=np.linalg.inv(R)
    D[:6,6:]=-np.linalg.solve(F[:,:6],F[:,6:])
    return D


def shift(r,dc,gain,cap):
    x=r['G'][:6]
    R=frame(r['R'][:,:6],x)
    pressure=np.linalg.solve(R.T,dc[:6])
    q=pair_amplitude(np.clip(x,.05,1.90))
    # gain is a numerical relaxation rate in each direction
    step=-pressure/(2*q)
    u=step*gain
    if np.max(abs(u))>cap: u=np.clip(u,-cap,cap)
    dz=np.linalg.solve(R,u)
    return u,dz,R,pressure


def basis_change(R,ds,r):
    B=np.linalg.inv(R)
    if len(ds)==6: return B
    # Re-express two more probes in the complement of the six vacuum form
    # factors, preserving both independent perturbations of the last bonds.
    C=-B@frame(r['R'][:,6:],r['G'][:6])
    Z=np.eye(8)
    Z[:6,:6],Z[:6,6:]=B,C
    U=Z[:,6:].T@ds.reshape(8,-1)
    L=np.linalg.cholesky(U@U.T)
    Z[:,6:]=Z[:,6:]@np.linalg.inv(L.T)
    return Z


def apply_ring(s,ds,q,n):
    A=ring(s,True)
    h=np.linalg.norm(A)
    U=Tensor(A/h,q,n)
    dAs,dz=zip(*(normalize(diff_ring(s,d)/h,U.A) for d in ds))
    return U,dAs,np.array(dz)


def record(tag,data,p,D,opt,lin,gain,first,cap):
    np.savez('runs/'+tag+'.npz',p=p,D0=D,opt_keys=list(opt),opt_vals=list(opt.values()),
             lin_keys=list(lin),lin_vals=list(lin.values()),gain=gain,first=first,cap=cap,
             **{k:np.stack([b[k] for b in data]) for k in data[0]})


def run(p,opt,tag,first=10,gain=(.88,.88,.53,.53,.52,.52),D=None,
        lin=None,cap=.006,save=True,verbose=True,interval=2,tails=False,stationary=None):
    assert opt['inside'] and first>=5 and interval>=2
    if D is None: D=source_basis(p,tails=tails)
    if lin is None: lin=dict(steps=6,reg=1e-5,init=True)
    gain=np.broadcast_to(np.asarray(gain),(6,))
    root=Path('runs')/tag
    if save:
        root.mkdir(exist_ok=True,parents=True)
    n=opt['n']
    args={k:v for k,v in opt.items() if k!='n'}
    weight=args['weight']
    usebundle=args.get('exchange') and args.get('packed') and args['chi']>=48
    D0=D.copy()
    T=Tensor.initial(bonds(p))
    dAs=[source(p,v)[0] for v in D.T]
    dUs=None
    dx_tot=np.zeros(6)
    data=[]
    tic=clk()
    last=-1
    print(tag,p,opt,lin,'gain',gain,'first',first,flush=True)
    for i in range(1,n+1):
        U,meta=T.advance(record=True,**args)
        u=np.zeros(6)
        dx=np.zeros(6)
        s=meta['s']
        correction=(i>=first and (i-first)%interval==0)
        if (i-1)<args['exact']:
            V=Tangent(T,U,meta,weight)
            dUs,dz=zip(*(V.apply(dA) for dA in dAs))
            ds=None
            del V
        else:
            V=Variations(T,U,meta,weight,**lin)
            ds=np.stack([V.vary(dA) for dA in dAs])
            del V,dAs,dUs
            if 'ring' in meta:
                if usebundle:
                    from tangentpack import variations
                    dUs,dz=variations(meta['ring'],ds)
                else:
                    dUs,dz=zip(*(meta['ring'].vary(d) for d in ds))
                del meta['ring']
            else:
                dUs,dz=zip(*(normalize(diff_ring(s,d)/np.exp(meta['local']),U.A) for d in ds))
        r=readout(U,dUs,fast=True)
        f,df=r['f'],r['df']
        pre=r['G'].copy()
        c=np.nan
        dc=np.full(D.shape[1],np.nan)
        if i>=3 and (last<0 or i-last>=2):
            c=32/np.pi*(data[-2]['f']-(f+meta['local']+2*data[-1]['z'])/4)
            dc=32/np.pi*(data[-2]['df']-(df+dz+2*data[-1]['dz'])/4)
        dr=0.
        cond=np.nan
        grad=np.zeros(6)*np.nan
        if correction:
            if stationary is None:
                u,delta,R,grad=shift(r,dc,gain,cap)
            else:
                u,delta,R,grad=stationary(i,U,dUs,r,gain,cap)
            cond=np.linalg.cond(R)
            dx=D[:6,:6]@delta
            dx_tot+=dx
            ds0=(delta@ds[:6].reshape(6,-1)).reshape(s.shape)
            dr=np.linalg.norm(ds0)/np.linalg.norm(s)
            s=s+ds0
            if dr>.12 or cond>1.e6 or not np.isfinite(dr):
                raise RuntimeError(f'large move at step {i}, norm {dr}, conditioning {cond}')
            # Re-express all probes in the local measured frame.
            Z=basis_change(R,ds,r)
            D=D@Z
            ds=mix(ds,Z)
            if usebundle:
                from fastring import Ring
                del dUs
                B=Ring(s,T.g,U.g,meta['h'])
                U=B.tensor(i)
                dUs,_=variations(B,ds)
                del B
            elif args.get('packed'):
                from fastring import apply_ring as compact
                U,dUs,_=compact(s,ds,U.g,i,T.g,meta['h'])
            else:
                U,dUs,_=apply_ring(s,ds,U.g,i)
            r=readout(U,dUs,fast=True)
            last=i
        r.update(n=i,L=2**(1+i/2),c=c,dc=dc,z=meta['local'],dz=np.array(dz),
                 loss=meta.get('loss',0.),D=D.copy(),u=u,dx=dx,P=add(p,dx_tot),
                 pre=pre,shift=correction,dr=dr,cond=cond,grad=grad,
                 norms=(dUs.norms if hasattr(dUs,'norms') else [np.linalg.norm(v) for v in dUs]),wall=clk()-tic)
        if save and ds is not None:
            np.savez(root/f's{i:02}.npz',s=s,q=U.g,ds=ds)
        data.append(r)
        record(tag,data,p,D0,opt,lin,gain,first,cap)
        if verbose:
            print(f"{i:2} {r['wall']:6.1f}s c={c:10.7f} {r['loss']:.2g}",
                  r['G'][:6].round(5),r['G'][6:].round(5),flush=True)
            if correction:
                print(' u*1000',np.round(1000*u,4),'rel',round(dr,6),'cond',round(cond,3),
                      'p',r['P'][:6].round(9),flush=True)
        T=U
        dAs=dUs
    return data


def load(tag,i):
    a=np.load(Path('runs')/tag/f's{i:02}.npz')
    return apply_ring(a['s'],a['ds'],a['q'],i)[:2]


def main():
    np.set_printoptions(precision=10,suppress=True,linewidth=170)
    ap=argparse.ArgumentParser()
    ap.add_argument('tag')
    ap.add_argument('--chi',type=int,default=32)
    ap.add_argument('--n',type=int,default=26)
    ap.add_argument('--eps',type=float)
    ap.add_argument('--weight',type=float,default=.4)
    ap.add_argument('--sweeps',type=int,default=24)
    ap.add_argument('--steps',type=int,default=6)
    ap.add_argument('--reg',type=float,default=1e-5)
    ap.add_argument('--first',type=int,default=10)
    ap.add_argument('--gain',type=float,nargs=3,default=[.88,.53,.52])
    ap.add_argument('--maxpass',type=int,default=6)
    ap.add_argument('--fastfilter',action='store_true')
    ap.add_argument('--packed',action='store_true')
    ap.add_argument('--exchange',action='store_true')
    ap.add_argument('--cg',type=int,default=0,help='positive selects Gauss-Newton octagon fit')
    ap.add_argument('--gnreg',type=float,default=4.)
    ap.add_argument('--rate',type=float,default=.95)
    ap.add_argument('--p',type=float,nargs=8)
    a=ap.parse_args()
    p=extrap() if a.p is None else np.array(a.p)
    opt=opts(a.chi,n=a.n,sweeps=a.sweeps,weight=a.weight,eps=a.eps,maxpass=a.maxpass,
             fastfilter=a.fastfilter)
    if a.cg: opt.update(method='gn',cg=a.cg,reg=a.gnreg,rate=a.rate)
    if a.packed: opt.update(packed=True)
    if a.exchange: opt.update(exchange=True)
    run(p,opt,a.tag,first=a.first,gain=np.repeat(a.gain,2),
        lin=dict(steps=a.steps,reg=a.reg,init=True))


if __name__=='__main__':
    main()
