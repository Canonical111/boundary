"""Follow the critical surface with local periodic-vacuum corrections.

Start with a fixed set of couplings. At alternating (same-orientation) sizes,
compute the gradient of the two-size vacuum amplitude in independent
tangents. Use a damped quasi-Newton estimate of the displacement of its
stationary point, and correct the last ring via the variations of S.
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


def source_basis(p,site=5,tails=False,J=13,D=None):
    from strip import strip
    T=strip(site)
    w,v=T.solve(bonds(p),J+1)
    F=-site**2/(2*np.pi)*T.overlaps(w,v)[1:]
    if D is None: return np.linalg.pinv(F)
    return D@np.linalg.pinv(F@D)

def add(p,x):
    return p*np.exp(x)

def shift(r,dc,gain,cap):
    x=r['G']
    R=frame(r['R'],x)
    pressure=np.linalg.solve(R.T,dc)
    q=pair_amplitude(np.clip(x,.05,1.90))
    # gain is a numerical relaxation rate in each direction
    step=-pressure/(2*q)
    u=step*gain
    if np.max(abs(u))>cap: u=np.clip(u,-cap,cap)
    dz=np.linalg.solve(R,u)
    return u,dz,R,pressure


def basis_change(R,ds,r):
    return np.linalg.inv(R)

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


def run(p,opt,tag,first=10,gain=.8,D=None,
        lin=None,cap=.006,save=True,verbose=True,interval=2,tails=False,stationary=None):
    assert opt['inside'] and first>=4 and interval>=2
    if D is None: D=source_basis(p,tails=tails)
    if lin is None: lin=dict(steps=6,reg=1e-5,init=True)
    J=D.shape[1]
    gain=np.broadcast_to(np.asarray(gain),(J,))
    root=Path('runs')/tag
    if save:
        root.mkdir(exist_ok=True,parents=True)
    n=opt['n']
    args={k:v for k,v in opt.items() if k!='n'}
    weight=args['weight']
    D0=D.copy()
    T=Tensor.initial(bonds(p))
    dAs=[source(p,v)[0] for v in D.T]
    dUs=None
    dx_tot=np.zeros(20)
    data=[]
    tic=clk()
    last=-1
    print(tag,p,opt,lin,'gain',gain,'first',first,flush=True)
    for i in range(1,n+1):
        U,meta=T.advance(record=True,**args)
        u=np.zeros(J)
        dx=np.zeros(20)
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
        grad=np.zeros(J)*np.nan
        if correction:
            if stationary is None:
                u,delta,R,grad=shift(r,dc,gain,cap)
            else:
                u,delta,R,grad=stationary(i,U,dUs,r,gain,cap)
            cond=np.linalg.cond(R)
            dx=D@delta
            dx_tot+=dx
            ds0=(delta@ds.reshape(J,-1)).reshape(s.shape)
            dr=np.linalg.norm(ds0)/np.linalg.norm(s)
            s=s+ds0
            if dr>.12 or cond>1.e6 or not np.isfinite(dr):
                raise RuntimeError(f'large move at step {i}, norm {dr}, conditioning {cond}')
            # Re-express all probes in the local measured frame.
            Z=basis_change(R,ds,r)
            D=D@Z
            ds=mix(ds,Z)
            U,dUs,_=apply_ring(s,ds,U.g,i)
            r=readout(U,dUs,fast=True)
            last=i
        r.update(n=i,L=2**(1+i/2),c=c,dc=dc,z=meta['local'],dz=np.array(dz),
                 loss=meta.get('loss',0.),D=D.copy(),u=u,dx=dx,P=add(p,dx_tot),
                 pre=pre,shift=correction,dr=dr,cond=cond,grad=grad,
                 norms=(dUs.norms if hasattr(dUs,'norms') else [np.linalg.norm(v) for v in dUs]),wall=clk()-tic)
        if save and ds is not None:
            np.savez(root/f's{i:02}.npz',s=s,q=U.g,ds=ds if save==2 else np.empty(0))
        data.append(r)
        record(tag,data,p,D0,opt,lin,gain,first,cap)
        if verbose:
            print(f"{i:2} {r['wall']:6.1f}s c={c:10.7f} {r['loss']:.2g}",
                  r['G'].round(5),flush=True)
            if correction:
                print(' u*1000',np.round(1000*u,4),'rel',round(dr,6),'cond',round(cond,3),
                      'p',np.linalg.norm(dx).round(9),flush=True)
        T=U
        dAs=dUs
    return data


def load(tag,i):
    a=np.load(Path('runs')/tag/f's{i:02}.npz')
    s=a["s"]
    if len(a['ds']): return apply_ring(s,a['ds'],a['q'],i)[:2]
    A=ring(s,True)
    return Tensor(A/np.linalg.norm(A),a['q'],i),None
