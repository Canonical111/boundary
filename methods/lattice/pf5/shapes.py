"""Three cylinder circumferences on a single tensor, with no intervening fit.

The squared widths in units of this tensor are 4, 8 and 10. For the last
two use the very same two pair factorizations. A common shift of the bulk
density then cancels. Increasing both pair ranks is a separate check.
"""
from pathlib import Path
from time import perf_counter as clk
import argparse
import numpy as np
from scipy.sparse.linalg import eigsh,LinearOperator
from helix import Helix,channels
from accelerated import Accelerated
from ordinary import get
from cross import coarse


def estimate(T,f2,k=200,kq=320,m=.32,tol=5.e-13):
    P,Q=channels(T,k,kq,m)
    X=Accelerated(T,*P[:2],B=Q)
    H=Helix(T,P,Q)
    rng=np.random.default_rng(42)
    if X.count>22:
        op=LinearOperator((X.count,)*2,dtype=float,matvec=X.mv)
        l=eigsh(op,k=1,which='LA',tol=tol,ncv=11,return_eigenvectors=False,
                v0=rng.standard_normal(X.count))[0]
    else: l=X.solve(1,tol=tol)[0]
    y=H.spectrum(1,tol=tol,which='LR',ncv=14)[0].real
    fx=np.log(l)/4
    fh=np.log(y)/2
    c24=48/np.pi*(f2-fx)
    c25=40/np.pi*(f2-fh)
    c45=240/np.pi*(fx-fh)
    # First-order cancellation of a correction proportional to cos(4 theta)/L^4.
    A=(1/16-.28/100)/(.25-.10)
    B=(-1/64-.28/100)/(.125-.10)
    comb=(A*c45-B*c25)/(A-B)
    return dict(k=len(P[1]),kq=len(Q[1]),err=P[2],errq=Q[2],m=m,f2=f2,fx=fx,fh=fh,
                c24=c24,c25=c25,c45=c45,comb=comb,calls=(X.calls,H.calls))


def run(tag,points,k=200,kq=320,m=.32,stem=None,ranks=None):
    a=get(tag)
    dest=Path('runs')/((stem or 'shapes_'+tag)+'.npz')
    if ranks is None: ranks=[(k,kq)]
    tic=clk()
    rows=[]
    for i in points:
        T=coarse(tag,i)
        f=a['f'][i-1]
        for k,kq in ranks:
            z=estimate(T,f,k,kq,m)
            v=dict(n=i,L=2**(i/2)*np.sqrt(8),**z,wall=clk()-tic)
            rows.append(v)
            np.savez(dest,source=tag,**{j:np.stack([b[j] for b in rows]) for j in v})
            print(tag,i,k,kq,'loss',np.round([z['err'],z['errq']],8),
                  np.round([z['c24'],z['c25'],z['c45'],z['comb']],9),
                  z['calls'],round(v['wall'],2),flush=True)
    return rows


if __name__=='__main__':
    np.set_printoptions(precision=10,suppress=True,linewidth=150)
    ap=argparse.ArgumentParser()
    ap.add_argument('tag')
    ap.add_argument('points',nargs='+',type=int)
    ap.add_argument('--k',type=int,default=200)
    ap.add_argument('--kq',type=int,default=320)
    ap.add_argument('--m',type=float,default=.32)
    ap.add_argument('--stem')
    ap.add_argument('--grid',action='store_true')
    a=vars(ap.parse_args())
    grid=a.pop('grid')
    if grid: a.update(ranks=[(92,144),(128,196),(170,252),(212,320),(260,380),(320,448)])
    run(**a)
