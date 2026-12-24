"""Higher-rank readout independent of the next tensor fit or correction.

Only the ordinary readout is enabled in the calibration stage.
"""
from pathlib import Path
import argparse
from time import perf_counter as clk
import numpy as np
from cross import CrissCross,coarse,two_sided
from row import Cylinder


def measure(T,k,m=.32,twist=False,even=6,odd=5,spin=0,tol=4e-11):
    s,q,err=two_sided(T,k,m)
    vals,ns,names=[],[],[]
    for p,t,c,name in [(1,False,even+1,'E'),(-1,False,odd,'O'),(1,True,odd,'T')]:
        if (t and not twist) or not c: continue
        H=CrissCross(T,s,q,p,t)
        w=H.solve(c,tol=tol)
        if p==1 and not t:
            vac=w[0]
            w=w[1:]
        names.append(name)
        vals.append(np.log(vac/w)/np.pi)
        if spin:
            names.append('s'+name)
            vals.append(np.log(vac/H.solve(spin,neg=True,tol=tol))/np.pi)
        ns.append(H.calls)
    return dict(fX=.5*np.log(vac),k=len(q),err=err,m=m,calls=np.array(ns),**dict(zip(names,vals)))


def execute(tag,points,k=140,m=.32,stem=None,twist=False,even=6,odd=5,spin=0,tol=4e-11,
            reference=False,kq=None):
    if stem is None:
        stem=('blindX_' if twist else 'X_')+tag
    a=dict(np.load('runs/'+tag+'.npz'))
    out=[]
    tic=clk()
    for i in points:
        j=int(np.flatnonzero(a['n']==i)[0])
        T=coarse(tag,i)
        if reference:
            v=measure(T,k,m=m,twist=twist,even=even,odd=odd,spin=spin,tol=tol)
        else:
            from accelerated import read
            v=read(T,k=k,kq=kq,m=m,twist=twist,count=even,odd=odd,spin=spin,tol=tol)
        f=a['f'][j]
        # The input tensor is normalized. The deferred result has had
        # neither a renormalization nor a filter at the indicated step.
        half=48/np.pi*(f-.5*v['fX'])
        long=np.nan
        if not a.get('shift',np.zeros(len(a['n']),bool))[j]:
            long=32/np.pi*(a['f'][j-1]-(v['fX']+2*a['z'][j])/4)
        g=np.r_[v['E'][:6],v['O'][:5]]
        r=dict(n=i+1,L=2**(1+(i+1)/2),c_half=half,c_last=long,G=g,wall=clk()-tic,**v)
        out.append(r)
        np.savez('runs/'+stem+'.npz',source=tag,**{key:np.stack([b[key] for b in out]) for key in out[0]})
        print(tag,i+1,'k',v['k'],'err',round(v['err'],7),'calls',v['calls'],'wall',round(r['wall'],2),
              'c',round(half,8),round(long,8),'G',g.round(6),flush=True)
    return out


if __name__=='__main__':
    np.set_printoptions(precision=7,suppress=True,linewidth=150)
    ap=argparse.ArgumentParser()
    ap.add_argument('tag')
    ap.add_argument('points',nargs='+',type=int)
    ap.add_argument('--k',type=int,default=144)
    ap.add_argument('--m',type=float,default=.32)
    ap.add_argument('--stem')
    ap.add_argument('--even',type=int,default=6)
    ap.add_argument('--odd',type=int,default=5)
    ap.add_argument('--spin',type=int,default=0)
    ap.add_argument('--kq',type=int)
    ap.add_argument('--reference',action='store_true')
    args=ap.parse_args()
    execute(**vars(args))
