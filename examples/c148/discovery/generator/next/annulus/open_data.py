"""Inputs to the *separate* annulus experiment. The only candidate
inputs are c and unweighted primary counts, with multiplicity one for
each apparent level. Never feed an OPE-weighted completion as a trace.
x is inverse temperature in the closed channel, lambda = Delta/2.
"""
from pathlib import Path
from functools import lru_cache
import sys,json,math
import numpy as np
from numpy import pi
import scipy.linalg as la
root=Path(__file__).resolve().parents[2]
work=root/'next'
store=work/'annulus'
fits=work/'fits'
@lru_cache(maxsize=160)
def rows(tag):
    return [json.loads(row) for row in (fits/(tag+'.jsonl')).read_text().splitlines()]
def last(tag):return rows(tag)[-1]
@lru_cache(maxsize=8)
def para(j,m,N=44):
    from orbifold import spectrum
    return np.array([float(w) for w in spectrum(j,m,N=N,vac=(j==0 and m==0))])
@lru_cache(maxsize=6)
def orbit(N=45):
    return np.sort(np.r_[para(0,0,N),para(0,2,N)])[1:]
def closed_orbit(N=22):
    a=[]
    for j in range(3):
        for m in range(3):
            s=2/np.sqrt(35.)*np.sin(np.pi*(2*j+1)/7)
            w=s*(1.+np.cos(8.*pi*m/5))*(1+(m!=0))
            for h in para(j,m,N):
                if h<=N-1.:a.append((h*2,w))
    return np.array(sorted(a)).T
def input10(c,method='high'):
    if c=='orb':return 8/7,orbit()[:10]
    p=fits/(method+str(round(c*1.e4))+'.jsonl')
    if p.exists() and abs(c-last(p.stem)['c'])<1.e-9:return c,np.array(last(p.stem)['v'][:10])
    return c,anchor(c)[:10]
@lru_cache(maxsize=72)
def anchor(c):
    return np.array(json.loads((work/'starts'/('aw%d.json'%round(c*1.e8))).read_text())['v'][:16])
def long(c):
    a=[q for s in 'ABCD' for q in rows('long'+s) if abs(q['c']-c)<1.e-10 and q['K']==40 and q['regularization']==1.e-12]
    if not a:return anchor(c)
    return np.array(min(a,key=lambda q:q['cost'])['v'][:24])
def get(c,n=10,method='high'):
    if c=='orb':return 8/7,orbit()[:n].copy()
    if isinstance(c,str):c=float(c)
    _,h=input10(c,method)
    if n>10:h=np.r_[h,long(c)[10:]]
    if n>len(h):raise ValueError((c,n,len(h)))
    return c,h[:n].copy()
def F(c,h,x):
    x=np.asarray(x,float);a=4*pi*pi/x
    d=(c-1.)/24.
    return np.sqrt(2*pi/x)*np.exp(d*(a-x))*(-np.expm1(-a)+np.exp(-np.outer(a,h)).sum(axis=1).reshape(x.shape))
def closed(x,Delta,w):
    x=np.atleast_1d(x)
    return (np.exp(-np.outer(x,Delta)*.5)@w-w[0]*np.exp(-x))
def reference():
    x=np.linspace(2.,40.,200)
    d,w=closed_orbit()
    h=orbit()
    print('open',h[:20],'closed',np.round(np.stack((d[:12],w[:12])),8),'g',w[0]**.5)
    print('max direct modular difference',np.max(abs(closed(x,d,w)-F(8/7,h,x))))
    assert np.max(abs(closed(x,d,w)-F(8/7,h,x)))<1.e-12
if __name__=='__main__':reference()

