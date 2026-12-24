"""Finite cubic length beta tensor from all PF5 affine blocks.
Positions 0,z,1,infinity map to beta indices i,j,k,l with output l first.
"""
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS'):
    os.environ[var]='1'
from itertools import permutations, combinations_with_replacement
from functools import lru_cache
from math import pi, factorial, gamma, prod
import csv
import time
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
from numpy.polynomial.legendre import legvander
from blocks import ordered, select, project, leading, D, U, pf, bar, here

def gl(a,b,n):
    t,w=roots_legendre(n)
    return a+(b-a)*(.5+.5*t),.5*(b-a)*w

def sym(A):
    return sum(A.transpose((0,)+s) for s in permutations((1,2,3)))/6

class Cluster:
    def __init__(self,N=66,R=.35,n=13,nr=10,nt=18):
        self.N,self.R,self.n,self.nr,self.nt=N,R,n,nr,nt
        self.t,wt=gl(0,1,nr)
        self.inv=np.linalg.inv(legvander(2*self.t-1,nr-1).T)
        theta=pi*(np.arange(nt)+.5)/nt
        inner=R*np.sqrt(self.t[:,None])*np.exp(1j*theta)
        outer=[];w=[]
        for lo,hi in [(0,pi/3),(pi/3,pi)]:
            angle,wa=gl(lo,hi,n)
            lim=.5/np.cos(angle) if lo==0 else np.ones(n)
            r,wr=gl(R,lim[:,None],n)
            outer.extend((r*np.exp(1j*angle[:,None])).ravel())
            w.extend((2/pi*wa[:,None]*wr*r).ravel())
        self.measure=np.r_[np.repeat(wt*R*R/nt,nt),w]
        z=np.r_[inner.ravel(),outer]
        self.outer=nr*nt
        self.z=z
        self.u=z/(2-z)
        assert np.max(abs(self.u))<1/np.sqrt(3)+1e-14
        r=abs(z)
        v=abs(1-z)
        self.logs=np.stack([np.log(r),np.log(v),np.log(abs(1+self.u))])
        self.logH=np.array([.5*np.log(1-z.real+r*r),np.zeros_like(r),.25*np.log((1+r**4+v**4)/2)])
        self.powers=np.cumprod(np.vstack((np.ones_like(self.u),np.tile(self.u,(N,1)))),axis=0)

    @lru_cache(None)
    def inner_weights(self,p35):
        # Integrate the remainder (angular average - constant)/t in t=(r/R)^2
        # with weight t^(p/2). Shifted Legendre moments via their product rule.
        p=p35/35
        a=p/2
        assert a>-1
        j=np.arange(1,self.nr)
        moments=np.r_[1.,np.cumprod((a-j+1)/(a+j+1))]/(a+1)
        return self.R**p*(moments@self.inv.T)/self.t

    def integral(self,q,blocks):
        i,j,k,l=q
        a,b,c,d=D[list(q)]
        alpha=round(35*(4-a-b-c+d))/35
        wh=np.exp(-alpha*self.logH)
        h=self.outer
        H=wh[:,:h].reshape(3,self.nr,self.nt)
        # Disconnected terms with no short-distance singularity in this chart.
        dis=np.zeros(len(self.z))
        if i==bar[k] and j==bar[l]:dis+=1.
        if i==bar[l] and j==bar[k]:dis+=np.exp(-2*b*self.logs[1])
        result=-wh@(dis*self.measure)
        for power,b1,e,f in blocks:
            dim35=round(35*(power+a+b))
            p35=round(35*(2+power))
            p=p35/35
            assert abs(2+power-p)<1e-10
            # Divide out the singular leading power on the disk.
            part=abs(f@self.powers[:len(f)])**2*np.exp(b1*self.logs[1]+e*self.logs[2])
            if dim35==0:
                # The identity two-point contraction is removed for all z,
                # leaving the nonconstant terms of the affine vacuum block.
                assert i==bar[j] and k==bar[l] and abs(f[0]**2-1)<1e-10
                part-=f[0]**2
                lead=0.
            else:
                lead=f[0]**2
            avg=(H*part[:h].reshape(self.nr,self.nt)).mean(axis=2)
            result+=(avg-lead)@self.inner_weights(p35)
            if 0<dim35<70:
                # Short-distance counterterm combined with the primary
                # integral BEFORE taking the exact resonance limit.
                result+=2*lead*(np.expm1(p*np.log(self.R))/p if p35 else np.log(self.R))
            elif dim35>=70:
                assert p>0
                result+=2*lead*self.R**p/p
            result+=wh[:,h:]@(part[h:]*self.measure[h:]*np.exp(power*self.logs[0,h:]))
        return result

    def compute(self):
        ordered_terms=np.zeros((3,12,12,12,12))
        check=0.
        start=time.monotonic()
        for seq,q in enumerate(ordered(),1):
            blocks=project(q,select(q)[0],self.N)
            check=max(check,leading(q,blocks))
            i,j,k,l=q
            v=self.integral(q,blocks)
            ordered_terms[:,l,i,j,k]=v
            ordered_terms[:,bar[l],bar[i],bar[j],bar[k]]=v
        assert check<1e-10
        # Convert all four scalar insertions to the real Hermitian basis.
        V=np.einsum('ai,bj,ck,dl,tijkl->tabcd',U,U,U,U,ordered_terms,optimize=True)
        assert np.max(abs(V.imag))<2e-13
        B=np.stack([sym(v.real) for v in V])
        assert np.all(np.isfinite(B))
        print('N,R,n,nr,nt', self.N,self.R,self.n,self.nr,self.nt, 'time',round(time.monotonic()-start,2),
              'max UV OPE error',check, 'largest B',np.max(abs(B[0])),flush=True)
        for v in B:
            print("  X³ -> X, P³ -> P, XPP -> X, PXX -> P, DPP -> B",
                  v[6,6,6,6],v[5,5,5,5],v[6,6,5,5],v[5,5,6,6],v[1,3,5,5],flush=True)
        self.inner_weights.cache_clear()
        return B

def write_csv(B):
    for degree,tensor,name in [(1,np.diag(2-D),'linear'),(2,-pf.C,'quadratic'),(3,B,'cubic')]:
        with (here/(name+'.csv')).open('w',newline='') as h:
            writer=csv.writer(h)
            writer.writerow(['output']+['input'+str(j+1) for j in range(degree)]+['multiplicity','tensor','monomial'])
            for l in range(12):
                for indices in combinations_with_replacement(range(12),degree):
                    value=tensor[(l,)+indices]
                    if abs(value)<1e-13:value=0.
                    mult=factorial(degree)//prod(factorial(indices.count(i)) for i in set(indices))
                    writer.writerow([l+1]+[i+1 for i in indices]+[mult,value,mult*value])

def check(B):
    g=lambda t:gamma(t)/gamma(1-t)
    exact=.08*g(.6)*g(.2)**2-.8
    for v in B:
        assert max(abs(v[1,3,5,5]-exact),abs(v[8,3,5,11]+exact),abs(v[8,5,5,9]+exact))<1e-8
        assert np.max(abs(sym(v)-v))<1e-12
        assert np.max(abs(v[7:,:7,:7,:7]))<1e-12
        assert np.max(abs(v[:7,7:,:7,:7]))<1e-12
        assert np.max(abs(v[7:,:,:,:]-v[7:,:,:,:].transpose(0,2,3,1)))<1e-12
        # Charge rotations map each running field and the beta vector the same way.
        from blocks import charges
        R=(U@np.diag(np.exp(2j*pi*charges/5))@U.conj().T).real
        rot=np.einsum('ai,bj,ck,dl,ijkl->abcd',R,R,R,R,v,optimize=True)
        assert np.max(abs(rot-v))<1e-12

def run():
    base=Cluster().compute()
    fine=Cluster(N=88,R=.42,n=20,nr=14,nt=26).compute()
    check(base);check(fine)
    print('max tensor movement by prescription',np.max(abs(base-fine),axis=(1,2,3,4)))
    assert np.max(abs(base-fine))<1e-6
    np.savez(here/'beta.npz',B=base[0],anchor=base[1],four=base[2],tight=fine[0],
             tight_anchor=fine[1],tight_four=fine[2],C=pf.C,d=D,y=2-D,c=8/7)
    write_csv(base[0])

if __name__=='__main__':
    run()
