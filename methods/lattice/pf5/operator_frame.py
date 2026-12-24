"""An ordinary-only check on the normalization of cylinder matrix elements.

The transfer derivative integrates the inserted field across a finite time
slice. For a real scalar the leading correction to the logarithm of its
matrix element should be even in the energy difference. Measure it using
two cylinder circumferences at precisely the same tensor, keeping the six
perturbations independent. This is a finite-resolution model, not an
identity of the coarse-graining map.
"""
import numpy as np
from ordinary import get,rms

RATIO=np.sqrt(10.)/2


def measure(width2,helix,i,j):
    # The overlap changes under rescaling by (L'/L)^(2-x). Compare with
    # what the measured overlap on the other cylinder actually does.
    x=helix['G'][j,:6]
    v=helix['R'][j,:,:6]
    w=width2['R'][i,:,:6]
    W=np.linalg.solve(w.T,v.T).T/RATIO**(2.-x[:,None])
    align=np.sign(np.diag(W))
    W*=align[:,None]
    d=np.diag(W)
    if np.min(d)<=0: raise ValueError('badly matched overlaps')
    X=(1.-RATIO**(-2))*x*x
    b=-X@np.log(d)/(X@X)
    return dict(b=b,coefficient=-np.log(d)/X,W=W,sign=align,
                rms=rms(np.log(d)+b*X),mix=np.linalg.norm(W-np.diag(d))/np.linalg.norm(W))


def matrices(a,i,b=0.,size=RATIO):
    v=b/size**2
    g=a['G'][i]
    x=g[:6]
    B=np.linalg.inv(a['R'][i,:,:6]*np.exp(-v*x[:,None]**2))
    op=[]
    for j,w in enumerate((np.r_[0.,x],g[6:11],g[11:16])):
        if 'O'+str(j) not in a: break
        M=a['O'+str(j)][i,:,:,:6]
        op.append((M@B)*np.exp(-v*(w[:,None]-w[None,:])**2)[:,:,None])
    return op


def check(tag='gn28'):
    a=get(tag)
    h=get('JH_'+tag)
    for j,n in enumerate(h['i']):
        i=np.flatnonzero(a['n']==n)[0]
        v=measure(a,h,i,j)
        print(tag,n,'b',v['b'],'single-column values',v['coefficient'],
              'error',v['rms'],'mix',v['mix'])
        for b in [0.,v['b']]:
            for z,t,L in [(a,i,1.),(h,j,RATIO)]:
                e=matrices(z,t,b,L)[0][1:,1:]
                d=e-e.transpose(2,1,0)
                print('b',b,'width',L*2,'permutation RMS',rms(d),rms(d[:4,:4,:4]))
                print('C11',e[0,0],e[0,:,0])
                print('C22',e[1,1],e[1,:,1])


if __name__=='__main__':
    import sys
    np.set_printoptions(precision=5,suppress=True,linewidth=150)
    for tag in sys.argv[1:] or ['gn28']: check(tag)
