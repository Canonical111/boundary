"""Small algebra and numerical tests with unrelated synthetic inputs."""
from search import *
from engine import system, direct, row_ids, rms
from blocks import moments, coefficients
from numpy.testing import assert_allclose as close

def artificial(e):
    p=[1]*6+[-1]*3
    L=Layout(e,5,p)
    rng=seed(77777,e)
    v=rng.normal(size=L.nx);v[L.zero]=0.;v[-1]=1.31
    v[:L.n]=1.3+np.arange(L.n)*1.13
    q=L.unpack(v)
    assert np.array_equal(L.vector(q),v)
    return q

def verify(e):
    q=artificial(e)
    U=physical(q);M=U[1:1+e]
    close(U,U.transpose(0,2,1).conj());close(M,M.transpose(1,2,0))
    assert np.allclose(U[-1,0,1]**2,-abs(U[-1,0,1])**2)
    assert U[-1,0,1]*U[-1,1,0]>0
    z=Fit(q,.002,.0005,precision='full')
    m=z.m
    r,J=z.call()
    a,iw,orders=direct(q,N=48,bits=448,independent=True)
    b,_,_=direct(q,N=48,bits=448)
    close(a,b,rtol=1.e-12,atol=2.e-12)
    close(r,a,rtol=1.e-9,atol=1.e-10)
    assert len(a)=={2:35,3:135}[e]
    assert len(m.words)=={2:6,3:21}[e]
    # Check every column of the selected, scaled Jacobian inside this chart.
    errs=[]
    for j in np.flatnonzero(z.active):
        orig=z.x[j];step=2.e-6*max(1.,abs(orig))
        z.x[j]=orig+step;plus=z.call()[0]
        z.x[j]=orig-step;minus=z.call()[0]
        z.x[j]=orig
        fd=(plus-minus)/(2*step)
        errs.append(np.linalg.norm(J[:,j]-fd)/max(1.,np.linalg.norm(fd)))
    assert max(errs)<1.e-5,max(errs)
    print(e,'probes',len(m.words),'words',len(a),'rows, worst scaled column error %.3g'%max(errs))
    best=z.call(30)
    assert best>0 and z.result()['local']<rms(r)
    physical(z.result())
    if e==2:
        assert eligible(q)
        p=promote(q)
        W=physical(p)
        close(W[:len(U),:2,:2],U)
        close(W[1:4],W[1:4].transpose(2,0,1))
        assert np.allclose(W[1,1,2],U[3,0,1])
        for k in [8,9,10]:
            q,g,d=start(3000,k)
            m=Layout(2,q['K'],q['p'])
            assert 0<7*q['K']-(m.zero+1)<=2
    else:
        z.weigh(keep=m.count<=2)
        y=Fit(q,.002,.0005,precision='full')
        y.weigh(keep=m.count<=2)
        close(y.call()[0],r[m.count<=2])
        assert (m.count<=2).sum()==24*5

def checks():
    for e in [2,3]:verify(e)
    # Independent check on descendant coefficients and pair reversal.
    h=F([1.5,2.1,3.8]);x=F([1.3,1.9,2.25,2.55])
    a=coefficients(1.3,x,h,30,448)
    b=coefficients(1.3,x[[1,0,2,3]],h,30,448,False)
    close(a,b*((-1.)**np.arange(31)),atol=1.e-12,rtol=1.e-12)
    close(a[:,0],np.ones(3))
    assert np.max(abs(a[:,1]))>.001
    print('All checks passed.')

if __name__=='__main__':checks()
