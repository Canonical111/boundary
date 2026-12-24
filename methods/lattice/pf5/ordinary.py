"""Analysis of quantities available before measuring the deformed twists."""
from pathlib import Path
import numpy as np
from vactune import factor
from transverse import quotient

NAMES=['E'+str(i+1) for i in range(6)]+['O'+str(i+1) for i in range(5)]


def get(tag):
    with np.load(Path('runs')/(str(tag)+'.npz')) as file: return dict(file)


def frame(a,i):
    g=a['G'][i,:6]
    return a['R'][i,:,:6]*factor(g[:,None])


def response(a,i,levels=None):
    R=frame(a,i)
    return np.linalg.solve(R.T,a['J'][i,:levels,:6].T).T


def matrix_elements(a,i):
    """Elements in the vacuum frame. A time-slice smearing correction is
    used only for the off-diagonal entries. The diagonals equal response()."""
    B=np.linalg.inv(frame(a,i))
    x=a['G'][i]
    e=np.r_[0.,x[:6]]
    rows=[e,x[6:11],x[11:16]]
    return [v[i,:,:,:6]@B*factor(g[:,None]-g[None,:])[:,:,None]
            for j,g in enumerate(rows) if len(g) and (v:=a.get('O'+str(j))) is not None]


def rms(z,**kw): return np.sqrt(np.mean(np.abs(z)**2,**kw))


def primary_growth(a,i,d=2,k=10):
    """Independent estimator using actual tangent transport over a scale
    interval, and singular growth of ten ordinary gap derivatives."""
    B=np.linalg.solve(a['D'][i,:6,:6],a['D'][i-d,:6,:6])
    s=a['L'][i]/a['L'][i-d]
    rate=lambda x: 2.-np.log(np.abs(x))/np.log(s)
    r0,r1=frame(a,i-d),frame(a,i)
    F=r1@B@np.linalg.inv(r0)
    Y0=a['J'][i-d,:k,:6]@np.linalg.inv(r0)
    Y1=a['J'][i,:k,:6]@B@np.linalg.inv(r0)
    J=np.linalg.lstsq(Y0,Y1,rcond=None)[0]
    E=np.linalg.eigvals(J)
    return dict(from_frame=rate(np.diag(F)),from_J=np.sort(rate(E)),
                residual=np.linalg.norm(Y1-Y0@J)/np.linalg.norm(Y1),frame=F,
                complex=np.abs(E.imag).max(),condition=np.linalg.cond(Y0))


def decay(a,d=4,mode='vacuum'):
    J=np.stack([quotient(a,i,mode) for i in range(len(a['n']))])
    s=np.linalg.svd(J,compute_uv=False)
    return dict(n=a['n'][d:],s=s[d:],omega=-2/d*np.log2(s[d:]/s[:-d]))


def original_vac(a):
    f=a['f'].copy()
    if 'shift' in a:
        i=np.flatnonzero(a['shift'])
        f[i]=4*(a['f'][i-2]-(np.pi/32)*a['c'][i])-a['z'][i]-2*a['z'][i-1]
    return f


def endpoint(a,b):
    """Change in final readout from avoiding the last fitted ring.

    Keep the projected perturbation when applied, using its measured effect
    on the regular endpoint. For fixed actions no such adjustment is needed.
    For the central estimator use the change in f at both ends of a doubling.
    """
    n=a['n']
    idx=np.searchsorted(n,b['n'])
    sel=idx<len(n)
    i=idx[sel]
    assert np.all(n[i]==b['n'][sel])
    d=np.full_like(a['f'],np.nan)
    d[i]=b['fX'][sel]-a['z'][i]-original_vac(a)[i]
    valid=np.isfinite(a['c'][i]) & np.isfinite(b['c_last'][sel])
    err=b['c_last'][sel]-a['c'][i]+8/np.pi*d[i]
    if np.any(valid): np.testing.assert_allclose(err[valid],0,atol=2e-12)
    G=np.full_like(a['G'],np.nan)
    G[i]=b['G'][sel]+a['G'][i]-a.get('pre',a['G'])[i]
    y=a['c']+32/np.pi*(np.r_[np.nan,np.nan,d[:-2]]-.25*d)
    return dict(n=n,L=a['L'],c=y,G=G,df=d,dc=y-a['c'],dG=G-a['G'])


def axis_average(y,n,start,end):
    """Average two directions with equal total weight, when both exist."""
    mask=(n>=start)&(n<=end)
    zs=[]
    for p in (0,1):
        m=mask&(n%2==p)&np.isfinite(y.reshape(len(n),-1)).all(1)
        if np.any(m): zs.append(np.mean(y[m],axis=0))
    return np.mean(zs,axis=0) if zs else np.full(y.shape[1:],np.nan)


def stencil(n,start,end,powers=(),tilt=False):
    """Linear intercept estimator in an RG-size window.

    Inputs are the actual half-step indices, including missing estimates.
    Scale columns by their norms. Do not mix or constrain different levels.
    Returns both weights and a diagnostic of extrapolation leverage.
    """
    n=np.asarray(n)
    mask=np.flatnonzero((n>=start)&(n<=end))
    x=n[mask]
    if not len(x): raise ValueError('empty window')
    t=(x-x[0])/2
    terms=[np.ones(len(t))]+[np.exp2(-p*t) for p in powers]
    if tilt and len(np.unique(x%2))>1: terms.append((-1.)**x*np.exp2(-2*t))
    A=np.stack(terms,axis=1)
    if len(A)<A.shape[1]+1: raise ValueError('too few finite sizes')
    d=np.linalg.norm(A,axis=0)
    z=np.linalg.pinv(A/d)/d[:,None]
    w=np.zeros(len(n))
    w[mask]=z[0]
    np.testing.assert_allclose(np.sum(w),1.,atol=2.e-11)
    return w,dict(norm=np.linalg.norm(w),L1=sum(abs(w)),condition=np.linalg.cond(A/d))


def fit(y,n,start,end,powers=(),tilt=False):
    ok=np.isfinite(y.reshape(len(y),-1)).all(1)
    w,diag=stencil(n[ok],start,end,powers,tilt)
    return np.tensordot(w,y[ok],axes=1),diag


def compare_estimates(a,omega=.42,start=10,end=None):
    n=a['n']
    if end is None: end=n[-1]
    row=[]
    for j,p in ((start,(omega,2*omega)),(start+4,(omega,)),(end-8,())):
        xx,d=fit(a['G'],n,j,end,p,True if p else False)
        cc,e=fit(a['c'],n,j,end,p[-1:],False)
        row.append(np.r_[cc,xx])
    return np.stack(row)


def describe(tag):
    a=get(tag)
    print(tag)
    z=compare_estimates(a)
    for r in z: print('regular',r)
    if Path('runs/X_'+tag+'.npz').exists():
        b=get('X_'+tag)
        alt=endpoint(a,b)
        n=b['n']
        end=min(n[-1],a['n'][-1])
        if n[0]<=10 and n[-1]>=22:
            for r in compare_estimates(alt,start=12,end=end): print('delayed',r)
    if 'R' in a:
        for i in np.flatnonzero(a['shift'])[-6::2]:
            m=response(a,i)
            v=primary_growth(a,i)
            print('n',i+1,'neutral norm',np.linalg.norm(m[:6],axis=0).round(4),
                  'growing',v['from_J'].round(4),'err',round(v['residual'],4))


if __name__=='__main__':
    import sys
    np.set_printoptions(precision=6,suppress=True,linewidth=150)
    for tag in sys.argv[1:]: describe(tag)
