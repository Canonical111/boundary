"""Independent joint charge / h1 / h2 / h3 Taylor charts.

One center per model. The only spectral input to these kinematic tables
is a coarse numerical estimate of the three external labels. All four
coordinates move independently. No higher labels or coupling data enter
the tables. No charge in the control stencil equals 8/7. Fit on one
symmetric stencil about an offset charge, and verify on new MPFR calls.
"""
from jetbank import *
from levelbank import Balanced
from scipy.special import comb
from itertools import product
import math
settings=(3,24,86,576,56.)
stencil=np.array([0.,1.,-1.,2.,-2.,3.,-3.])
step=np.array([.00040,.00040,.00040,.000014])
def points(degree,dim=4):
    return sorted([i for i in product(range(degree+1),repeat=dim) if sum(i)<=degree],key=lambda t:(sum(t),t))
def params(case):
    if case=='orbit':
        # First two-generator search at the calibration charge. Retain
        # only approximate external dimensions for choosing the chart.
        q=json.loads((root/'delivery/saved_models.json').read_text())['orbit_start']
        c=1.14286
    else:
        from light_charge import readresult,key_c
        a={'branch':1.15,'near':1.1481,'far':1.153}[case]
        q=readresult('lightP[DE]' if a!=1.153 else 'lightP[ABC]',key_c(a))
        c=a+.000003
    return np.r_[np.round(q['v'][:3],4)+np.array([.000037,-.000013,.000049]),c]
def directory(case):
    return tables/('ablate_'+case)
def generate(case,degree=4,part=0,procs=1,reverse=0,center=None,settings=settings,step=step,freeze=(),fast=1):
    e,K,N,bits,H=settings
    stem=directory(case);stem.mkdir(parents=True,exist_ok=True)
    t0=perf_counter();u=params(case) if center is None else np.asarray(center)
    x=u[:e];c=u[-1]
    assert len(u)==len(step)==e+1
    m=Natural(c,e,e,e+1,K,N,True,True,H=H)
    basis=make_basis(c,N,K,H)
    hs=np.r_[0.,basis.x]
    rec=i32(m.recs)-1
    print(case,u,degree,'part',part,procs,flush=True)
    jobs=list(enumerate(k for k in points(degree,e+1) if not any(k[i] for i in freeze)))
    if reverse:jobs=jobs[::-1] if reverse==1 else [(j,k) for j,k in jobs if j<reverse][::-1]
    for j,key0 in jobs:
        if j%procs!=part:continue
        output=stem/f'p{j:03d}.npz'
        if output.exists():continue
        v=stencil[np.array(key0)]
        p=u+step*v
        ids=np.flatnonzero([all(ind in r for ind in np.flatnonzero(v[:e])) for r in rec])
        if len(ids) and fast:
            from fastvalue import values
            F=values(float(p[-1]),N,m.L,rec[ids],bits,p[:e],hs).transpose(1,0,2)
        elif len(ids):
            ker=Precise(float(p[-1]),N,m.L,i32(rec[ids]),bits)
            F=np.empty((len(hs),len(ids),m.L))
            for l in range(len(ids)):F[:,l]=ker.subset([l])(p[:e],hs)[0][0]
        else:F=np.empty((len(hs),0,m.L))
        ref=[]
        if j==0:
            sr=Precise(c,N,m.L,m.ref.assign,bits)
            ref=np.hypot(1.,sr(x[m.refx].mean(axis=-1),[0.])[0][:,0,:])
        assert np.isfinite(F).all()
        tmp=output.with_suffix(f'.{os.getpid()}.npz')
        np.savez(tmp,p=p,v=v,u=u,step=step,ids=ids,hs=hs,F=F,ref=ref,key=key0,spec=settings)
        tmp.replace(output)
        print(case,j,key0,len(ids),'%.2fs'%(perf_counter()-t0),flush=True)
if __name__=='__main__':
    a=sys.argv
    for case in a[1].split(','):generate(case,*map(int,a[2:]))

