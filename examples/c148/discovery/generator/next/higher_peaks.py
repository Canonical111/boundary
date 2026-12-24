"""Compare concentrations of *normalized* spectral weight above the
protected levels. Use both parity blocks independently. Compare the same
Gram matrices, which are invariant under sign changes of exchanged fields.
An observed effective rank gives no upper bound on the true multiplicity.
"""
from low_data import *
from scipy.signal import find_peaks
from scipy.optimize import linear_sum_assignment
import itertools
from types import SimpleNamespace
def groups(q,width=.065,thr=1.55,top=23.,sep=.18):
    m,u=Natural.load(q)
    X=m.array(m.pack(u))[:,:,1:]
    phase=np.sign(X[0,0,:3].real*np.array([-1.,-1.,1.]))
    if np.min(abs(phase))==0:phase[:]=1.
    ext=np.r_[phase,np.ones(m.e-3)]
    y=[];lower=q['low']
    grid=np.arange(q['cut']-.24,top+.6,.0025)
    for im in [0,1]:
        signs=1-2*im
        labs=[(i,j) for j in range(1,m.e+1) for i in range(1,j+1-im)]
        sel=(np.arange(m.n)>=lower)&(np.array(q['anti'])==signs)&(u[:m.n]<top+.75)
        h=u[:m.n][sel]
        a=np.array([1. if i==j else np.sqrt(2.) for i,j in labs])
        v=np.stack([(X.imag if im else X.real)[i-1,j-1,sel] for i,j in labs],axis=1)*a
        w=la.norm(v,axis=1)**2
        dens=np.exp(-.5*((grid[:,None]-h[None,:])/width)**2)@w
        pp=find_peaks(dens,height=thr**2,prominence=.30*thr**2)[0]
        breaks=[grid[j+np.argmin(dens[j:k])] for j,k in zip(pp,pp[1:])]
        for j,k in enumerate(pp):
            if grid[k]>top:continue
            t=(np.searchsorted(breaks,h)==j)&(abs(h-grid[k])<sep)
            if not any(t):continue
            V=v[t];H=h[t]
            Z=V*([ext[i-1]*ext[j-1] for i,j in labs])
            k0=3 if im else 6
            common=Z[:,:k0].T@Z[:,:k0]
            vals,E=la.eigh(V.T@V)
            if vals[-1]<thr**2:continue
            components=[]
            for l in np.flatnonzero(vals>=thr**2)[::-1]:
                d=E[:,l]
                d*=np.sign(d[abs(d).argmax()])
                W=(V@d)**2
                cx=H@W/vals[l]
                components.append((float(cx),signs,labs,d*vals[l]**.5/a))
            p=components[0][0]
            y.append(SimpleNamespace(h=p,s=signs,rank=len(components),power=float(vals[-1]),
                second=float(max(0.,vals[-2])/vals[-1]),common=common,parts=components,
                spread=float(np.sqrt((H-p)**2@((V@E[:,-1])**2)/vals[-1]))))
    return sorted(y,key=lambda s:s.h)
def cross(A,B,tol=.13,**kw):
    a=groups(A,**kw);b=groups(B,**kw)
    costs=np.array([[(abs(p.h-q.h) if p.s==q.s else 10.) for q in b] for p in a])
    I,J=linear_sum_assignment(np.minimum(costs,.25))
    mate={i:j for i,j in zip(I,J) if costs[i,j]<tol}
    rows=[]
    for i,x in enumerate(a):
        if i not in mate:continue
        y=b[mate[i]]
        rms=la.norm(x.common-y.common)/max(la.norm(x.common),la.norm(y.common))
        d=dict(c=A['c'],e0=A['e'],e1=B['e'],parity=x.s,h0=x.h,h1=y.h,
                delta=abs(x.h-y.h),rank0=x.rank,rank1=y.rank,rel_gram=rms,
                ratio0=x.second,ratio1=y.second,weight0=x.power,weight1=y.power,
                sd0=x.spread,sd1=y.spread)
        rows.append(d)
    return rows,([x.h for i,x in enumerate(a) if i not in mate],[y.h for j,y in enumerate(b) if j not in mate.values()])
def run(tag='val4',top=19.75,out='higher_peaks'):
    data=[]
    for s in ['11481','11500','11530']:
        q3=readtag('washed'+s)[-1];q4=readtag(tag+s)[-1]
        rows,miss=cross(q3,q4,top=top)
        data+=rows
        print(s,'pairs',len(rows),'unmatched',miss,flush=True)
        for group in [rows[:6],rows[6:]]:
            if group:
                print('h %.4f..%.4f worst dh %.4g gram %.4g ratio %.4g'%(group[0]['h0'],group[-1]['h0'],max(x['delta'] for x in group),
                    max(x['rel_gram'] for x in group),max(max(x['ratio0'],x['ratio1']) for x in group)),flush=True)
    write_table(out,data)
if __name__=='__main__':run(*[t(s) for t,s in zip([str,float,str],sys.argv[1:])])

