"""Annulus diagnostics for the independent, finite-spectrum crossing catalogue.
Reads h and c. The dimensions appear with integer multiplicity one.
No dependence on any OPE data, except in selecting a crossing fit.
"""
from pathlib import Path
import numpy as np,sys,json,math,csv,itertools,time,hashlib
wd=Path(__file__).resolve().parent
gen=wd.parent
ann=wd/'annulus'
sys.path[:0]=[str(gen/'next/annulus'),str(gen),str(gen/'core')]
import open_data as od
import mpedge as mp
import gmpy2 as gm
from brief import certified
from scipy import optimize as opt
from functools import lru_cache
gm.get_context().precision=416
def dump(fn,rows):
    if not rows:return
    p=Path(fn);p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def read(fn):
    with open(fn) as f:return list(csv.DictReader(f))
def fetch(tag):
    if tag=='orbit':return 8/7,od.orbit(),None
    p=ann/'spectra'/(tag+'.json')
    if not p.exists():p=wd/'fits'/(tag+'.json')
    data=p.read_bytes()
    q=json.loads(data)
    # Sorting does not merge degeneracies. All have multiplicity one per slot.
    h=np.sort(np.asarray(q['v'][:q['n']]))
    return q['c'],h,hashlib.sha256(data).hexdigest()
def prefix(tag,n,offset=.05):
    c,h,sha=fetch(tag)
    n=n or len(h)
    if n<len(h) and tag=='orbit':
        while n<len(h) and h[n]==h[n-1]:n+=1
    H=h[n-1]+offset
    if n<len(h):H=min(H,h[n])
    assert n<=len(h) and H>=h[n-1]
    return c,h[:n],H,sha
def extremum(c,h,H,r=16,factors=(9.05,9.7,10.25,10.78)):
    """Find a dual upper bound for the full scalar dimension, conditional
    on a complete open list below H and arbitrary positive weights above.
    The companion quadrature is a finite moment model at the edge.
    """
    best=None
    for factor in factors:
        x=factor*H/r
        try:
            a=mp.one(c,h,x,r,H)
            check=certified(a)
            if not check:continue
            u=mp.result(a)
            if not u['ok']:continue
            u.update(check,fac=factor)
            if best is None or u['bound']<best['bound']:best=u
        except (ValueError,ArithmeticError,OverflowError):pass
    return best
def summary(tag,c,h,H,sha,U,r):
    row=dict(id=tag,c=c,n=len(h),H=H,r=r,ok=int(U is not None),sha256=sha)
    for k in ('bound','g','x','endpoint','fac'):row[k]=U[k] if U else None
    for l in range(5):
        row['D'+str(l+1)]=U['D'][l] if U else None
        row['W'+str(l+1)]=U['weight'][l] if U else None
    return row
def explore(tags,ns='10,13,16',rs='11,16,21',label='trials',offset=.05,part=0,total=1):
    if isinstance(tags,str):tags=tags.split(',')
    if isinstance(ns,str):ns=list(map(int,ns.split(',')))
    if isinstance(rs,str):rs=list(map(int,rs.split(',')))
    rows=[]
    t0=time.perf_counter()
    for tag in tags[part::total]:
        for n in ns:
            c,h,H,sha=prefix(tag,n,offset)
            for r in rs:
                u=extremum(c,h,H,r)
                z=summary(tag,c,h,H,sha,u,r)
                if u:
                    u.update(id=tag,sha256=sha)
                    (ann/f'moments/{label}_{tag}_n{n}_r{r}.json').write_text(json.dumps(u,indent=1))
                rows.append(z)
        z=rows[-1]
        print(tag,round(c,8),z['n'],r, ('gap %.8f g %.7f D2 %.6f D3 %.6f'%(z['bound'],z['g'],z['D2'],z['D3'])) if z['ok'] else 'no dual',
            '%.2fs'%(time.perf_counter()-t0),flush=True)
        dump(ann/f'tables/{label}_{part}.csv',rows)
    return rows
def calibration():
    h=od.orbit();D,W=od.closed_orbit()
    x=np.linspace(2.,40.,200)
    v=od.F(8/7,h,x)
    b=od.closed(x,D,W)
    err=max(abs(v-b))
    print('control',err,'g',W[0]**.5,'closed',np.round(D[:8],7),flush=True)
    assert err<1.e-12
    dump(ann/'tables/orbit_modular.csv',[dict(x=s,opened=t,closed=u,difference=t-u) for s,t,u in zip(x,v,b)])
    dump(ann/'tables/orbit_closed.csv',[dict(delta=u,weight=w) for u,w in zip(D,W)])
    return explore('orbit,solid_orb3n62k17w100f0s303,more_heavy4n102k16w100f0s303','10,13,16,20,24','7,11,16,21','control')
if __name__=='__main__':
    if sys.argv[1]=='control':calibration()
    else:explore(*[f(t) for f,t in zip((str,str,str,str,float,int,int),sys.argv[1:])])

