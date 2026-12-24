"""Inspect visibility and numerical multiplicity of clustered peaks.

Columns are real vectors consisting of real and imaginary parts of the
FULL ordered X array. For Hermitian primaries only a real orthogonal
rotation of a degenerate subspace is used. At an exactly degenerate
weight a full SVD preserves every tested product. For nearly coincident
weights the chosen center is the diagonal of the projected h operator.
Refit before using such a reduction as a physical model.
"""
from ladder import *
from thirdwave import PICKS,row

def peaks(m,u,lo=0.,hi=1e7,tol=.045,absolute=.48,relative=.060,exclude=0,by=None):
    h=u[:m.n]
    keep=(h>=lo)&(h<hi)
    keep[:exclude]=False
    a=m.array(m.pack(u))[:m.k,:,1:].transpose(2,0,1)
    X=np.ascontiguousarray(a).view(float).reshape(m.n,-1)
    order=np.argsort(h,kind='stable')
    if by is None:by=[0]*m.n
    colors=sorted(set(by))
    results=[]
    for group in colors:
        ids=[int(j) for j in order if keep[j] and by[j]==group]
        while ids:
            end=h[ids[0]]+tol
            pos=np.searchsorted(h[ids],end+1.e-10,side='right')
            sel=ids[:pos];ids=ids[pos:]
            L,s,R=np.linalg.svd(X[sel],full_matrices=False)
            H=h[sel]@L**2
            rank=int(np.sum(s>max(absolute,relative*s[0])))
            results.append(dict(min=min(h[sel]),max=max(h[sel]),indices=sel,h=H.tolist(),sigma=s.tolist(),rank=rank,
                colors=group,rotation=L.tolist(),power=float(s@s),discard=float(s[rank:]@s[rank:])))
    return sorted(results,key=lambda z:z['min'])
def ranks(m,u,lo=4.55,hi=15.65,tol=.045,absolute=.48,relative=.060):
    vals=peaks(m,u,lo,hi,tol,absolute,relative)
    n=sum(v['rank'] for v in vals)
    total=sum(v['power'] for v in vals)
    throw=sum(v['discard'] for v in vals)
    from budget import density
    I=density(m,1,lo,hi)
    S=(total-throw)/(m.k*m.e)
    return dict(nraw=sum(len(v['indices']) for v in vals),nrank=n,count=float(np.sqrt(n/I)),amplitude=float(np.sqrt(n/S)) if S else None,
         energy=S/I,loss=throw/max(total,1.e-20),peaks=vals,tol=tol,absolute=absolute,relative=relative,lo=lo,hi=hi)
def color(m,v,mode):
    if mode=='free':return None
    if mode=='rev':
        s,t=learned(m,v,None,[1]*m.e)
    elif mode=='orb':s,t=learned(m,v,[-1,1,-1],[1,1,1])
    elif mode=='colors':s,t=learned(m,v,[-1,1],[1,1])
    else:raise ValueError(mode)
    return (3*t+s).tolist()
def merge(q,hi=16.,tol=.045,absolute=.48,relative=.06,mode='rev',tag='C'):
    a,v=Natural.load(q)
    keep=peaks(a,v,0.,hi,tol,absolute,relative,exclude=a.e,by=color(a,v,mode))
    t=np.flatnonzero(v[a.e:a.n]>=hi)+a.e
    d=sum(h['rank'] for h in keep)
    n=a.e+d+len(t)
    m=Natural(a.c,a.k,a.e,n,a.K,a.N,imag=a.imag,dd=True,H=a.H)
    y=a.pack(v)
    x=m.from_model(a,y,list(range(1,a.e+1))+[0]*d+list(t+1))
    if n==a.e:return dict(id=q['id']+tag,parent=q['id'],clusters=keep,**m.export(m.unpack(x)))
    cols=[key for key in m.keys if key[2]==m.e+1]
    obs=np.array([[y[a.keys[(*k[:2],j+1,*k[3:])]] for k in cols] for j in range(a.e,a.n)])
    j=m.e
    for z in keep:
        sel=np.array(z['indices'])
        C=np.array(z['rotation']).T@obs[sel-a.e]
        for i in range(z['rank']):
            x[j]=z['h'][i]
            for k,value in zip(cols,C[i]):x[m.keys[(*k[:2],j+1,*k[3:])]]=value
            j+=1
    assert j==n-len(t)
    u=m.unpack(x)
    return dict(id=q['id']+tag,parent=q['id'],clusters=keep,**m.export(u))
def main():
    dataset={q['id']:q for base in ['calibration/sparsefollow','search/ladder','search/triple'] for q in loadset(base)}
    items=['s000_0207A3','s000_0207F3']+[PARENTS[i]+'V1pilot0L3' for i in [1,0]]
    out={}
    for name in items:
        q=dataset[name]
        m,v=Natural.load(q)
        vals=[]
        for tol,absolute,frac in [(.012,.25,.02),(.045,.48,.06),(.095,.82,.09),(.15,1.,.11)]:
            p=ranks(m,v,tol=tol,absolute=absolute,relative=frac)
            vals.append(p)
            print(name,p['nraw'],'->',p['nrank'],'%.3f %.3f power %.3f loss %.3g'%(p['count'],p['amplitude'],p['energy'],p['loss']),np.round([a for z in p['peaks'] for a in z['h'][:z['rank']]],3))
        out[name]=vals
    (root/'diagnostic'/'ranks.json').write_text(json.dumps(out))
if __name__=='__main__':main()

