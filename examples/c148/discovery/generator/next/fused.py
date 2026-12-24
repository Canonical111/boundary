"""Compress measured heavy PSD peaks into additional rank-one primaries.
Use only their positions and dominant vectors as seeds. All positions are
then unfrozen and all allowed low couplings are fitted jointly."""
from psdtail import *
from bring import save_start
def highmodel(q,extra):
    m0,u=Natural.load(q)
    M=m0.n+len(extra);e=m0.e
    m=Natural(m0.c,e,e,M,m0.K,m0.N,True,True,H=m0.H)
    x=m.from_model(m0,u)
    x[m0.n:m.n]=[a for a,r,_,_ in extra]
    y=m.pack(x)
    for t,(a,sign,lab,X) in enumerate(extra,m0.n+1):
        for (i,j),v in zip(lab,X):
            key0=(i,j,t) if sign>0 else (i,j,t,'i')
            y[m.keys[key0]]=v
    return dict(**m.export(m.unpack(y)),sign=q['sign']+[1]*len(extra),anti=q['anti']+[int(t[1]) for t in extra],base=q['base'])
def model(name,base='fine3',n=10,verbose=False):
    a=np.load(work/'psd'/f'{base}_{Path(name).stem}_e3_k24_n{n}.npz')
    q=json.loads(str(a['q']));label=json.loads(str(a['labels']))
    h=a['h']
    dt=(q['c']-1.135)*100
    extra=[]
    edges=[(12.72,14.18-.24*dt,1),(13.00,14.50,-1),(14.18-.24*dt,15.2,1),
           (15.20,15.80-.13*dt,1),(15.80-.13*dt,16.42-.30*dt,1),(16.42-.30*dt,16.94-.18*dt,1)]
    for l,r,sign in edges:
        im=int(sign<0)
        lab=label[im]
        z=a[['Re','Im'][im]]*np.sqrt(2*a['w'][:,None,None])
        x=(h>=l)&(h<r)
        A=z[x].sum(axis=0)
        ev,u=la.eigh(A)
        v=u[:,-1]
        if v[np.argmax(abs(v))]<0:v=-v
        p=float(np.sum(h[x]*np.einsum('iab,a,b->i',z[x],v,v))/ev[-1])
        X=v*np.sqrt(ev[-1])*np.array([1. if i==j else 1./np.sqrt(2.) for i,j in lab])
        if verbose:print('raw',name,p,sign,np.round(X,4),np.round(ev[::-1][:3],4),flush=True)
        extra.append((p,sign,lab,X))
    return highmodel(q,extra)
def fit(name,out,base='fine3',ns=(13,15,16),Ks=(20,28),regs=(1.e-6,1.e-8,1.e-10,1.e-12),steps=120):
    B=Bank(name)
    q0=model(name,base,verbose=True)
    for n in ns:
        q=q0
        cut={12:14.20,13:15.16,14:15.70,15:16.19,16:16.84}[n]
        if n==12:cut-=.18*(q['c']-1.135)*100
        if n==15:cut=max(cut,q['v'][14]+.20)
        if n==16:cut=max(cut,q['v'][15]+.18)
        for k in Ks:
            b=B.restrict(Natural(B.c,3,3,4,k,B.full.N,True,True,H=B.full.H))
            P=Tail(b,cut);sv=P.spectral()
            D=Low(b,q,n,k)
            for reg in regs:
                W=P.projector(k,reg,s0=sv)
                z=D.solve(W,P.T,gap=cut,steps=steps,limit=.65)
                z.update(base=name,nlow=n,cut=cut,mode='rev',regularization=reg)
                saverec(out,z)
                print(name,n,k,reg,'cost%.5g'%z['cost'],'steps',z['steps'],'bounds',sum(abs(np.array(z['active']))),np.round(z['v'][10:n],7),flush=True)
            q=z
if __name__=='__main__':
    for name in sys.argv[1].split(','):fit(name,*sys.argv[2:4])

