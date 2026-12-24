"""Check every channel of a table using a fresh block recurrence."""
from scan import *
from conegrid import MatrixGrid
def audit(q,e,degree,k=30,N=93,mp=448,Nh=113,mph=768,H=61,sample=0):
    B=Bank(q,e,k,N,mp,H,degree)
    m=B.m
    h=np.unique(np.r_[B.ext,4.6775744,7.1294246,8.432615,9.409088,11.154,12.741,13.8,14.01,18.3,20.2,21.5,23.,25.,32.,40.1,50.2,54.1])
    F,sc=B.tensors(B.ext,h,m.c)
    p=np.sqrt(h-m.d);ex=np.sqrt(B.ext-m.d)
    E=[];f=Precise(m.c,Nh,m.L,i32(m.recs)-1,mph)
    for l,r in enumerate(m.recs):
        if sample and not ((min(r)==1 and max(r)==e and len(set(r))==2)
                           or (e in r and l%sample==0) or (len(set(r))==1 and max(r)==e)):continue
        T,_=f.subset([l])(B.ext,np.r_[0.,h])
        a,b,c,d=ex[np.array(r)-1]
        fac=np.r_[float(a==b and c==d),scale01(m.c,a,b,p)*scale01(m.c,c,d,p)]
        ref=B.ref[list(map(tuple,m.refx)).index(tuple(sorted(np.array(r)-1)))]
        X=F[l]*fac[:,None]/ref;Y=T[0]*fac[:,None]/ref
        err=np.abs(X-Y)
        stride=5 if m.L%5==0 else (4 if m.L%4==0 else 2)
        print(q,key(r),Nh,mph,'max %.3g diff %.3g at'% (np.max(abs(Y)),err.max()),np.unravel_index(err.argmax(),err.shape),np.round(np.log10(np.max(err.reshape(len(fac),-1,stride),axis=(0,2))+1.e-32),1),flush=True)
        E.append(err)
    print('MAX',np.max(E),np.max(E,axis=(0,1)),flush=True)
if __name__=='__main__':audit(sys.argv[1],*map(int,sys.argv[2:]))

