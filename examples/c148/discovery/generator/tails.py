from natural import *
from accurate import Accurate
def theta_tail(m,ext,H=None,N=None,quality=1.,top=48.,mp=False,bits=222,detail=False):
    """Mean heavy contribution above H in primary h. Truncated at top.
    Spectrum h explicitly below H. No doubling of explicit states.
    Unit state: the g factors cancel analytically in the mean.
    """
    if H is None:H=m.H
    if N is None:N=m.N
    d=m.d
    c=m.c
    q=2*np.sqrt(d)
    cut,maxp=np.sqrt(H-d),np.sqrt(top-d)
    P,w=cardy.nodes(cut,maxp,max(3,int(np.ceil(quality*1.6*(maxp-cut)/q))),10)
    wt=cardy.rho0(c,P)*w
    t=np.zeros((len(m.words),m.L))
    fields={}
    for i,w in enumerate(m.words):
        a,b,j,l=w
        for sign,test in [(1,a==l and b==j),(-1,a==b and j==l)]:
            if not test:continue
            u,v=(a-1,b-1) if sign==1 else (a-1,l-1)
            k=tuple(sorted([u,v]))
            if k not in fields:
                p,r=ext[u],ext[v]
                W=wt*scale01(c,np.sqrt(p-d),np.sqrt(r-d),P)**2
                if mp:
                    from accurate import Accurate
                    A=Accurate(c,[p,r,r,p],N,bits)
                    F=A.jets(d+P*P,m.L-1,unit=False,scaled=False)
                    F*=np.sqrt(np.cumprod(np.r_[1.,np.arange(1,m.L)/(np.arange(m.L-1)+max(1.,A.A))]))
                else:F=Kernel(c,N,m.L,[[u,v,v,u]],True)(ext,d+P*P)[0][0]
                fields[k]=W@F
            t[i]+=fields[k]*(1. if sign==1 else -m.sg)
    if detail:return t,fields
    return t
def bench():
    h=np.array([0.,.17,.23,.49,.79,1.1,1.91,2.4,2.9,3.8,4.3,5.4,6.7,8.,9.1,12.,16.2,21.2,31.2,43.2])
    for c in [1.002,1.008,1.026,1.06,1.12,1.19]:
        for ext in [[.23,.7],[.78,1.39],[.29,1.94],[1.41,2.79],[2.43,3.83]]:
            m=Natural(c,2,2,len(h)-1,10,26,dd=True,H=20.)
            ext=np.array(ext)
            wh=np.r_[0.,ext,h[3:]]
            rng=np.random.default_rng(59)
            y=rng.normal(size=m.nx)*2.1;y[:m.n]=wh[1:];v=m.unpack(y)
            from promote import gmpkernel
            F,sc=gmpkernel(m,wh[1:],48,bits=280)
            X,Y=m.amps(m.array(v))
            exact=m.sums(X,Y,F)/sc
            nums=[]
            for N in [16,20,24,28,32,36]:
                f=Kernel(c,N,2*m.K,i32(m.recs)-1,True)(ext,wh)[0]
                r=abs(m.sums(X,Y,f-F)/sc)
                nums.append(' '.join('%2d'%np.clip(np.log10(1.e-20+np.max(r[:,:j])),-17,90) for j in (10,14,18)))
            size=[]
            for H in [15.,20.,25.]:
                t=abs(theta_tail(m,ext,H,N=24)/sc)
                size.append(' '.join('%2d'%np.clip(np.log10(np.max(t[:,:j])+1.e-30),-19,90) for j in (12,18)))
            print(c,ext,' / '.join(nums),' tail ',' / '.join(size),flush=True)
if __name__=='__main__':bench()
