from local import *
from scipy.sparse import csc_matrix
import clarabel as cl
import itertools as it
class Local:
    """Two bosonic local generators. A odd under a Z2, B even, A<B.
    A is an odd spin. No lighter nonvacuum fields in their products.
    At A require the mixed product coupling to be the same as AA->B.
    At B purity of the AA,BB product Gram is an independent rank test.
    """
    def __init__(self,c,A,B,N,bits=352):
        self.A=A;self.B=B;self.c=c;self.N=N
        s=localmaps(c,A,A,N,bits);t=localmaps(c,B,B,N,bits);u,v=localmaps(c,A,B,N,bits)
        # AB begins no earlier than A. Drop powers j>B in P.
        u,v=u[:,:B+1],v[:,:B+1]
        l,r=s.shape[1],t.shape[1]
        self.p=p=l+r+B-1
        self.x=x=np.zeros((N+1,p));self.y=y=np.zeros_like(x)
        self.z=z=np.zeros_like(x);self.v=h=np.zeros_like(x)
        x[:,:l]=s
        y[:,0]=t[:,0];y[:,l:l+r-1]=t[:,1:]
        z[:,0]=u[:,0];z[:,l+r-1:]=u[:,1:]
        h[:,0]=v[:,0];h[:,l+r-1:]=v[:,1:]
        self.eq=normrows([h[A]-x[B],h[B],*x[2:B:2],*y[2:B:2],*z[2:B:2]])[1]
        self.pos=normrows([h[A],*h[B+1:]])[1]
    def solve(self,goal=None,extra=(),tol=2e-10):
        p,N=self.p,self.N
        eq=self.eq
        if len(extra):eq=np.vstack((eq,normrows(extra)[1]))
        blocks=[eq,self.pos]
        cones=[cl.ZeroConeT(len(eq)),cl.NonnegativeConeT(len(self.pos))]
        for j in range(self.B,N+1,2):
            x=self.x[j];y=self.y[j];z=self.z[j]
            sx=max(abs(x));sy=max(abs(y))
            a=x/sx;b=y/sy;d=z/np.sqrt(sx*sy)
            blocks.append(np.stack([a+b,a-b,2*d]))
            cones.append(cl.SecondOrderConeT(3))
        X=np.vstack(blocks)
        obj=np.zeros(p-1) if goal is None else goal[1:]/max(1e-40,max(abs(goal[1:])))
        cfg=cl.DefaultSettings();cfg.verbose=False
        cfg.tol_gap_abs=cfg.tol_gap_rel=cfg.tol_feas=tol
        res=cl.DefaultSolver(csc_matrix((p-1,p-1)),obj,csc_matrix(-X[:,1:]),X[:,0].copy(),cones,cfg).solve()
        if 'Solved' not in str(res.status):return None
        return np.r_[1.,res.x]
    def gram(self,t):
        x,y,z,v=np.array([F@t for F in (self.x,self.y,self.z,self.v)])
        return np.stack([x,y,z,v]).T
    def report(self,t):
        if t is None:return None
        G=self.gram(t)
        x,y,z,v=G[self.B]
        xx,yy,zz,vv=G[:-1:2].T
        return dict(x=float(x),y=float(y),z=float(z),rank2=float((x*y-z*z)/max(1.,x*y)),
                    mineig=float(np.min(np.minimum(vv,.5*(xx+yy-np.hypot(xx-yy,2*zz))))),
                    minv=float(np.min(G[:,3])),t=t.tolist())
def scan(N,maxa):
    out=[]
    for A in range(1,maxa+1,2):
        for B in range(A+1,2*A+1,2):
            c='8/7'
            m=Local(c,A,B,N)
            lo=m.solve(m.x[B]);hi=m.solve(-m.x[B]);test=m.solve(m.x[B+2]+m.y[B+2])
            row=dict(a=A,b=B,c=c,N=N,lo=m.report(lo),hi=m.report(hi),test=m.report(test))
            print(A,B,*['-' if q is None else np.round([q['x'],q['y'],q['z'],q['rank2'],q['mineig'],q['minv']],7)
                       for q in [row['lo'],row['hi'],row['test']]],flush=True)
            out.append(row)
    (root/'calibration/local'/f'scan{N}.json').write_text(json.dumps(out))
if __name__=='__main__':scan(*map(int,sys.argv[1:]))
