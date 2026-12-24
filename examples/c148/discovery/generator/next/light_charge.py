"""Only the light spectrum and c. No individual states are specified in
the high part. The shared Gram response there is integrated out with
a covariance derived from the averaged products, which is an assumption.

The coordinates are c and independent additive offsets from a co-moving
origin for each and every light h and allowed X. At each anchor evaluate
the full nonlinear residual and Jacobian at the current offsets. Interpolate
the residual in c, then differentiate it, including the moving origin. A
symmetric whitening map makes the residual directions consistent. Excluding
a center tests this interpolation. All scores need independent checks on
the actual kernels, especially if c is only weakly constrained.
"""
from levelset import *
from levelbank import Balanced
import scipy.sparse as sp
from types import SimpleNamespace
def get(c,k=40):
    if isinstance(c,str) and (c.startswith('G') or c.startswith('starts/')):
        # Use the ten original lineage slots throughout the local control
        # scan. There are extra small supports in the exported warm start.
        q=trim(dict(baseline(c),base=c),10)
        return Balanced(c,3,30,93,448,61.,2),q
    name=key_c(c)
    filename='starts/a'+Path(name).name
    return Balanced(filename,3,40,115,768,72.,1),baseline(filename)
def smallcut(n):
    return {3:6.5,4:7.6,5:8.61,6:9.55,7:10.73,8:11.41,10:12.70,12:13.97,16:16.55}[n]
def preparation(c,n,K,e,cut,reg,mode,ref=None,power=1.,freeze_weight=None,steps=62,cap=20.,reps=None,source=None):
    if source is None:A,q=get(c)
    else:A,q=source
    m=Natural(A.c,e,e,e+1,K,A.full.N,True,True,H=A.full.H)
    B=A.restrict(m)
    P=Tail(B,cut)
    z=Low(B,q,n,K,mode=mode)
    a=dict(**z.m.export(z.x),anti=z.anti.tolist(),sign=z.sign.tolist(),base=q.get('base',''))
    if ref is not None:
        a=align(a,ref)
        z=Low(B,a,n,K,mode=mode)
    sv=P.spectral()
    s,V=sv
    if freeze_weight is None:
        W=sp.csr_matrix(V.T@((1./np.hypot(s,reg)**power)[:,None]*V))
    else:W=freeze_weight
    if reps is None:reps=[1.e-7,1.e-9,reg] if reg<1.e-9 else [1.e-6,reg]
    for ep in reps:
        U=W if ep==reg else sp.csr_matrix(P.projector(K,ep,s0=sv))
        v=z.solve(U,P.T,steps=steps,cap=cap,bound=.00015,limit=.36,gap=cut)
    # Only the kinematic pieces needed by z.raw are retained.
    z.chart.base=None
    z.chart.F=None
    z.B=None
    out=SimpleNamespace(c=A.c,q=a,off=z.y.copy(),active=z.active.copy(),anchor=z.y[z.active].copy(),d=z,
            W=W,n=n,e=e,K=K,reg=reg,cut=cut,mode=mode,score=float(la.norm(W@z.res)),fit=v,
            support=P.iw,orders=P.jj,words=m.words,name=q.get('base',''))
    return out
class Local:
    def __init__(self,anchors,keep=None,mixmode='bary',lo=None,hi=None):
        self.nodes=anchors
        f=anchors[0];self.f=f
        self.c=np.array([a.c for a in anchors])
        self.origin=np.array([a.off for a in anchors])
        for a in anchors:
            assert np.array_equal(a.active,f.active) and np.array_equal(a.d.anti,f.d.anti)
        self.lo=min(self.c) if lo is None else lo
        self.hi=max(self.c) if hi is None else hi
        self.keep=slice(None) if keep is None else keep
        E=np.eye(len(self.c))
        if mixmode=='bary':self.mix=BarycentricInterpolator(self.c,E,rng=610)
        else:
            from scipy.interpolate import CubicSpline
            obj=CubicSpline(self.c,E,axis=0)
            self.mix=SimpleNamespace()
            self.mix=lambda c:obj(c)
            self.mix.derivative=lambda c:obj(c,1)
        self.fx=None
    def evalnodes(self,y,grad=False):
        if self.fx is not None and np.array_equal(y,self.fx) and (not grad or self.J is not None):
            return self.R,self.J
        self.fx=y.copy()
        rs=[];js=[]
        for a in self.nodes:
            r,J=a.d.raw(a.anchor+y,grad)
            rs.append((a.W@r)[self.keep])
            if grad:js.append((a.W@J)[self.keep])
        self.R=np.array(rs)
        self.J=np.array(js) if grad else None
        return self.R,self.J
    def fun(self,x,jac=False):
        c=x[0];w=self.mix(c)
        r,J=self.evalnodes(x[1:],jac)
        if not jac:return w@r
        dc=self.mix.derivative(c)@r
        return np.column_stack([dc,(w@J.reshape(len(J),-1)).reshape(J.shape[1:])])
    def at(self,x):
        f=self.f
        m=Natural(float(x[0]),f.e,f.e,f.n,f.K,f.d.m.N,True,True,H=f.d.m.H)
        y=self.mix(x[0])@self.origin
        y[f.active]+=x[1:]
        return dict(**m.export(m.unpack(y)),anti=f.d.anti.tolist(),sign=f.d.sign.tolist(),regularization=f.reg,cut=f.cut,
                  mode=f.mode,delta=x[1:].tolist(),nodes=self.c.tolist())
    def solve(self,c,steps=52,offset=None,check=False):
        f=self.f
        if offset is None:offset=np.zeros(len(f.active))
        x=np.r_[c,offset]
        initial=la.norm(self.fun(x))
        hi=np.full(len(x),.90)
        hi[1:1+f.n]=.16;hi[1:1+f.e]=5.e-5
        lo=-hi;lo[0]=self.lo;hi[0]=self.hi
        fn=partial(self.fun,jac=True)
        if check:
            u=self.fun(x);J=fn(x)
            h=5.e-9
            a=x.copy();b=x.copy();a[0]+=h;b[0]-=h
            print('derivative c',la.norm((self.fun(a)-self.fun(b))/(2*h)-J[:,0])/la.norm(J[:,0]),flush=True)
        R=least_squares(self.fun,x,jac=fn,x_scale='jac',max_nfev=steps,bounds=(lo,hi),ftol=1.e-12,gtol=1.e-13,xtol=5.e-15)
        q=self.at(R.x)
        J=R.jac
        Q,D,s=project(J[:,1:])
        t=J[:,0]-Q@(Q.T@J[:,0])
        b=-(D@J[:,0])
        slope=self.mix.derivative(R.x[0])@self.origin
        slope[f.active]+=b
        q.update(initial=c,initialcost=initial,cost=la.norm(R.fun),steps=R.nfev,active=R.active_mask.tolist(),slope=slope.tolist(),
            charge_norm=la.norm(t),max_ext=max(abs(R.x[1:1+f.e])),max_move=max(abs(R.x[1:])),directcost=[a.score for a in self.nodes])
        return q
    def profile(self,c,steps=12):
        z=np.zeros(len(self.f.active))
        for _ in range(steps):
            x=np.r_[c,z];r=self.fun(x)
            J=self.fun(x,True)[:,1:]
            d=la.lstsq(J,-r,cond=2.e-14)[0]
            if la.norm(d)<5.e-12:break
            if la.norm(d)>.5:break
            if la.norm(self.fun(np.r_[c,z+d]))>la.norm(r):break
            z+=d
        return float(la.norm(self.fun(np.r_[c,z])))
    def test(self,which):
        a=self.nodes[which]
        obj=Local([t for j,t in enumerate(self.nodes) if j!=which])
        x=np.r_[a.c,np.zeros(len(a.active))]
        q=obj.at(x);u=vector(q)
        true=la.norm(a.W@a.d.raw(u[a.active])[0])
        return dict(c=a.c,train=a.score,interp=la.norm(obj.fun(x)),restored=true,dh=(u-a.off)[:a.n].tolist())
def experiment(cs,out,n=6,K=32,e=3,cut=None,reg=1.e-10,mode='rev',power=1.,starts=None,mix='bary',limit=True,fixed=False,store=True):
    tic=perf_counter()
    if cut is None:cut=smallcut(n)
    nodes=[];ref=None
    for j,c in enumerate(cs):
        p=preparation(c,n,K,e,cut,reg,mode,ref=ref,power=power,freeze_weight=nodes[0].W if fixed and j else None)
        if ref is None:ref=p.q
        nodes.append(p)
    obj=Local(nodes,mixmode=mix,lo=nodes[1].c if limit else None,hi=nodes[-2].c if limit else None)
    if starts is None:
        starts=obj.c[[1,len(nodes)//2,-2]] if len(nodes)>4 else obj.c[[1,-2]]
    test=obj.test(len(nodes)//2)
    print('anchors',n,K,reg,cut,mode,'time%.2f'%(perf_counter()-tic),np.round([a.score for a in nodes],5),'hold %.9g %.9g dh1%.3g'%(test['interp'],test['restored'],test['dh'][0]),flush=True)
    for j,c in enumerate(starts):
        q=obj.solve(c,check=j==0)
        q.update(check=test,power=power,metricfixed=fixed,method=mix)
        if store:saverec(out,q)
        print('fit n%d k%d ep%.0e %.8f -> %.11f norm%.7g steps%d grad%.3g max%.4g bound%d'%(n,K,reg,c,q['c'],q['cost'],q['steps'],q['charge_norm'],q['max_move'],sum(abs(np.array(q['active'])))),np.round(q['v'][:4],8),'t%.2f'%(perf_counter()-tic),flush=True)
    return obj
short=[1.148,1.1485,1.149,1.1495,1.15,1.1505,1.151,1.1515,1.152]
wide=[1.147,1.148,1.149,1.15,1.151,1.152,1.153,1.154]
lower=[key_c(1.125),key_c(1.127),'G0A-7','G0A-6','G0A0','G0A6','G0A7']+[key_c(t) for t in (1.143,1.145,1.147,1.149,1.15)]
back=lower[:-1]+[key_c(1.15),key_c(1.151),key_c(1.152)]
border=[1.148,1.1481,1.1482,1.1483,1.1484,1.1485]
orbital=['G1A-1','G1A0','G1A1']
orbwide=['G1A-2','G1A-1','G1A0','G1A1','G1A2']
if __name__=='__main__':
    a=sys.argv
    for n in map(int,a[2].split(',')):
        for k in map(int,a[3].split(',')):
            for ep in map(float,a[4].split(',')):
                opt=a[5] if len(a)>5 else 'short'
                control=opt.startswith('orb')
                cut=10.63 if control else smallcut(n)
                experiment(globals()[opt],a[1],n,k,cut=cut+(float(a[6]) if len(a)>6 else 0.),reg=ep,
                    mode='orb' if control else 'rev',power=float(a[7]) if len(a)>7 else 1.,
                    mix=a[8] if len(a)>8 else 'bary',fixed=len(a)>9,limit=opt!='orbital',
                    starts=(8/7-2.8e-5,8/7+2.8e-5) if control else None)

