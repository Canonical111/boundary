"""Positive high measure with a weak penalty for excess mean intensity.
For each exchanged state weight |X_ij|^2 by the reciprocal Cardy
density per unit h. The penalty is linear in the positive measure.
g cancels from the average at leading order. A taper exempts low states.
"""
from measurefactor import *
import cardy
class Taper(Project):
    def __init__(self,env,power=.47,tol=4e-11):
        super().__init__(env,power,tol)
        m=self.M
        self.ls=make_interp_spline(m.grid,np.log(m.scale_hi),k=7)
        self.wt=0.
        self.transition=12.
        self.scale=1.6
    def normalized(self,ids,W):
        if not self.wt:return W,None,None
        m=self.M
        assert np.all(ids<1.)
        h=self.env.lo+self.env.rate*ids/(1.-ids)
        p=np.sqrt(h-m.m.d)
        v=np.sqrt(m.ext-m.m.d)
        density=np.maximum(1.,cardy.rho0(m.c,p)/(2.*p))
        taper=1./(1.+np.exp(-(h-self.transition)/self.scale))
        z=np.stack([scale01(m.c,v[r[0]-1],v[r[1]-1],p) for r in m.high],axis=1)
        mult=np.array([1.+float(d[0]!=d[1]) for d in m.high])
        # Trace per ordered pair, measured against local mean density.
        cost=(self.wt*m.norm/m.e**2)*mult*(taper/density)[:,None]/(z*np.exp(self.ls(h)))**2
        D=1./np.sqrt(1.+cost)
        V=W*D[:,:,None,None]*D[:,None,:,None]
        E=np.eye(len(mult))[None,:,:]*(cost/(1.+cost))[:,None,:]
        return V,D,E
def run(names='G0A0,large',K=12,N=60,tags='CDE',weights='1e-12,1e-10,1e-8',high=36.,step=4,reg=.0004,power=.45,n=1329,mp=352,tol=4e-11,fields='3'):
    K,N,step,n,mp=map(int,[K,N,step,n,mp])
    reg,power,high,tol=map(float,[reg,power,high,tol])
    wt=list(map(float,weights.split(',')))
    assert len(tags)==len(wt)
    for name in names.split(','):
        t0=perf_counter();c,h,u=spectrum(name)
        todo=[(j,tag,w) for j in map(int,fields) if j<=len(h) for tag,w in zip(tags,wt) if not outpath(name,K,tag,j).exists()]
        if not todo:continue
        env=Envelope(c,h[:2],h[2],K,N,mp,n)
        p=Taper(env,power,tol);p.transition=max(h[1]+3.,12.)
        print('start',name,K,N,'%.1fs'%(perf_counter()-t0),'h',h[:7],'C',u,flush=True)
        for j,tag,w in todo:
            p.wt=w
            out=p.advance(u,allowed=h[2:j-1],gap=h[j-1],steps=step,penalty=reg,high=high)
            out.update(name=name,label=j,tag=tag,power=power,high=high,weight=w,taper=p.transition,tol=tol,nodesp=n)
            outpath(name,K,tag,j).write_text(json.dumps(out,allow_nan=False))
            check=out['hist'][-1]
            print('end',tag,'w%.2g'%(w),'trace',check['tracecost']/w,'fit',check['raw'],'KKT',check['kkt'],flush=True)
if __name__=='__main__':run(*sys.argv[1:])
