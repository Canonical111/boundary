from gb87 import *
from scipy.integrate import quad_vec
def check():
    z=np.array([-2.,-.3,0.,.21,1.5])
    def integrand(u):
        s=u+.04j
        return np.exp(-2j*s*z)/(4*s*np.sinh(s*b)*np.sinh(s/b))
    a,err=quad_vec(integrand,-300,300,epsabs=1e-10,epsrel=1e-10,points=np.arange(-299,300)*np.pi)
    print("phi errors",abs(np.exp(a)-phi(z)),flush=True)
def raw(h,n,L):
    rep=Representation(n,L,np.sqrt(h-1/168))
    F=frame(rep.p)
    H=hermites(rep.x,2,-1.)
    B=coefficients(rep,F,H,[-2.,0.,1.],batch=1)
    K=flatten(frame_kernel(B,np.eye(3)))
    adj=K.conj().transpose(0,2,1)
    return K,np.max(abs(K-adj)),np.linalg.eigvalsh((K+adj)/2)[:,0]

def frame(p):
    return orth(np.exp(-pi*(.1*p*p+Q*p/2))[:,None]*np.cos(2*pi*.5*np.outer(p,[1,4,10])))
def translations():
    p=np.arange(-1200,1201)/100
    F=frame(p)
    t=np.linspace(0,20,2001)
    D=np.einsum('pi,pj,pt->tij',F[::-1],F,np.cos(2*pi*np.outer(p,t)),optimize=True)
    lo=np.linalg.eigvalsh(flatten(frame_kernel(D[...,None,None],np.eye(3))))[:,0]
    print('translation minimum',min(lo),'at t',t[np.argmin(lo)],flush=True)
if __name__=='__main__':
    check()
    translations()
    print('h    minimum eigenvalue     Hermiticity error   grid change')
    for h in [1.73,5.25]:
        old=raw(h,735,32)[0]
        K,e,low=raw(h,1155,40)
        print('%5.2f   %.7f           %.2e           %.2e'%(h,min(low),e,np.max(abs(K-old))),flush=True)
