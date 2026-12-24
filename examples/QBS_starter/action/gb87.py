"""Finite correlations of (6.7) and weighted Choi matrices. Convention <u,v>=u* v."""
import numpy as np
from scipy.special import eval_hermite
from scipy.fft import fft, ifft, fftshift, ifftshift
from numpy import pi

Q=2/np.sqrt(168)
b=(1+1j*np.sqrt(167))/np.sqrt(168)
q=np.exp(1j*pi*b*b)
def phi(x):
    """Faddeev quantum dilogarithm on the real axis at c=8/7."""
    x=np.asarray(x)
    w=q*np.exp(-2*pi*b*np.abs(x))
    a=np.ones_like(w)
    for k in range(43):
        a *= 1+w
        w=w*q**2
    neg=a/a.conj()
    return np.where(x<=0,neg,np.exp(1j*pi*(x*x+(Q*Q-2)/12))/neg)

def sine(x):
    return np.exp(-1j*pi*((Q*Q-2)/24+x*x/2))*phi(x)

def ft(v, axis, inv=False):
    return fftshift((ifft if inv else fft)(ifftshift(v, axes=axis), axis=axis,
                                          norm='ortho'), axes=axis)

def grid(n, length):
    assert n % 2 == 1
    j = np.arange(n)-n//2
    return j*length/n, j/length

def orth(y):
    q, r = np.linalg.qr(y)
    assert np.min(np.abs(np.diag(r))) > 1e-10
    return q*np.sign(np.diag(r))

def hermites(x, count, offset=0., scale=1.):
    y = np.sqrt(2*pi)*(x-offset)/scale
    return orth(np.column_stack([np.exp(-y*y/2)*eval_hermite(j,y) for j in range(count)]))

def physical(p, count, width=5., step=1.):
    """Real Fourier profiles. J D^(1/2) f=f at c=8/7. Real QR preserves this."""
    return orth(np.exp(-pi*(width*p*p+Q*p/2))[:,None]*
                np.cos(2*pi*step*np.outer(p,np.arange(count))))

class Representation:
    """Map a packet in (r,p) coordinates to P_nu^* packet, using unitary shears."""
    def __init__(self,n,length,nu):
        x,p = grid(n,length)
        self.x, self.p = x, p
        r = x[:,None]
        self.delta=x[1]-x[0]
        self.first=phi(np.arange(1-n,n)*self.delta)[np.subtract.outer(np.arange(n),np.arange(n))+n-1]
        self.s = np.exp(.5j*pi*p*p)
        self.t = np.exp(1j*pi*p*p)[:,None]
        self.th = sine(p+nu)*sine(p-nu)
        self.cstar = np.exp(-2j*pi*np.outer(p,p))
    def initial(self,v):
        # q_1=r-x+p/2. Transform to x and back with T_x(-1/2).
        w = ft(ft(self.s*v, -1, True)*self.first,-1)*self.s.conj()
        # Theta*, then T_r(1)^* T_x(1/2)^*. Return in (r,x).
        return ft(ft(ft(w*(self.th*self.s).conj(), -2)*self.t.conj(), -2,True),-1,True)
    def finish(self,w,second):
        # phi(q_2)^* then T_r(1) T_x(1/2), Theta, C^*.
        v = ft(ft(w*second,-1),-2)
        return ft(v*(self.t*self.s*self.th*self.cstar),-2,True)
    def multiplier(self,lam):
        x = self.x
        return phi(np.arange(1-len(x),len(x))*self.delta+lam).conj()[np.add.outer(np.arange(len(x)),np.arange(len(x)))]
    def apply(self,v,lam):
        return self.finish(self.initial(v),self.multiplier(lam))

def coefficients(rep, f, h, lambdas, batch=3):
    """Return B[l,u,v,i,j]=<h_i tensor J f_u,P*(lambda_l)(h_j tensor f_v)>.
    f,h columns include square roots of grid weights. No unitarization of slices.
    """
    k,g = f.shape[1], h.shape[1]
    result = np.empty((len(lambdas),k,g,k*g),complex)
    second = [rep.multiplier(lam) for lam in lambdas]
    for start in range(0,k*g,batch):
        ids = np.arange(start,min(start+batch,k*g))
        v = h[:,ids%g].T[:,:,None]*f[:,ids//g].T[:,None,:]
        w = rep.initial(v)
        for l,s in enumerate(second):
            out = rep.finish(w,s)
            overlap = (h.conj().T @ out) @ f[::-1,:]
            result[l,:,:,start:start+len(ids)] = overlap.transpose(2,1,0)
    return result.reshape(len(lambdas),k,g,k,g).transpose(0,1,3,2,4)

def kernel(components, rho):
    """Weighted Choi blocks from vectors v_ij in any common basis.
    components is a list of (F,B), one per spectral sector. F[u,i,j] is
    the complex amplitude of f_u in v_ij. Vacuum is added separately.
    B has axes [fiber,u,v,group_out,group_in]. Output axes [fiber,i,a,r,j,b,s].
    """
    g = components[0][1].shape[-1]
    z = np.einsum('ji,ab,rs->iarjbs',rho,rho,np.eye(g))[None]
    for F,B in components:
        z = z + np.einsum('uba,luvrs,vij->liarjbs',F,B,F,optimize=True)
    return z

def flatten(z):
    return z.reshape(len(z),int(np.prod(z.shape[1:4])),-1)

def finite_map(z,rho):
    """beta(E_ij) matrix entries [fiber,i,j,a,r,b,s] with a,r output row."""
    p,V = np.linalg.eigh(rho)
    assert min(p)>0
    q = (V/np.sqrt(p)) @ V.conj().T
    return np.einsum('ac,licrjds,db->lijarbs',q,z,q,optimize=True)

pauli = np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
def frame_kernel(B,W,ops=pauli):
    """Non-vacuum vectors of traceless Hermitian Pauli strings form columns of W."""
    d = ops.shape[-1]
    F = np.einsum('vu,uji->vij',W,ops)/d
    return kernel([(F,B)],np.eye(d)/d)
