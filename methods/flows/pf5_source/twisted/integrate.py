"""Finite mixed cubic tensor with one twist input and one twist output."""
from twist import channel,check_ope,factor,here,C,T,E,pf,np,product
from tensor import Cluster
import time
import csv

class Mixed(Cluster):
    def integral_tw(self,A,I,J,D,terms,chart):
        # chart 0: T_A, Phi_I, Phi_J, T_D
        # chart 1: Phi_I, T_A, Phi_J, T_D
        # chart 2: Phi_J, Phi_I, T_A, T_D
        a,i,j,d=T[A],E[I],E[J],T[D]
        alpha=round(70*(4-a-i-j+d))/70
        wh=np.exp(-alpha*self.logH)
        h=self.outer
        H=wh[:,:h].reshape(3,self.nr,self.nt)
        result=np.zeros(3)
        if A==D and I==J and chart!=2:
            disc=np.exp(-2*i*self.logs[1]) if chart==0 else 1.
            result-=wh@(disc*self.measure)
        for dim,e,f in terms:
            power=dim-i-(j if chart==2 else a)
            p70=round(70*(2+power))
            p=p70/70
            assert abs(2+power-p)<1.e-11
            # For chart 1, w=z/(z-1) means u(w)=-u(z), and the scale of
            # the affine transformation is |1-z|. All other charts use u(z).
            if chart==1:
                b1=d-a-i-j-power+e
                f=f.copy();f[1::2]*=-1
            else:
                b1=0.
            part=abs(f@self.powers[:len(f)])**2*np.exp(b1*self.logs[1]+e*self.logs[2])
            lead=f[0]**2
            if dim==0:
                assert chart==2
                part-=lead
                lead=0.
            avg=(H*part[:h].reshape(self.nr,self.nt)).mean(axis=2)
            result+=(avg-lead)@self.inner_weights(p70/2)
            if 0<dim<2:
                result+=2*lead*(np.expm1(p*np.log(self.R))/p if p70 else np.log(self.R))
            elif dim>=2:
                assert p>0
                result+=2*lead*self.R**p/p
            result+=wh[:,h:]@(part[h:]*self.measure[h:]*np.exp(power*self.logs[0,h:]))
        return result

    def mixed(self):
        ordered=np.zeros((3,3,5,5,7,7))
        err=0.;start=time.monotonic()
        for A,I,J,D in product(range(5),range(7),range(7),range(5)):
            q=(A,I,J,D)
            direct=channel(*q,N=self.N)
            crossed=channel(*q,True,N=self.N)
            err=max(err,check_ope(*q,False,direct),check_ope(*q,True,crossed))
            for k,terms in enumerate((direct,direct,crossed)):
                ordered[k,:,D,A,I,J]=self.integral_tw(*q,terms,k)
        # Take all six permutations of the three inputs, with output D fixed.
        V=ordered.mean(axis=0)
        B=(V+V.swapaxes(-1,-2))*.5
        # H and H4 are permutation invariant. H=1 does not have this invariance under
        # swapping the first two positions via reflection in the third chart.
        swap=np.max(abs(ordered[0,[0,2]]-ordered[1,[0,2]]))
        pair=np.max(abs(ordered[2,[0,2]]-ordered[2,[0,2]].swapaxes(-1,-2)))
        print('N,R,n,nr,nt', self.N,self.R,self.n,self.nr,self.nt,
              'seconds',round(time.monotonic()-start,2),'max B',abs(B).max(),
              'OPE',err,'symmetric chart differences',swap,pair,flush=True)
        assert err<1.e-10 and max(swap,pair)<1e-6
        self.inner_weights.cache_clear()
        factor.cache_clear()
        return B

def run():
    base=Mixed(N=62,R=.35,n=13,nr=10,nt=18).mixed()
    fine=Mixed(N=86,R=.42,n=20,nr=14,nt=26).mixed()
    print('max tensor movement by convention',np.max(abs(base-fine),axis=(1,2,3,4)))
    assert np.max(abs(base-fine))<1e-6
    np.savez(here/'mixed.npz',B=base[0],anchor=base[1],four=base[2],C=C,d=T,even=E,
             tight=fine[0],tight_anchor=fine[1],tight_four=fine[2])
    with (here/'coefficients.csv').open('w',newline='') as h:
        f=csv.writer(h);f.writerow(['twist_out','twist_in','even_i','even_j','C','B','B_four','B_anchor'])
        for d,a,i in product(range(5),range(5),range(7)):
            f.writerow([d+1,a+1,i+1,'',C[d,a,i],'','',''])
            for j in range(i,7):
                f.writerow([d+1,a+1,i+1,j+1,'',*base[[0,2,1],d,a,i,j]])
if __name__=='__main__':run()
