"""Balance the h interpolation separately for each kernel. This exactly
preserves the samples. A smooth least squares fit to their magnitudes
avoids cancellation when extrapolating across very different external h.
No dependence on OPEs or on fitted internal labels.
"""
from jetbank import *
class Balanced(Bank):
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        h=self.grid[1:]
        m=self.full
        ids=[list(map(tuple,m.refx)).index(tuple(t)) for t in np.sort(i32(m.recs)-1,axis=1)]
        amp=np.max(abs(self.F[0,1:]/self.ref[ids][None,:,:]),axis=2)
        loga=np.log(np.maximum(amp,1.e-280))-logfactor(self.powers,h)
        # Fit an analytic, positive and nonvanishing multiplier. Its
        # nearest log singularity lies far to the left of the interval.
        self.offset=np.array([.88,3.8,14.,48.])
        A=np.column_stack([np.ones(len(h)),h,np.log1p(h[:,None]/self.offset)])
        y=np.linalg.lstsq(A,loga,rcond=None)[0]
        self.coeff=-y
        new=self.logw(h)
        fac=np.exp(new-logfactor(self.powers,h))
        self.F[:,1:]*=fac[None,:,:,None]
        self.restrict_inplace(m)
    def logw(self,h):
        return np.column_stack([np.ones(len(h)),h,np.log1p(h[:,None]/self.offset)])@self.coeff[:,self.ids]
    def negder(self,h):
        return -np.column_stack([np.ones(len(h)),1./(h[:,None]+self.offset)])@self.coeff[1:,self.ids]
def improved(name,e):
    from centers import bank_c
    return Balanced(*bank_c(name,e).setup)
if __name__=='__main__':
    import audit_all
    audit_all.Bank=Balanced
    audit_all.audit(sys.argv[1],*map(int,sys.argv[2:]))

