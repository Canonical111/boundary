def opts(k,n=16,eps=None,weight=.4,sweeps=32,maxpass=6,reg=4.,**kw):
    if eps is None:
        eps=7e-5*(32/k)**2.4
    return dict(chi=k,n=n,eps=eps,initial=.5,weight=weight,sweeps=sweeps,inside=True,
                exact=3,reg=reg,maxpass=maxpass,fast=True,**kw)
