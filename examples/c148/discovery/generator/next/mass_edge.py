"""Warm starts from the neighboring 24-state spectrum with h20 iterated
in a local box. Solve new equations at each charge including all
parameters and a signed squared coupling for slot 20."""
from residue import *
def local(c,name,ks=(40,36),both=True,steps=100,flag=False,cut=19.68,origin=None,high=False):
    a=from_smooth(c,degree=4) if origin is None else origin
    if high:
        mm,y=Natural.load(a)
        old,x=Natural.load(fromlong(1.1485,K=40,eps=1.e-12))
        print('pred',c,a['pred'],np.round(y[16:24],6),flush=True)
    ep=(1.e-10,1.e-11,1.e-12) if not flag else (1.e-11,1.e-12)
    return shoot(c,name,ks,eps=ep,both=both,steps=steps,cut=cut,seed=a,free=False)
if __name__=='__main__':
    a=sys.argv
    for c in map(float,a[1].split(',')):
        local(c,a[2],list(map(int,a[3].split(','))),steps=int(a[4]),flag=len(a)>5,high=True)

