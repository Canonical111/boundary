"""Independent torus consistency diagnostics for graph 2 helix files.

Use five helical steps to form a square torus, subtracting three whole turns.
The extra phase is -1 only for the twist-odd block. A 90 degree rotation
then exchanges a spatial and a temporal seam. Compare truncated traces,
without any amplitude normalization between the four charge sectors.
This is a lattice check and cannot by itself diagnose criticality or duality.

The rectangular CFT derivative relation c = 12 times the Boltzmann average
dimension on a square torus applies separately to the two modular invariant
traces, before and after gauging. These (truncated) diagnostics ignore
lattice phases, omit the tails and depend on all level energies, unlike
the vacuum Casimir slopes. No matching of any summary to an external c.
"""
from pathlib import Path
import numpy as np
import sys
def probe(z):
    def moments(key):
        d=z[key]
        p=np.exp(-2*np.pi*d)
        return np.array([p@np.cos(10*np.pi*z['phase'+key]),p.sum(),12*p@d])
    E,O,T,U=map(moments,'EOTU')
    E[:2]+=1
    def c(A): return A[2]/A[1]
    return dict(c=z['c'].item(),cP_truncated=c(E+O),cG_truncated=c(E+T),
        temporal=(E-O)[0],spatial=(T+U)[0],rotation_error=(E-O)[0]/(T+U)[0]-1,
        ZP=(E+O)[0],ZG=(E+T)[0],
        max_phase=max(abs(z['phase'+key][z[key]<2.1]).max(initial=0.) for key in 'EOTU'))
def compare(a,b):
    # Compare energy-ordered spectra at matched charge and |s|. Both signs
    # are included. Require all modes below cutoff (on the second spectrum).
    out={}
    for key in 'EOTU':
        for s in np.unique(abs(b['s'+key])):
            x=a[key][abs(a['s'+key])==s]
            y=b[key][(abs(b['s'+key])==s)&(b[key]<2.1)]
            if not len(y): continue
            assert len(x)>=len(y)
            out[key+str(s)]=max(abs(x[:len(y)]-y))
    return out
if __name__=='__main__':
    files=list(map(Path,sys.argv[1:])) or sorted(Path('runs').glob('g2s*/g2h*.npz'))
    for fn in files:
        with np.load(fn) as z:
            if not len(z['E']): continue
            print(fn,' '.join(f'{k}={v:.8f}' for k,v in probe(z).items()))
    if len(files)==2 and len(set(f.parent for f in files))==1:
        with np.load(files[0]) as a,np.load(files[1]) as b:
            if a['n']==b['n']:
                print('max |Δa−Δb|, Δb<2.1', {k:round(v,8) for k,v in compare(a,b).items()})
