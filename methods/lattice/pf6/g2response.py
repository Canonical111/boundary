def readout(T,dAs,fast=False):
    from row import Cylinder
    J=len(dAs)
    ev,dlog=Cylinder(T.g).spectrum(T.A,even=min(J+(0 if T.step==1 else 10),len(T.g)**2-2),odd=0,ops=dAs)[0]
    # Some positive transfer levels are reflection-odd, or are aliases of spin 2.
    # Select a spanning set of responses, weighting low gaps preferentially.
    X=dlog[1:,0,:].copy()*np.sqrt(ev[1:,None]/ev[0])
    keep=[0]
    for _ in range(J):
        j=np.linalg.norm(X,axis=1).argmax()
        v=X[j]/np.linalg.norm(X[j])
        X-=np.outer(X@v,v)
        keep.append(1+j)
    ix=np.sort(keep)
    rows=[(ev[ix],dlog[ix][:,ix,:])]
    ev,dlog=rows[0]
    v0,d0=ev[0],dlog[0,0]
    R=-dlog[1:,0]/np.pi
    w=np.concatenate([g for g,v in rows])[1:]
    dw=np.vstack([np.einsum('iik->ik',a) for g,a in rows])[1:]
    G=np.log(v0/w)/np.pi
    J=(d0-dw)/np.pi
    ret=dict(f=np.log(v0)/2,df=.5*d0,G=G,J=J,R=R)
    for i,(g,V) in enumerate(rows):
        O=-V/np.pi
        O[np.diag_indices(len(g))]+=d0/np.pi
        ret[f'O{i}']=O
    return ret

import numpy as np
