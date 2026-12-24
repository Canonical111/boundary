"""Compress measured PSD peaks into an initialization independent of
any previously fitted weights above the third one. Use identical kernel,
mass threshold and peak selection settings in both examples. Then solve
for all c,h,C, with no restriction to the mesh and no internal sign rule.
"""
from ablation_psd import *
from scipy.signal import find_peaks
from scan import fits
def groups(q,width=.19,thresh=2.3):
    from scipy.ndimage import gaussian_filter1d
    m,v=Natural.load(q)
    X=m.array(m.pack(v))[:,:,1:]
    labels=np.array(q['anti'])
    ex=[];stats=[]
    for im in [0,1]:
        parity=1-2*im
        labs=[(i,j) for i in range(1,4) for j in range(i+im,4)]
        b=np.array([1. if i==j else 2.**.5 for i,j in labs])
        ids=np.flatnonzero((labels==parity)&(np.arange(m.n)>=3)&(v[:m.n]<16.8))
        h=v[ids]
        Y=np.stack([(X.real if not im else X.imag)[i-1,j-1,ids] for i,j in labs],axis=1)*b
        sq=np.sum(Y*Y,axis=1)
        grid=np.arange(q['cut']-.6,17.4,.01)
        peaks=np.exp(-.5*((grid[:,None]-h[None,:])/width)**2)@sq
        ii=find_peaks(peaks,height=thresh**2,prominence=.18*thresh**2)[0]
        if len(ii)==0:continue
        splits=[grid[u+np.argmin(peaks[u:v])] for u,v in zip(ii,ii[1:])]
        for j,k in enumerate(ii):
            ok=(np.searchsorted(splits,h)==j)&(abs(h-grid[k])<.54)
            ev,U=la.eigh(Y[ok].T@Y[ok])
            d=U[:,-1];d*=1. if d[abs(d).argmax()]>=0 else -1.
            a=(Y[ok]@d)**2
            center=a@h[ok]/ev[-1]
            if ev[-1]<thresh**2:continue
            ex.append((center,parity,labs,d*ev[-1]**.5/b))
            stats.append([center,parity,np.sqrt(ev[-1]),ev[-2]/ev[-1],np.sqrt(a@((h[ok]-center)**2)/ev[-1])])
    return sorted(ex,key=lambda t:t[0]),np.array(sorted(stats))
def meshseed(case,n,base='mesh3',ep=1.e-8,width=.19,thresh=2.3):
    # Return only the stored initial 3-state tensor plus measured peaks.
    q=next(s for s in readrows(fits/(base+'.jsonl')) if s['base']==case and s['phase']==0 and s['ep']==ep)
    ex,stats=groups(q,width,thresh)
    assert len(ex)>=n-3
    a=highmodel(q['initial'],ex[:n-3])
    return a,stats
def experiment(case,degree,n,K,mode='rev',out='meshfit',width=.19,cutshift=.25,noise=.015,seed=617,base='mesh3',ep=1.e-8,steps=65,window=1.25,nh=144):
    T=Table(case,degree)
    start,stats=meshseed(case,n,base,ep,width)
    print(case,'peaks',np.round(stats[:n-3],5),flush=True)
    cut=round(float(start['v'][n-1]),1)+cutshift
    return compare(T,n,K,mode=mode,cut=cut,nh=nh,seed=seed,amp=noise,out=out,steps=steps,window=window,seeddata=start,
                   eps=(1.e-5,1.e-7,1.e-9,1.e-10,1.e-11))
if __name__=='__main__':
    a=sys.argv
    for case in a[1].split(','):
        for n in map(int,a[3].split(',')):
            for mode in a[5].split(','):
                experiment(case,int(a[2]),n,int(a[4]),mode,*[t(s) for t,s in zip([str,float,float,float,int,str,float,int,float,int],a[6:])])

