"""Continue shared k=3 fits through increasing rank, h cutoff and moment order.
Between passes all low labels and real or complex couplings can move. A free
charge pass and a charge-fixed pass start from the same input. Use mp scores.
"""
from triplefit import *
def sources3():
    return {q['id']:q for base in ['search/triple','search/ladder','search/dense','search/e4'] for q in loadset(base)}
def series(index=0,mode='rev',tag='L',seed=485311,steps=384,cycles=4,last=3,first=0,pilot=0):
    seed=int(seed)
    idx,steps,cycles,last,first,pilot=map(int,[index,steps,cycles,last,first,pilot])
    name=PARENTS[idx]+'V'+str([1,0,1,1,2][pilot])+'pilot'+str(pilot)
    Q=sources3()
    t0=perf_counter()
    parent=Q[name]
    folder=root/'search'/'ladder';folder.mkdir(exist_ok=True)
    file=folder/(name+tag+'.jsonl')
    settings=[(11,38,29.8,4,0,.009,.08,8.35),(12,41,31.,5,0,.006,.085,8.6),
              (14,43,33.,7,1,.0036,.092,9.3),(16,44,37.5,8,2,.0027,.105,11.1),
              (17,44,42.5,7,3,.0013,.105,12.6),(18,44,47.,7,3,.0009,.112,14.3)]
    for j in range(last+1):
        if j<first:continue
        ind=tag+str(j)
        if name+ind in Q:
            parent=Q[name+ind]
            continue
        K,N,H,add,mp,radius,slope,cap=settings[j]
        p=mode
        floating=tag[0] in ('L','R','O','Y')
        if mode=='hybrid':p='rev' if j<2 else 'free'
        cut=parent['v'][2]+.16 if tag[0] not in ('R','U') else None
        print(name+ind,'starting',p,'K',K,'N',N,'H',H,'float',floating,flush=True)
        par=polish(parent,ind,K=K,N=N,H=H,add=add,mode=p,seed=seed+j+97*idx,rule=.51 if j<2 else .12,steps=steps,
                 cycles=cycles,floatc=floating,radius=radius,mp=mp,validateMP=True,bits=330,cut=cut,cap=cap,pen=.0011,
                 clamp=cap+.45,reg=1.e-11,guard=.62,slope=slope,method=['high','hole','high'][j%3],amp=.16)
        par.update(id=name+ind,parent=parent['id'],ladder=tag,index=j,start=name)
        record(file,par)
        logfit(par,t0)
        parent=par
        if par['fit']>.02 or par['Xmax']>30.:break
if __name__=='__main__':series(*sys.argv[1:])

