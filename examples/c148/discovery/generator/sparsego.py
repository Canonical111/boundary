"""Follow-up to sparsepair. Choose a large gap above the first three
visible exchanges. Never set their weights. The unrestricted reruns keep
the same initial data but release both discrete symmetries.
"""
from triplefit import *
def sep(z):
    h=z['hactive']
    if z['v'][0]>z['v'][1] or z['v'][1]>z['v'][2] or len(h)<5 or h[0]<1.0 or z['sign'][2]!=-1:return 0.
    if h[:3]!=z['v'][:3]:return 0.
    return min(h[3]-h[2],.95*h[1])
def quality(z):
    return (z['fit']+.10*z['extra'])/(sep(z)+.1)**2
def seeds(batch=0,limit=474):
    return sorted([q for q in loadset('calibration/sparse') if q['gid']==batch and q['tid']<limit],
                  key=lambda q:(quality(q),q['tid']))
def writefit(q,start):
    m,u=Natural.load(q)
    C=m.array(u)
    ids=np.argsort(u[:m.n])
    w=np.array(q['energy'])[ids]
    print('%.1fs'%(perf_counter()-start),q['id'],'n',m.n,'c %.9f'%m.c,'h',
        np.round(u[ids[w>.26]][:8],7),'fit %.3g next %.3g x%.2f |p| %.7g t^2 %.7g'%
        (q['fit'],q['extra'],q['Xmax'],abs(C[0,0,2]),abs(C[1,1,2])**2),flush=True)
def forward(q,tag='A',steps=476,cycles=4,last=3,seed=851622,verbose=True,folder=None):
    start=perf_counter()
    dest=root/'calibration'/'sparsefollow' if folder is None else Path(folder)
    dest.mkdir(exist_ok=True,parents=True)
    file=dest/(q['id']+tag+'.jsonl')
    done=list(map(json.loads,open(file))) if file.exists() else []
    series=[(11,38,24.,7,.13,.090,8.65,0),(13,42,29.,6,.064,.091,10.6,0),
            (15,44,33.5,7,.035,.092,12.6,1),(17,46,37.5,7,.018,.105,15.,2),
            (19,47,43.,7,.010,.12,18.,2)]
    p=q
    for j,(K,N,H,add,rad,slope,cap,mp) in enumerate(series[:last+1]):
        if j<len(done):
            p=done[j];continue
        mode={'A':'colors','B':'free','C':'colors','D':'rev','E':'colors','F':'free'}[tag]
        jitter=.0
        if tag in ('C','E','F') and j==0:jitter=.024
        if tag=='E' and j>1:mode='free'
        charge=None if tag!='E' or j else q['c']-.0053
        z=polish(p,tag+str(j),steps=steps,cycles=cycles,K=K,N=N,H=max(H,p['H']),add=add,mode=mode,
            seed=seed+q['tid']*93+j+ord(tag)*791,rule=.65,radius=rad,floatc=tag in ('C','E'),
            mp=mp,validateMP=True,bits=330,cut=None,dropweak=.003 if j==0 else .0001,clamp=cap+.45,cap=cap,
            slope=slope,charge=charge,reg=1.e-11,method=['high','hole','high'][j%3],pen=.00085,
            amp=.32,jitter=jitter,verbose=verbose)
        z.update(id=q['id']+tag+str(j),parent=p['id'],origin=q['id'],scheme=tag,phase=j)
        record(file,z);writefit(z,start)
        p=z
        if z['fit']>.014 or z['Xmax']>44.:break
    return p
def run(tag='A',ch='2,1,0,3,4',last=3,steps=480,cycles=4,limit=474):
    Q=seeds(limit=int(limit))
    for j in map(int,ch.split(',')):
        q=Q[j]
        print('begin',q['id'],q['init'][:3],q['hactive'][:6],flush=True)
        try:forward(q,tag,steps=int(steps),cycles=int(cycles),last=int(last))
        except Exception:traceback.print_exc()
if __name__=='__main__':run(*sys.argv[1:])

