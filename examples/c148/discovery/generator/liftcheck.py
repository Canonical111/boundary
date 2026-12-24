"""Independent right-orbit synthesis of field 3 and its self-coupling.
Only matrices with a 1 or a 2 leg enter. The self-product coefficients at
1 and 2 are internal controls. Compare separately to a block-based lift.
"""
from rightwords import *
from stride import lift
from audit import sources
import sys
def getrow(name,label='trial1',stage=-1):
    if label=='source':return sources()[name]
    q=json.loads((root/'search'/'waves'/(name+'_'+label+'.json')).read_text())
    return dict(id=name+label+str(stage),**q['history'][stage])
def ordered_model(q):
    m,u=Model.load(q)
    assert m.e==3 and m.k==2
    perm=[1,2,3]+list(map(int,np.argsort(u[3:m.n])+4))
    return m,m.from_model(m,u,perm)
def recover(q,M=13,variant=0,box=6.9,pmax=2.28,dxq=.085,width=.90,short=False):
    m,v=ordered_model(q)
    assert (3,3,3) not in m.keys
    truth=m.array(v)[:2,2,3].real
    if not variant:
        xi=(2,-.16,.94)
        eta=[(2,.17,.97),(2,-.37,.86)]
    else:
        xi=(2,.32,.78)
        eta=[(2,-.31,1.14),(2,.09,.76)]
    D=prepare(m,v,M,width,xi,eta,box,pmax,dxq)
    path=root/'diagnostic'/'lift'
    path.mkdir(exist_ok=True)
    tag=f'{q["id"]}_{M}_{box}_{pmax}_{width}_{variant}'
    hs=[t for t in (12,18,24,32,42,58,68,80,95) if t<max(v[:m.n])-.2]+[float(max(v[:m.n]))+.01]
    if short:hs=hs[-1:]
    stats=contractions(D,hs,sorted(set([min(4,M),min(8,M),min(12,M),M])))
    blocks=[lift(q,K,37,cut=x) for K,x in [(9,.0002),(10,.00001),(11,.00012),(12,.00002)]]
    rows=[dict(C333=b['C333'],trainres=b['trainres'],leverage=b['leverage'],cut=b['cut'],K=b['K'],Xmax=b['Xmax'],stats=b['stats']) for b in blocks]
    nc=np.linalg.norm(np.array([s['est'][1:] for s in stats])-truth,axis=1)
    for s,err in zip(stats,nc):s['control']=err
    data=dict(id=q['id'],tag=tag,N=m.n,M=M,box=box,pmax=pmax,dxq=dxq,width=width,xi=xi,eta=eta,
          elapsed=D['elapsed'],truth=truth.tolist(),comparison=rows,n=m.n,grid=len(D['p']),obs=D['obs'].tolist(),
          stats=stats,model=m.export(v))
    (path/(tag+'.json')).write_text(json.dumps(data,allow_nan=False))
    print(tag,np.round(truth,6),'blocks',np.round([z['C333'] for z in rows],6),flush=True)
    for a in stats:
        if (a['M']==M and a['tol']==1e-4) or (a['cut']==hs[-1] and a['M']==M):
            print('%g'%a['cut'],a['M'],a['tol'],a['rank'],np.round(a['residual'],5),
                  np.round(a['est'],5),np.round(a['imag'],5),np.round(a['spread'],5),'g=%.4g leak=%.3g'%(a['gram'],a['tiny']),flush=True)
    return data
def pilot(label='trial1',M=12,nset=1):
    t0=perf_counter()
    for j in range(int(nset)):
        for name in ['w022_039ZM0D1','gap275g0A4B0C7']:
            q=getrow(name,label)
            x=recover(q,int(M),variant=j%2,width=[.87,.98][j%2])
            print('%.1fs'%(perf_counter()-t0),flush=True)
if __name__=='__main__':pilot(*sys.argv[1:])

