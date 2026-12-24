"""Fixed-rank continuations of compressed models, including a control.
Fixed c grid, freely moving primaries and vertices. Move away in both
directions from the same denoised start. Record raw and fresh GMP scores.
Different schedules are independent and identified in the output.
"""
from resolve import *
from budget import density
from pathlib import Path
import traceback
def getsource(idx):
    if idx<2:return sources3()[PARENTS[idx]+'V1pilot0L2']
    if idx in [2,3]:
        name=['s000_0207A3','s000_0207F3'][idx-2]
        return next(q for q in loadset('calibration/sparsefollow') if q['id']==name)
    if idx==4:return sources3()[PARENTS[2]+'V0pilot1']
    raise KeyError(idx)
def basepath(idx,tag):
    folder=root/'search'/'profile3'
    folder.mkdir(exist_ok=True,parents=True)
    return folder/f'grid{idx}_{tag}.jsonl'
def readgrid(idx,tag):
    p=basepath(idx,tag)
    return list(map(json.loads,open(p))) if p.exists() else []
def run(idx=0,tag='A',steps=340,cycles=4,last=7):
    idx,steps,cycles,last=map(int,[idx,steps,cycles,last])
    q=getsource(idx)
    # Phase estimates for the compressed initial basis are inferred from the
    # fitted opposite entries. For the unprojected run retain the original basis.
    mode='orb' if idx==1 and tag in ('A','D') else (
         'colors' if idx==2 else ('free' if tag in ('C','E') else 'rev'))
    if tag in ('B','D'):a=q
    else:a=merge(q,hi=16.1,tol=.08,absolute=.61,relative=.096,mode=mode)
    if mode=='colors' and a is not q:
        m,u=Natural.load(a)
        sign,anti=learned(m,u,[-1,1],[1,1])
        a.update(sign=sign.tolist(),anti=anti.tolist())
    center=8/7 if idx in (1,2,3) else (1.135 if idx==0 else q['c'])
    m,x=Natural.load(a)
    cut=q['v'][m.e-1]+.105 if tag not in ('E',) else .52*min(q['v'][:m.e])
    K={'A':12,'B':13,'C':12,'D':15,'E':11,'F':14}[tag]
    if idx in (2,3):K+=2
    file=basepath(idx,tag)
    prev={row['j']:row for row in readgrid(idx,tag)}
    t0=perf_counter()
    print('source',q['id'],'n',q['n'],'to',m.n,'mode',mode,'K',K,'cut',cut,flush=True)
    offsets=np.array([0.,.000035,.00012,.00030,.00071,.00145,.00285,.0059,.010,.017,.028,.05])
    for step in range(last+1):
        for sign in ([1] if step==0 else [1,-1]):
            j=step*sign
            if j in prev:continue
            if step>0 and j-sign not in prev:continue
            c=center+sign*offsets[step]
            if not (1.002<c<1.20):continue
            p=prev[j-sign] if step else a
            radius=max(.003,min(.115,20*abs(c-p['c']))) if step else .008
            name=f'G{idx}{tag}'+str(j)
            t=polish(p,'r',steps=steps,cycles=cycles,K=K,N=42 if K<14 else 44,H=max(p['H'],34.),add=0,mode=mode,
                  seed=1004712,rule=.18,charge=c,cut=cut,clamp=14.3,cap=11.5 if K<14 else 12.9,guard=.59,
                  radius=radius,slope=.085 if K<=13 else .098,mp=int(K>=14),pen=.00042,reg=1.e-11,validateMP=True,
                  bits=320,verbose=False)
            counts=ranks(*Natural.load(t))
            t.update(id=name,j=j,offset=c-center,center=center,startid=q['id'],clusters=a.get('clusters'),counts=counts)
            record(file,t)
            print('%.1fs'%(perf_counter()-t0),name,'%.8f'%t['c'],np.round(t['v'][:m.e],7),np.round(t['hactive'][m.e:m.e+4],6),
             'fit %.3g next %.3g x%.2f T%.2g g %.3g %.3g'%(t['fit'],t['extra'],t['Xmax'],t['path'][-1]['ratio'],counts['count'],counts['amplitude'] or 0.),flush=True)
            prev[j]=t
if __name__=='__main__':run(*sys.argv[1:])

