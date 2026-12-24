"""Form a catalogue from sealed line-only fits. No reference comparison here."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import argparse, csv, io, statistics, math
from run import read, readlock, check_block, digest, blockname, sha, lock, np, canonical

def all_rows(folder):
    record=check_block(folder)
    p,b=record['block']
    shortlist=readlock(folder/'shortlist.json')['ids']
    rows={r['id']:r for f in sorted(folder.glob('pairs-*.json.gz')) for r in read(f)}
    assert sorted(rows)==list(range(record['trials']))
    for rank,i in enumerate(shortlist,1):
        a=rows[i]
        t=read(folder/('triple-%05d.json.gz'%i))
        data=dict(pop=p,batch=b,id=i,rank=rank,pairK=a['q']['K'],cpair=a['c'],epair=a['rms'],
                  c0=a['c0'],u0=a['u0'],v0=a['v0'],status=t['status'],stable=0)
        if t['status']=='complete':
            q=t['12']
            for k in ['8','10','12']:
                data['c'+k]=t[k]['c']
                data['e'+k]=t[k]['rms']
            data['dc']=abs(t['10']['c']-q['c'])
            data['x'],data['y'],data['z']=q['h'][:3]
            data['g']=abs(q['C'][2][0][1])
            data['pinned']=int(any(v in q['hits'] for v in (0,1,2,'c')))
            data['n_pins']=len(q['hits'])
            data['stable']=int(data['e12']<1.e-6 and data['dc']<1.e-4 and not data['pinned'])
        yield data

def key(a):return a['pop'],a['batch'],a['id']
def quality(a):return (a['e12'],a['dc'],key(a))
def name(a):return '%d-%02d-%04d'%key(a)
def peaks(rows,width=2.e-5,minimum=3):
    """Fixed-width one-dimensional scan. At most one vote per block.
    Pick the best-supported window, break ties by median fit error, then
    by width actually occupied by the voting fits and finally by charge.
    Remove those rows in the window and repeat. No external charge grid."""
    A=sorted((r for r in rows if r['stable']),key=lambda r:(r['c12'],key(r)))
    j=0
    while len(A)>=minimum:
        best=None
        for lo,r in enumerate(A):
            voters={};hi=lo
            while hi<len(A) and A[hi]['c12']-r['c12']<=width:
                v=A[hi];b=key(v)[:2]
                if b not in voters or quality(v)<quality(voters[b]):voters[b]=v
                hi+=1
            if len(voters)<minimum:continue
            elected=list(voters.values())
            vals=[v['c12'] for v in elected]
            crit=(-len(elected),statistics.median(v['e12'] for v in elected),
                  max(vals)-min(vals),r['c12'],lo)
            if best is None or crit<best[0]:best=crit,elected,lo,hi
        if best is None:break
        _,elected,lo,hi=best
        members=A[lo:hi]
        w=min(elected,key=quality)
        j+=1
        vals=[v['c12'] for v in elected]
        yield dict(rank=j,c=statistics.median(vals),cmin=min(vals),cmax=max(vals),
                   blocks=len(elected),fits=len(members),median_rms=statistics.median(v['e12'] for v in elected),
                   exemplar=name(w),x=w['x'],y=w['y'],z=w['z'],g=w['g'],
                   votes=' '.join(sorted(map(name,elected))),members=' '.join(sorted(map(name,members))))
        del A[lo:hi]
def save(path,rows):
    rows=list(rows)
    data=io.StringIO()
    out=csv.DictWriter(data,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
    out.writeheader();out.writerows(rows)
    buf=data.getvalue().encode()
    if path.exists():
        if path.read_bytes()!=buf:raise RuntimeError('refuse to overwrite '+str(path))
    else:path.write_bytes(buf)
    return sha(buf)

def catalog(root,out,main=False):
    a=readlock(root/'LOCK.json')
    pairs=[(p,b) for p,b in a['plan'] if not main or p==0]
    out.mkdir(exist_ok=True,parents=True)
    stats={};data=[];seals={}
    for p,b in pairs:
        folder=root/blockname(p,b)
        data+=list(all_rows(folder))
        seals[folder.name]=digest(folder/'SEALED.json')
    files={'all.csv':save(out/'all.csv',data)}
    for pop in sorted(set(p for p,b in pairs)):
        v=[a for a in data if a['pop']==pop]
        pk=list(peaks(v))
        stats[pop]=dict(promotions=len(v),complete=sum(x['status']=='complete' for x in v),
                            stable=sum(x['stable'] for x in v),peaks=len(pk))
        path=out/('p%d.csv'%pop)
        files[path.name]=save(path,pk)
    lock(out/'FROZEN.json',dict(manifest=digest(root/'LOCK.json'),blocks=seals,files=files,summary=stats))
    print(stats,'catalogue',digest(out/'FROZEN.json'))

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('run',type=Path);a.add_argument('out',type=Path)
    a.add_argument('--main',action='store_true',help='allow a main-only catalogue before the controls finish')
    opts=a.parse_args();catalog(opts.run,opts.out,opts.main)
