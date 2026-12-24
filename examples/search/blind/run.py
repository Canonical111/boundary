"""Reproducible, resumable line-crossing experiment. Requires no data directory."""
import os,sys
from pathlib import Path
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE))
from search import start, cold, eligible, select, seed, three, refine, measure, np
from blocks import build
import gmpy2, scipy, argparse, hashlib, gzip, json, time, platform, datetime, multiprocessing as mp

# Runs use only their own cold-start streams. Each block makes its own shortlist.
PLAN=[(0,b) for b in range(32)]+[(p,b) for b in range(16) for p in (1,2)]
N=4096
MAX_KEEP=64
CHUNK=128
def canonical(x):
    return json.dumps(x,separators=(',',':'),sort_keys=True,allow_nan=False).encode()
def sha(blob):
    return hashlib.sha256(blob).hexdigest()
def digest(path):
    return sha(path.read_bytes())
def code():
    return {str(p.relative_to(BASE)):digest(p)
            for x in ('*.py','src/*.cpp','protocol.md') for p in sorted(BASE.glob(x))}
def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()
def compressed(path,data):
    if path.exists():raise FileExistsError(path)
    tmp=path.with_suffix('.partial')
    tmp.write_bytes(gzip.compress(canonical(data),compresslevel=2,mtime=0))
    tmp.replace(path)
def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))
def lock(path,obj):
    data=json.dumps(obj,sort_keys=True,indent=2,allow_nan=False)+'\n'
    if path.exists():
        if path.read_text()!=data:raise RuntimeError('manifest mismatch '+str(path))
    else:
        with path.open('x') as out:out.write(data)
def readlock(path):
    return json.loads(path.read_text())
def init_sign(pop,b,i):
    q,a,d=start(b,i,pop)
    return sha(canonical([q,a.tolist(),d.tolist()])),q['c'],q['h'][:2]
def run_one(key):
    pop,b,i=key
    sign,c0,h0=init_sign(pop,b,i)
    row={'id':i,'start':sign,'c0':c0,'u0':h0[0],'v0':h0[1],'status':'failed'}
    try:
        q=cold(b,i,pop)
        x,y=q['h'][:2]
        row.update(c=q['c'],x=x,y=y,z=min(q['h'][2:]),rms=measure(q),hits=q['hits'])
        if eligible(q):row.update(status='eligible',q=q)
        else:row.update(status='ineligible')
        canonical(row)
    except (ValueError,ArithmeticError,np.linalg.LinAlgError,AssertionError) as err:
        row={k:row[k] for k in ('id','start','c0','u0','v0')}
        row.update(status='failed',error=type(err).__name__+' '+str(err)[:160])
    return row
def run_three(key):
    pop,b,i,pair=key
    rng=seed(b,i,pop+100)
    out={'id':i,'status':'failed'}
    try:
        q=pair
        for K in (8,10,12):
            q=three(q,rng) if K==8 else refine(q,rng)
            q['rms']=measure(q)
            canonical(q)
            out[str(K)]=q
        out.update(status='complete')
    except (ValueError,ArithmeticError,np.linalg.LinAlgError,AssertionError) as err:
        out.update(error=type(err).__name__+' '+str(err)[:160])
    return out
def blockname(p,b):return 'p%d-b%02d'%(p,b)
def run_block(pool,out,p,b,n,budget):
    name=blockname(p,b)
    folder=out/name;folder.mkdir(exist_ok=True)
    t=time.monotonic()
    def report(*args):print(now(),name,int(time.monotonic()-t),'s',*args,flush=True)
    if (folder/'SEALED.json').exists():
        check_block(folder)
        report('already sealed')
        return
    rows=[]
    report('starting',n,'trials')
    for a in range(0,n,CHUNK):
        f=folder/('pairs-%05d.json.gz'%a)
        if not f.exists():
            keys=[(p,b,i) for i in range(a,min(n,a+CHUNK))]
            chunk=list(pool.imap(run_one,keys,chunksize=2))
            compressed(f,chunk)
        chunk=read(f)
        assert [x['id'] for x in chunk]==list(range(a,min(n,a+CHUNK)))
        rows+=chunk
        if len(rows)%512==0 or len(rows)==n:
            report(len(rows),'cold,',sum(x['status']=='eligible' for x in rows),'eligible,',
                   sum(x['status']=='failed' for x in rows),'failed')
    shortlist=select(rows,budget)
    lock(folder/'shortlist.json',{'ids':[r['id'] for r in shortlist],
                                    'pair_sha256':{z.name:digest(z) for z in sorted(folder.glob('pairs-*.json.gz'))}})
    report('promoting',len(shortlist))
    work=[]
    def file(i):return folder/('triple-%05d.json.gz'%i)
    for r in shortlist:
        if not file(r['id']).exists():work.append((p,b,r['id'],r['q']))
    for j,row in enumerate(pool.imap_unordered(run_three,work),1):
        compressed(file(row['id']),row)
        if j%16==0:report(j,'triple fits')
    count=sum(read(file(r['id']))['status']=='complete' for r in shortlist)
    seal={'time_utc':now(),'block':[p,b],'trials':n,'promoted':len(shortlist),'completed':count,
          'files':{z.name:digest(z) for z in sorted(folder.iterdir()) if not z.name.startswith('.')}}
    lock(folder/'SEALED.json',seal)
    report(count,'complete, seal',digest(folder/'SEALED.json'))
def check_block(folder):
    obj=readlock(folder/'SEALED.json')
    for k,v in obj['files'].items():
        if digest(folder/k)!=v:raise RuntimeError('changed file '+str(folder/k))
    return obj

def execute(out,plan,n,budget,workers):
    out.mkdir(exist_ok=True,parents=True)
    path=out/'LOCK.json'
    specs=dict(code=code(),plan=plan,n=n,budget=budget,platform=platform.platform(),python=sys.version,
                          numpy=np.__version__,scipy=scipy.__version__,gmpy2=gmpy2.version())
    if not path.exists():
        if any(f for f in out.iterdir() if not f.name.startswith('.')):
            raise RuntimeError('Start from an empty directory')
        lock(path,{**specs,'time_utc':now()})
    obj=readlock(path)
    if canonical(specs)!=canonical({k:v for k,v in obj.items() if k!='time_utc'}):
        raise RuntimeError('Reproduction or resume requires a matching manifest')
    print(now(),'start manifest SHA256',digest(path),flush=True)
    build()
    with mp.get_context('spawn').Pool(workers) as pool:
        for p,b in plan:
            if code()!=specs['code']:raise RuntimeError('source changed')
            run_block(pool,out,p,b,n,budget)
    files={blockname(p,b):digest(out/blockname(p,b)/'SEALED.json') for p,b in plan}
    lock(out/'SEALED.json',{'manifest':digest(path),'blocks':files})
    print(now(),'complete archive SHA256',digest(out/'SEALED.json'),flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path,help='new output directory, or one from an interrupted run')
    parser.add_argument('-j','--workers',type=int,default=4)
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--all',action='store_true',help='full main and robustness runs')
    group.add_argument('--demo',action='store_true',help='fast pipeline test. No evidence of discovery')
    group.add_argument('--block',nargs=2,type=int,metavar=('POP','BATCH'),default=[0,0])
    args=parser.parse_args()
    if args.demo:execute(args.out,[(0,9999)],128,3,args.workers)
    else:execute(args.out,PLAN if args.all else [tuple(args.block)],N,MAX_KEEP,args.workers)
