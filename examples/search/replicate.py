"""Generate just the primary catalogue using only the source and integer draws.
No result, reference file, modular constraint or known spectrum is needed.
"""
from pathlib import Path
import argparse,sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'blind'))
from run import execute,PLAN,N,MAX_KEEP,readlock,digest,code
from signals import catalog
def main(args):
    trial=args.out/'trials';listing=args.out/'list'
    if args.demo:
        plan,n,m=[(0,9999)],128,3
    else:
        plan,n,m=[a for a in PLAN if a[0]==0],N,MAX_KEEP
    execute(trial,plan,n,m,args.workers)
    seal=readlock(trial/'SEALED.json')
    assert seal['manifest']==digest(trial/'LOCK.json')
    assert code()==readlock(trial/'LOCK.json')['code']
    catalog(trial,listing,main=True)
    frozen=readlock(listing/'FROZEN.json')
    assert seal['blocks']==frozen['blocks']
    for path,sha in frozen['files'].items():assert digest(listing/path)==sha
    if args.demo:print('The demo checks execution only. Recurrence requires multiple batches.')
    else:print('Ranked charges in',listing/'p0.csv')
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('out',type=Path,help='directory for the search data and list')
    a.add_argument('-j','--workers',type=int,default=4)
    a.add_argument('--demo',action='store_true',help='small test of the pipeline')
    main(a.parse_args())
