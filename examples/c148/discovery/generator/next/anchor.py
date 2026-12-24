"""Refresh a high-precision table directly at a previously fitted point."""
from bring import *
def anchor(name,e=3,n=16,sub='a',K=40,N=115,bits=768,H=72.,degree=1,part=0,procs=1,step=5.e-7):
    if name.startswith('G1'):
        q=seeds(n=10)[name]
        q['v'][:10]=[1.2,3.,3.2,4.,5.,7.2,8.,9.2,10.,10.2]
    else:q=seeds(pattern='fuse*' if n>12 else 'scan*',n=n)[name]
    loc=save_start(sub+Path(name).stem,q)
    produce(loc,e,K,N,bits,H,degree,part,procs,step)
if __name__=='__main__':
    a=sys.argv
    for name in a[1].split(','):anchor(name,*[t(s) for t,s in zip([int,int,str,int,int,int,float,int,int,int,float],a[2:])])

