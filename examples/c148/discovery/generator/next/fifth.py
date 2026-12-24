"""Fifth external primary. The table center uses the previous
four-field fit, including its prediction for h5. No fifth-external
vertex or unmeasured high data from a previous trial are loaded.
All previous and new dimensions are adjustable in this comparison.
"""
from challenge4 import *
def parse(s):return s if s=='orb' else float(s)
def file5(c):return file4(c) if c==8/7 else 'starts/r5'+Path(fname(c)).stem+'.json'
spec5=(5,32,104,928,67.,1)
big5=(5,44,132,1152,82.,1)
def bank5(c,large=0,degree=1):
    return Balanced(file5(c),*(big5 if large else spec5)[:-1],degree)
def make(c,large=0,part=0,procs=1):
    name=file5(c)
    if not (work/name).exists():
        q=ladder_row(c,10,32,'full',1e-11)
        save_start(Path(name).stem,q)
    s=baseline(name)
    print(c,name,s['c'],np.round(s['v'][:6],11),flush=True)
    spec=big5 if large else spec5
    produce(name,*spec,part,procs,2.e-7)
if __name__=='__main__' and sys.argv[1]=='make':
    for c in map(parse,sys.argv[2].split(',')):make(c,*map(int,sys.argv[3:]))

def tag5(c,n=10,large=0):return 'lad5k%d_%s_%d'%(44 if large else 32,sub(c),n)
def read5(c,n,K,stage='full',ep=1.e-10,large=0,tag=None):
    if tag is None:tag=tag5(c,n,large)
    return ladder_row(c,n,K,stage,ep,tag=tag)
def first(c,n):
    if n<=16:return ladder_row(c,n,32,'full',1e-11)
    from profile_high import model
    q=model(c,4,n);assert q['n']==n
    return q
def ladder(c,n=10,large=0,ks=(16,20,24,28,32),eps=(1.e-7,1.e-9,1.e-10,1.e-11,1.e-12),
              tag=None,freeze=True,steps=66,bank=None,cut=None):
    start=perf_counter()
    if not tag:tag=tag5(c,n,large)
    if cut is None:
        from profile_high import gap
        cut=gap(c,n)
    B=bank if bank is not None else bank5(c,large)
    # Use the same h interpolation, recursion depth and convention for
    # every common kernel. Fit all four external labels before adding 5.
    prev=first(c,n)
    E4=env(B,cut,max(ks),4);E5=env(B,cut,max(ks),5)
    for K in ks:
        s4=system(E4,K,5);s5=system(E5,K,5)
        def one(s,d,trial,ep):
            q=measure(s,d,trial,ep,steps=steps,added=5)
            q.update(base=fname(c),case=str(c),extra=5)
            saverec(tag,q)
            if ep<=1.e-10:
                m=d.m
                print(c,n,K,trial,ep,'cost%.6g hold%.6g'%(q['cost'],q['holdscore']),
                    'C555%.11g'%(q['v'][m.keys[(5,5,5)]] if m.e==5 else 0.),
                    'Xmax%.4g'%q['maxX'],'dx%.3g'%max(abs(np.array(q['extshift']))),'h1%.11f'%q['v'][0],
                    'h5%.11f'%q['v'][4],'bnd',sum(abs(np.array(q['active']))),'sec%.1f'%(perf_counter()-start),flush=True)
            return q
        d4=Low(E4.b,prev,n,K,mode='rev')
        four={ep:one(s4,d4,'prev',ep) for ep in eps}
        if freeze:
            f=seed4(s5,four[eps[0]],added=5)
            old=np.r_[np.arange(n),np.array([j for t,j in f.m.keys.items() if t[1]<5])]
            for ep in eps:
                z=Low(E5.b,lift(four[ep],5),n,K,mode='rev')
                f.y[old]=z.y[old]
                one(s5,f,'new',ep)
        d=seed4(s5,four[eps[0]],added=5)
        pair={ep:one(s5,d,'pair',ep) for ep in eps}
        for ep in eps:
            # Release the held rows starting with the pair fit at the same
            # regularization. No continuation of the withheld equations.
            a,u=Natural.load(pair[ep])
            d.y[:]=a.pack(u)
            one(s5,d,'full',ep)
    return tag
def positive(c,n=10,K=24,occ=2,steps=156,ep=1.e-10,tag=None,weights=(1.,1.,.65,.36,.15),large=0,
             grid=1550,ng=17,source='',base='',spacing=.052):
    if not tag:tag='pos5k%d_%s_n%d_i%d'%(K,sub(c),n,occ)
    B=bank5(c,large)
    low=read5(c,n,K,'full' if occ==4 else 'pair',ep,large,tag=base or None)
    if source:
        q=readrows(fits/(source+'.jsonl'))[-1]
        assert q.get('occurrences',4)<=occ and q['c']==low['c'] and q['e']==5 and q['low']==n
        low=q
    else:q=None
    for j,w in enumerate(weights):
        opt=dict(lam=.00016*10**(-8*(1.-w)),minlam=10**(-13.-14.*(1.-w))) if w<1. else {}
        print('fit5',c,n,K,occ,w,flush=True)
        q=solve_atoms(fname(c),tag,e=5,n=n,K=K,reg=ep,base='r5',steps=steps,weight=w,passes=1,
          cut=low['cut'],low=low,prior=q,gridsteps=grid,bank=B,gauss=ng,slope=.79,occurrences=occ,mode='rev',
          quiet=False,spacing=spacing,**opt)
        report(q,B,added=5)
        low=q
    return q
def ints(s):return tuple(map(int,s.split(',')))
def floats(s):return tuple(map(float,s.split(',')))
if __name__=='__main__' and sys.argv[1]!='make':
    a=sys.argv
    for c in map(parse,a[2].split(',')):
        for n in ints(a[3]):
            if a[1]=='ladder':
                ladder(c,n,*[t(s) for t,s in zip([int,ints,floats,str,int,int],a[4:])])
            elif a[1]=='positive':
                positive(c,n,*[t(s) for t,s in zip([int,int,int,float,str,floats,int,int,int,str,str,float],a[4:])])
            else:raise ValueError(a[1])
