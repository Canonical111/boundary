"""High resolution checks on the light data using the first 112 rather
than 72 or 80 crossing coordinates and 150 levels. No heavier position
or coupling is used to initialize the quadrature. Control starts with
the known spectrum; charges of the candidate are evaluation points.
"""
from light_positive import *
args56=(3,56,150,1024,91.,1)
def fname(c):
    return 'G1A0' if c=='orb' else key_c(float(c))
def label(c):
    return 'starts/z'+Path(fname(c)).stem+'.json'
def center(c):
    nm=fname(c)
    if c=='orb':
        q=baseline('starts/aG1A0.json')
        return dict(q,base=nm)
    B,q=get(c)
    a=preparation(c,10,40,3,12.62,1.e-12,'rev',source=(B,q))
    return dict(a.fit,base=nm)
def generate(c,part=0,procs=1,step=3.e-7):
    file=label(c)
    if not (work/file).exists():
        q=center(c);save_start(Path(file).stem,q)
    q=baseline(file)
    print(c,file,np.round(q['v'][:6],11),flush=True)
    produce(file,*args56,part,procs,step)
def b56(c,degree=1):
    return Balanced(label(c),*args56[:-1],degree)
def low56(c,n=10,K=52,reg=1.e-11,cut=None,steps=168,passes=2,out=None,nd=1760,power=1.,slope=.72,gauss=32,prior=None,**kw):
    name=fname(c)
    if cut is None:cut=10.63 if c=='orb' else smallcut(n)
    B=b56(c)
    q=baseline(label(c))
    mode='orb' if c=='orb' else 'rev'
    a=preparation(c,n,K,3,cut,reg,mode,source=(B,q))
    low=dict(a.fit,base=name)
    print('K56 light',c,n,K,reg,cut,a.score,'maxshift%.3g'%max(abs(np.array(low['extshift']))),flush=True)
    if out is None:out='hi%d_n%d_'%(K,n)+Path(name).stem
    return solve_atoms(name,out,e=3,n=n,K=K,reg=reg,base='z',steps=steps,weight=power,passes=passes,
               cut=cut,low=low,prior=prior,gridsteps=nd,bank=B,gauss=gauss,slope=slope,**kw)
if __name__=='__main__':
    a=sys.argv
    for s in a[1].split(','):
        c=s if s=='orb' else float(s)
        if a[2]=='table':generate(c,*map(int,a[3:]))
        if a[2]=='fit':low56(c,*[t(s) for t,s in zip([int,int,float,float,int,int,str,int,float,float,int],a[3:])])

