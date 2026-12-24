"""Only the first n light levels are protected. Start every higher
coupling afresh on a common positive matrix mesh. Check convergence of
the positive completions without assigning the proposed higher levels.
"""
from light_charge import *
def light(c,out,n=10,K=32,reg=1.e-10,cut=None,steps=236,passes=2,nd=960,power=1.,low=None,prior=None,quiet=False,**kw):
    if cut is None:cut=smallcut(n)
    B,q=get(c)
    name=q['base']
    if low is None:
        s=preparation(c,n,K,3,cut,reg,'rev',source=(B,q))
        low=s.fit;low.update(base=name)
        print('light init',name,n,K,reg,cut,s.score,'maxshift%.3g'%max(abs(np.array(low['extshift']))),flush=True)
    return solve_atoms(name,out,e=3,n=n,K=K,reg=reg,base='a',steps=steps,weight=power,passes=passes,
               cut=cut,quiet=quiet,low=low,prior=prior,gridsteps=nd,bank=B,**kw)
def parse(c):
    if c.startswith('w'):return key_c(float(c[1:]))
    if c.startswith('G'):return c
    return float(c)
if __name__=='__main__':
    a=sys.argv
    for c in map(parse,a[1].split(',')):
        light(c,*[t(s) for t,s in zip([str,int,int,float,float,int,int,int,float],a[2:])])

