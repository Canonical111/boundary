"""Add matrix elements involving L_3 and R_3.
Keep the absent C_33m out of initialization except for the linear lift
from mixed products. Tabulations do not depend on any coupling.
"""
from surge import *
from stride import lift
PICKS=['w022_039ZM0D1','gap275g0A4B0C7','050_105R0F0T0D1','w012_045ZM0D1']
LOW=[4.78,3.31,3.24,5.04]
def row(name,tag='A',index=-1):
    return list(map(json.loads,open(cache_name(name,tag))))[index]
def build(idx,tag='third',n=20,steps=1681):
    idx=int(idx)
    name=PICKS[idx]
    q=row(name)
    z=lift(q,10,37,cut=.00006)
    z['id']=name
    path=tabulate(z,LOW[idx],105.,int(steps),int(n),tag,dict(box=8.6,dxq=.078,pmax=2.28),80)
    w=Waves(path)
    print(w.test(),w.test(2,11),flush=True)
    return w
if __name__=='__main__':build(*sys.argv[1:])

