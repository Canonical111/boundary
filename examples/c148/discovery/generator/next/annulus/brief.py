"""Small independent annulus diagnostic. All numbers conditional on
complete multiplicity-one lists below H. No constraint enters crossing.
Use exact trace for reference control. Search x without any use of
the closed channel reference. Re-check the dual at a slightly larger gap.
"""
from mpedge import *
from csv import DictWriter
def certified(C,add='1e-8'):
    f=checksign(C,s=C.y[0]+mp(add)*C.A.x/2)
    if not f.ok:return None
    # Push both dual inequalities strictly into the allowed halfspaces.
    # This avoids decisions based on the sign of a very small roundoff
    # error at the two endpoint cancellations.
    A=C.A;T=f.T[:];E=mp('1e-34')*abs(f.m)
    T[0]+=E;T[1]+=E
    O=transform(A.B,T);Z=expand(O,A.Z)
    # T at y>=s is increased. On the bulk vacuum T(0)-exp(-x)T(x)
    # increases, and the degree-one open transform decreases at high z.
    V=linear(A.V,T);M=linear(A.M,T)
    if not (M<0 and V>0 and max(Z)<0):return None
    return dict(bound=float(2*f.s/A.x),negative=float(M),vacuum=float(V),open=float(max(Z)))
def tests(case,n,r,h=None):
    if h is None:c,h=get(case,n)
    else:c=case
    H=max(h)+.05
    out=[]
    for factor in [9.05,9.7,10.25,10.78]:
        x=factor*H/r
        try:
            C=one(c,h,x,r,H);d=result(C)
            extra=certified(C)
            if extra is None:continue
            rec=dict(case=case,n=n,r=r,H=H,x=x,g=d['g'],upper=extra['bound'],open_endpoint=d['endpoint'])
            for j in range(3):rec.update({'D%d'%(j+1):d['D'][j],'b2_%d'%(j+1):d['weight'][j]})
            out.append(rec)
        except (ValueError,ArithmeticError):pass
    if not out:return None
    return min(out,key=lambda a:a['upper'])
def run():
    data=[]
    for case in [1.1485,1.15,1.153,'orb']:
        for n in [10,16,24]:
            for r in [7,11,16,21]:
                a=tests(case,n,r)
                if a:
                    print(case,n,r,np.round([a['g'],a['upper'],a['D2'],a['D3']],7),flush=True)
                    data.append(a)
    for n in [16,24]:
        _,h=get(1.15,n)
        for t in (([4.88],'+weak'),([],'-20') if n==24 else ([6.810234],'+copy')):
            z=np.sort(np.r_[h,t[0]]) if t[0] else np.delete(h,19)
            a=tests(1.15,len(z),16,z)
            if a:
                a.update(case='1.15'+t[1],n=n)
                data.append(a)
                print(a,flush=True)
    with (store/'gap_checks.csv').open('w',newline='') as f:
        p=DictWriter(f,fieldnames=data[0].keys());p.writeheader();p.writerows(data)
if __name__=='__main__':run()

