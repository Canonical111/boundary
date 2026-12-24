"""Where does a truncated crossing fit need another state?
At each extra h project out independent displacements of ALL the
retained light labels and vertices, and allow either parity, with a
positive or diagnostic negative outer product in that response.
Compare with a nonlinear refit after adding the state.
"""
from mass4 import *
from weak import features,one
from fused import highmodel
from fifth import bank5,parse
def selected(src,c,e,K,ep,omitted=False):
    a=readrows(fits/(src+'.jsonl'))
    return next(q for q in reversed(a) if q['c']==c and q['e']==e and q['K']==K and q.get('regularization')==ep and
                     not (q.get('omitted',False)!=omitted) and q.get('stage','full')=='full')
def initial(q,large=False):
    c=q['c'];e=q['e'];K=q['K'];ep=q['regularization']
    B=bank5(c,large) if e==5 else base(c,e,large)
    E=env(B,q['cut'],K,e)
    s=system(E,K,e)
    D=Low(E.b,q,q['n'],K,mode='rev')
    W=hat(s,ep)
    D.T=s.T
    z=D.solve(W,s.T,gap=q['cut'],steps=72,bound=.00011)
    r,J=D.raw(D.y[D.active],True)
    J=W@J
    p=la.norm(J,axis=0);p=np.maximum(p,1.e-30)
    Q,sig,_=la.svd(J/p,full_matrices=False)
    Q=Q[:,sig>2.e-13*sig[0]]
    y=W@r;y-=Q@(Q.T@y)
    print(c,e,K,ep,'cost',q.get('cost'),z['cost'],'postproj',la.norm(y),'minsv',sig[-1],'bycount',
        np.round([la.norm(y[s.count==j]) for j in range(5)],3),flush=True)
    return B,s,D,W,Q,y
def locate(q,out,interval=(6.92,19.5,.091),large=0,signs=(1,-1),parities=(0,1),starts=1):
    _,s,D,W,Q,y=initial(q,large)
    K=q['K'];e=q['e'];ep=q['regularization'];c=q['c']
    hh=np.arange(*interval);results=[]
    for i in range(0,len(hh),10):
        h=hh[i:i+10]
        for im,(A,labs,ij) in enumerate(features(D.chart,h,D.y[:e])):
            if im not in parities:continue
            R=W@A.transpose(1,0,2).reshape(A.shape[1],-1)
            R-=Q@(Q.T@R)
            Z=R.reshape(-1,len(h),len(ij[0])).transpose(1,0,2)
            for j,p in enumerate(h):
                for sign in signs:
                    gain,size,mom=one(y,Z[j],ij,sign=sign,starts=starts)
                    r=dict(c=c,e=e,n=q['n'],K=K,eps=ep,h=float(p),cost=float(la.norm(y)),
                        parity=1-2*im,sg=sign,gain=float(gain),size=float(size),direction=mom.tolist(),labels=labs)
                    saverec(out,r)
                    results.append(r)
        if i%40==0:
            print('through',round(h[-1],4),'best',round(max(z['gain'] for z in results),3),flush=True)
    for im in parities:
        for sign in signs:
            res=sorted([z for z in results if z['sg']==sign and z['parity']==1-2*im],key=lambda t:-t['gain'])
            pp=[]
            for t in res:
                if all(abs(t['h']-k[0])>.25 for k in pp):pp.append([t['h'],t['gain'],t['size']])
                if len(pp)>=5:break
            print('rank one, parity',1-2*im,'sign',sign,np.round(pp,5),flush=True)
    return results
def refit(q,item,out,large=0,steps=110,box=.13):
    B,s,D,W,Q,y=initial(q,large)
    z=dict(**D.m.export(D.m.unpack(D.y)),anti=D.anti.tolist(),sign=D.sign.tolist(),base=q['base'])
    old=q['v'][:q['n']]
    level=1+int(np.searchsorted(z['v'][:q['n']],item['h']))
    assert level>q['e']
    seed=highmodel(z,[(item['h'],item['parity'],item['labels'],item['direction'])])
    d=OneMass(s.E.b,seed,seed['n'],q['K'],level,False,negative=item['sg']<0)
    x=d.initial()
    x,r=d.solve(W,x,s,steps=steps,box=box,free=False)
    r.update(base=q['base'],regularization=q['regularization'],cut=q['cut'],new=item)
    saverec(out,r)
    print('pole',item['parity'],item['sg'],'h0,h',item['h'],r['v'][level-1],'R',r['residue'],
          'score',r['cost'],'steps',r['steps'],'shift',max(map(abs,r['extshift'])),flush=True)
    return r
if __name__=='__main__':
    a=sys.argv
    q=selected(a[2],float(a[3]),int(a[4]),int(a[5]),float(a[6]))
    if a[1]=='scan':
        locate(q,a[7],*[t(s) for t,s in zip([lambda a:tuple(map(float,a.split(','))),int,
            lambda a:tuple(map(int,a.split(','))),lambda a:tuple(map(int,a.split(','))),int],a[8:])])
    elif a[1]=='refit':
        z=readrows(fits/(a[7]+'.jsonl'))
        for term in a[9:]:
            p,sg,h=map(float,term.split(','))
            r=min([v for v in z if v['parity']==p and v['sg']==sg and v['e']==q['e'] and v['c']==q['c']],
                  key=lambda v:abs(v['h']-h))
            refit(q,r,a[8])

