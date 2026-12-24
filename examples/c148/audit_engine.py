"""Audit one finite model, using only Python and gmpy2.

    python audit_engine.py model.json [--N 90] [--bits 656] [--extra 4]

The original fit file and its spectral parameters are the only data
input. No imports from the optimizer, kinematic tables or prior studies.
Derivative orders are in the Laguerre basis at the symmetric point.
"""
import argparse, csv, hashlib, itertools as it, json, math, sys
from pathlib import Path
import gmpy2 as gm
R=gm.mpfr

def read_model(raw):
    q=json.loads(raw);e,n=q['e'],q['n']
    assert q['k']==e and q['imag'] and (q['anti'][:e]==[1]*e or q.get('general_parity'))
    assert len(q['anti'])==n and set(q['anti'])<=set([-1,1])
    c=R(8)/7 if q['c']==8/7 else R(q['c'])
    assert 1<c<25
    h=[R(0)]+list(map(R,q['v'][:n]))
    assert len(h)==n+1 and min(h[1:])>0
    fields=range(1,e+1)
    # Values are stored in order of first use of the sorted index triple.
    vals=iter(q['v'][n:]);entries={}
    pair={}
    for p in range(n+1):
        for i,j in it.product(fields,repeat=2):
            if p==0:
                pair[i,j,0]=gm.mpc(int(i==j))
                continue
            k=tuple(sorted((i,j,p)))
            if k not in entries:
                real=R(next(vals))
                imag=R(next(vals)) if k[0]<k[1]<k[2] else R(0)
                entries[k]=gm.mpc(real,imag)
            z=entries[k]
            if math.prod(q['anti'][t-1] for t in k)==1:assert z.imag==0
            else:assert z.real==0
            pair[i,j,p]=z if ((i>j)+(i>p)+(j>p))%2==0 else z.conjugate()
    assert next(vals,None) is None
    return q,c,h,pair

def labels(e):
    def canonical(w):
        orbit=[w[i:]+w[:i] for i in range(4)]
        return min(orbit+[x[::-1] for x in orbit])
    return [w for w in it.product(range(1,e+1),repeat=4) if w==canonical(w)]

class Recurrence:
    """Meromorphic h recursion, with both m,n and n,m poles stored."""
    def __init__(self,c,N,L,even):
        self.N=N;self.L=L
        self.d=d=(c-1)/24
        self.pi=gm.const_pi();self.base=16*gm.exp(-self.pi)
        self.step=2 if even else 1
        b=gm.mpc(gm.sqrt(d),gm.sqrt(1-d))
        def momentum(i,j):
            return gm.mpc((i+j)*b.real,(i-j)*b.imag)/2
        self.data=[]
        for level in range(self.step,N+1,self.step):
            for m in range(1,level+1):
                if level%m:continue
                n=level//m
                pole=d-momentum(m,n)**2 if level>1 else gm.mpc(0)
                denom=gm.mpc(2)
                for i,j in it.product(range(1-m,m+1),range(1-n,n+1)):
                    if (i,j) not in ((0,0),(m,n)):denom*=2*momentum(i,j)
                half=[momentum(i,j)**2 for i,j in it.product(range(1-m,m,2),range(1-n,n,2))
                      if i>0 or (i==0 and j>0)]
                self.data.append((level,pole,self.base**level/denom,half))
        self.denom=[]
        for k,r,_,_ in self.data:
            self.denom.append([1/(r+k-s) for j,s,_,_ in self.data if j+k<=N])
        self.poles=[v[1] for v in self.data]
        self.kernel_cache={}
    def residues(self,ext):
        a,b,g,f=ext
        def product(x,y,half):
            X=(x-y)**2;Y=2*(x+y-2*self.d)
            return math.prod(X+s*(Y+s) for s in half)
        Rk=[pref*product(a,b,L)*product(g,f,L)*((b-a)*(g-f) if k%2 else 1)
            for k,_,pref,L in self.data]
        # At each descendant level keep all residues of that coefficient.
        res=[[] for _ in range(self.N+1)]
        for t in range(self.step,self.N+1,self.step):
            for (k,*_),u,inv in zip(self.data,Rk,self.denom):
                if k>t:break
                res[t].append(u if t==k else u*sum(x*y for x,y in zip(inv,res[t-k])))
        return res
    def coeff(self,res,h):
        if h not in self.kernel_cache:
            self.kernel_cache[h]=[1/(h-w) if h!=w else gm.mpc(0) for w in self.poles]
        inv=self.kernel_cache[h]
        return [R(1)]+[sum((x*y for x,y in zip(inv,r)),gm.mpc(0)).real for r in res[1:]]
    def channel(self,ext,terms):
        # Unnormalized Laguerre polynomials, with normalization applied
        # only to the summed channel. The weights include both vertices.
        A=2*sum(ext)-6*self.d
        assert A>1
        res=self.residues(ext)
        acc=[R(0)]*self.L
        for h,weight in terms:
            if not weight:continue
            base=weight*(self.base**h)
            for k,value in enumerate(self.coeff(res,h)):
                if not value:continue
                x=2*self.pi*(h-self.d+k)
                z=base*value
                v=R(0);u=R(1)
                for j in range(self.L):
                    acc[j]+=z*u
                    v,u=u,((2*j+A-x)*u-(j+A-1)*v)/(j+1)
        factor=R(1)
        for j in range(1,self.L):
            factor*=j/(j+A-1)
            acc[j]*=gm.sqrt(factor)
        return acc

def evaluate(path,N,bits,extra=4,single=None,quiet=False):
    with gm.context(precision=bits):
        raw=Path(path).read_bytes()
        q,c,h,C=read_model(raw);e=q['e'];K=q['metadata']['K']
        L=2*K+extra
        kernels={};bars={};sums={}
        def kernel(ext):
            even=ext[0]==ext[1] or ext[2]==ext[3]
            if even not in kernels:kernels[even]=Recurrence(c,N,L,even)
            return kernels[even]
        def norm(w):
            avg=sum(h[i] for i in w)/4
            if avg not in bars:
                v=kernel([avg]*4).channel([avg]*4,[(R(0),R(1))])
                bars[avg]=[gm.sqrt(1+a*a) for a in v]
            return bars[avg]
        def channel(i,j,k,l):
            a=(i,j,k,l)
            if a not in sums:
                ext=[h[u] for u in a]
                terms=[]
                for p,r in enumerate(h):
                    x=C[i,j,p]*C[k,l,p]
                    if math.prod(q['anti'][t-1] for t in a)<0:x=x*gm.mpc(0,-1)
                    assert x.imag==0
                    if x.real:terms.append((r,x.real))
                sums[a]=kernel(ext).channel(ext,terms)
            return sums[a]
        rows=[];names=[''.join(map(str,w)) for w in labels(e)]
        assert names==q['words']
        for w,name in zip(labels(e),names):
            if single and (single!=name if isinstance(single,str) else name not in single):continue
            i,j,k,l=w
            s=channel(i,j,k,l);t=channel(l,i,j,k)
            for m,den in enumerate(norm(w)):
                if m%2==int(math.prod(q['anti'][t-1] for t in w)<0) and (i==k or j==l):continue
                value=(s[m]-(-1)**m*t[m])/den
                rows.append(dict(word=name,order=m,r=float(value)))
            if not quiet:print(name,len(rows),'rows',flush=True)
        assert rows
        if not single and not extra%2:assert len(rows)==((sum(1+int(i!=k and j!=l) for i,j,k,l in labels(e))))*(K+extra//2)
        return rows,q,hashlib.sha256(raw).hexdigest()

def summarize(rows,model):
    m=model['metadata'];k=2*m['K']
    mode=m.get('holdout','')
    if m['id'].startswith('inside_'):mode='inside'
    if m['id'].startswith('omit_'):mode='middle'
    def skip(t):
        if mode=='inside':return t['order'] in (10,11,14,15)
        if mode=='middle':return t['order'] in (14,15)
        if mode=='1313':return t['word']=='1313'
        if mode=='block4':return t['word'].count('4')>2
        return False
    for name,pred in [('fit',lambda t:t['order']<k and not skip(t)),
                      ('omitted',lambda t:t['order']<k and skip(t)),('next',lambda t:t['order']>=k)]:
        a=[t for t in rows if pred(t)]
        if a:
            d=max(a,key=lambda t:abs(t['r']))
            print(name,len(a),'RMS %.9g'%math.sqrt(math.fsum(t['r']**2 for t in a)/len(a)),
                  'largest',d['word'],d['order'],'%.9g'%d['r'])
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file',type=Path)
    parser.add_argument('--N',type=int,default=90)
    parser.add_argument('--bits',type=int,default=656)
    parser.add_argument('--extra',type=int,default=4)
    parser.add_argument('--word')
    parser.add_argument('--compare',type=Path)
    parser.add_argument('--quiet',action='store_true')
    args=parser.parse_args()
    rows,q,digest=evaluate(args.file,args.N,args.bits,args.extra,args.word,args.quiet)
    print(q['metadata']['id'],digest)
    print('c',q['c'],'probes',q['e'],'exchanges',q['n'],'N',args.N,'bits',args.bits)
    summarize(rows,q)
    if args.compare:
        with args.compare.open() as f:
            old={(a['word'],int(a['order'])):float(a['r']) for a in csv.DictReader(f)}
        err=max(abs(a['r']-old[a['word'],a['order']]) for a in rows)
        print('maximum row difference',err)
        assert err<1.e-14
if __name__=='__main__':main()
