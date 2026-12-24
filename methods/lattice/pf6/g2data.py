"""Consolidate passive spectra, preserving every observed multiplicity."""
from pathlib import Path
import numpy as np
from g2helix_check import probe
import csv,sys
def write(name,rows):
    with open('results/g2'+name+'.csv','w') as f:
        out=csv.DictWriter(f,fieldnames=rows[0]);out.writeheader();out.writerows(rows)
sname={'E':'P+','O':'P-','T':'T+','U':'T-'}
def records():
    rows=[]; levels=[]; extra=[]
    for path in sorted(Path('runs').glob('g2*/g2h*.npz')):
        tag=path.parent.name
        n,k,q,count=map(int,path.stem[3:].split('_'))
        try:
            with np.load(path) as a: z={key:a[key] for key in a.files}
            with np.load(f'runs/{tag}.npz') as a: p={key:a[key] for key in a.files}
        except Exception as e:
            print(path,e);continue
        if not count:continue
        idx=np.where(p['n']==n)[0][0]
        head=dict(tag=tag,n=n,k=k,kq=q,count=count)
        row=dict(**head,cdouble=p['c'][idx],**probe(z),**{key:z[key] for key in ('c24','c25','c45','err','errq')})
        row.update(dr=p['dr'][idx] if 'dr' in p else 0.)
        rows.append(row)
        values={}
        for key in 'EOTU':
            for j,(s,d,t) in enumerate(zip(z['s'+key],z[key],z['phase'+key])):
                levels.append(dict(**head,sector=sname[key],spin_mod_5=s,Delta=d,phase_error=t,index=j+1))
            for s in ([.5,1.5] if key=='U' else [0,1,2]):
                for j,d in enumerate(z[key][z['s'+key]==s]):
                    values[key+str(int(2*s))+str(j+1)]=d
        extra.append({**row,**values})
    write('charges',rows)
    write('levels',levels)
    return extra
def display(a):
    keys=a or ['c','cdouble','cP_truncated','cG_truncated','E01','O01','T01','E04','O03','T04','O23','E24','T23']
    rows=records()
    print('tag        '+' '.join(k[:8].rjust(8) for k in keys))
    for z in rows:
        print(z['tag'].ljust(6),str(z['n']).rjust(2),' '.join('%8.5f'%z.get(k,np.nan) for k in keys))
if __name__=='__main__': display(sys.argv[1:])
