"""Summarize passive data using only internal lattice comparisons.

Compare ranks at fixed step and compare measured gaps by sector, |s| and rank.
Quoting a gap to four decimals in the CSV is for tracking its drift only.
"""
import numpy as np
from pathlib import Path
from g2data import records,write,sname
import sys
tags=['g2l24','g2l28']
def stats(data,partial=False):
    a={(r['tag'],r['n']):r for r in data if r['count']==36}
    # Keep one readout per tensor and charge. Only longer runs are used
    # to determine the central values in the late window.
    short=[(r,k) for r,k in a if r in tags and k>=28]
    chosen=[(r,k) for r,k in short if k>=34]
    if not partial: assert len(chosen)==8 and len(short)==11
    print('late window',chosen)
    def table(label):
        vals=np.array([a[t][label] for t in chosen])
        band=np.array([a[t][label] for t in short])
        return np.median(vals),band.min(),band.max()
    for key in ['c','cdouble','cP_truncated','cG_truncated','ZP','ZG','rotation_error','dr']:
        print(key,np.round(table(key),7))
    print('ratio',np.median([a[t]['ZG']/a[t]['ZP'] for t in chosen]))
    for tag in tags:
        if not any(r==tag for r,k in chosen):continue
        print(tag,[(k,round(a[r,k]['c'],7)) for r,k in short if r==tag])
    final=[]
    for sector,multiplicities in [('E',[9,7,5]),('O',[6,6,5]),('T',[8,7,5]),('U',[5,4])]:
        for spin,number in zip(([1,3] if sector=='U' else [0,2,4]),multiplicities):
            new=[]
            for j in range(1,number+1):
                key=sector+str(spin)+str(j)
                if not all(key in a[t] for t in short): continue
                x,lo,hi=table(key)
                dk=max([abs(a['g2s28',n][key]-a['g2s32',n][key]) for n in (16,18,20)
                        if ('g2s32',n) in a and key in a['g2s32',n] and key in a['g2s28',n]] or [0.])
                alt=abs(a['g2b24',21][key]-.5*(a['g2s24',20][key]+a['g2s24',22][key]))
                row=dict(sector=sname[sector],abs_spin=spin/2,rank=j,median=x,low=lo,high=hi,
                    chi28_32=dk,alternate=alt)
                for tag in tags:
                    row[tag]=np.median([a[t][key] for t in chosen if t[0]==tag] or [np.nan])
                final.append(row)
                new.append(f'{x:.5f}({max(x-lo,hi-x,dk,alt)*1000:.1f})')
            print(sector,spin/2,' '.join(new))
    write('summary',final)
    def sortedrows(secs):
        return sorted([row for row in final if row['sector'] in secs],key=lambda r:(r['abs_spin'],r['median']))
    write('periodic',sortedrows(['P+','P-']))
    write('gauged',sortedrows(['P+','T+']))
    write('twisted',sortedrows(['T+','T-']))
def axial():
    out=[]
    for fn in sorted(Path('runs').glob('g2*/g2axial*.npz')):
        z=np.load(fn)
        for k,f,c in zip(z['ks'],z['f4'],z['comp']):
            out.append(dict(tag=fn.parent.name,n=int(fn.stem[-2:]),k=k,f16=f,tilted=c[0],larger=c[1],four=c[2],pair=c[3]))
    write('axial',out)
    out=[]
    for fn in sorted(Path('runs').glob('g2*/g2wide*.npz')):
        z=np.load(fn)
        for k in z['ks']:
            if f'f{k}' not in z:continue
            for key in ('E','O','T','U','Eodd','Oodd','Todd'):
                for j,d in enumerate(z[key+str(k)]):
                    out.append(dict(tag=fn.parent.name,n=int(fn.stem[-2:]),rank=k,sector=sname[key[0]],
                        spin='half' if key=='U' else ('odd' if key.endswith('odd') else 'even'),index=j+1,Delta=d))
    write('wide',out)
if __name__=='__main__':
    stats(records(),len(sys.argv)>1)
    axial()
