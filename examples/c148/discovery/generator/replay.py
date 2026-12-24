"""Replay a delivered fit directly from its parameters."""
import argparse,hashlib
from audit import *
def verify(dirpath,f):
    for line in (dirpath/f).read_text().splitlines():
        expected,name=line.split()
        actual=hashlib.sha256((dirpath/name).read_bytes()).hexdigest()
        if actual!=expected:raise RuntimeError('Checksum mismatch for '+name)
def cases(tag='interim'):
    path=root/'delivery'
    verify(path,tag+'.sha256')
    return json.loads((path/(tag+'_models.json')).read_text())
def numbers(q,short=True):
    m,u=Natural.load(q)
    U=m.array(u)
    assert np.allclose(U.transpose(1,0,2).conj(),U)
    assert np.array_equal(U[:,:,0],np.eye(m.e))
    assert np.max(abs(m.unpack(m.pack(u))-u))<1e-8
    for i,j,k in it.product(range(m.e),repeat=3):
        if min(i,j,k)<m.k and max(i,j,k)<m.e:
            assert U[i,j,k+1]==U[k,i,j+1]
    d=None
    if short and m.e<4 and m.N<=46 and 'used_words' not in q:
        d=extract_stats(m,u,K=m.K+2,N=max(34,m.N),rule=1.8)
    print(q['id'],'c=%.10f'%m.c,'n=%d'%m.n,'h',np.round(np.sort(u[:m.n])[:9],7))
    if m.e>=2 and m.n>=3:
        print('  |C112|=%.8f |C123|=%.8f'%(abs(U[0,0,2]),abs(U[0,1,3])))
    if d:print('  Fast moment RMS %.4g, next four orders %.4g'%(d['fit'],d['extra']))
    return d
def quick(tag='interim'):
    verify(root/'calibration'/'sealed','calibration.sha256')
    rows=cases(tag)
    print('File checksums OK')
    for q in rows.values():numbers(q)
    if tag!='interim':return
    ref=json.loads((root/'calibration'/'sealed'/'calibration.json').read_text())
    assert np.array_equal(rows['sealed']['v'],ref['gap275g0A4B0']['input']['v'])
    print('Sealed free fit matches the calibration record.')
    for d,w in [(4,2376/1843),(8,3450666069/39900893)]:
        inferred=ref['local_high']['G'][d][1]
        print('  Conditional |C44m|^2 at h=%d %.10f (absolute error %.2g)'%(d,inferred,abs(w-inferred)))
    for name in ['branch','branch55']:
        m,u=Natural.load(rows[name])
        S,T=fixedprobe(m,u)
        d,a,r=score(S,T)
        print(name,'two reserved packets, box 5.5, maximum relative error %.4g'%np.max(r))
def fixedprobe(m,u):
    p=PacketModel(m,u,box=5.5,dxq=.105,pmax=1.96)
    W,s,t=p.terms(m.words,HELD)
    return p.weighted(W,s,t)
def run():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mode',choices=('quick','blocks','packets','moments','all'),nargs='?',default='quick')
    cli.add_argument('case',nargs='?',default='branch55')
    cli.add_argument('--tag',default='interim')
    cli.add_argument('--box',type=float,default=8.)
    cli.add_argument('--dxq',type=float,default=.078)
    cli.add_argument('--pmax',type=float,default=2.24)
    cli.add_argument('--subset',default='all',help='all, used, held, or a comma-separated list such as 1434,1234')
    opt=cli.parse_args()
    if opt.mode=='quick':return quick(opt.tag)
    q=cases(opt.tag)[opt.case]
    numbers(q,short=False)
    subset=opt.subset
    if subset=='all':only=None
    elif subset in ('used','held'):
        only=q.get('used_words',q.get('words')) if subset=='used' else q.get('omit')
        if not only:raise ValueError('No '+subset+' words recorded for this case')
    else:only=subset.split(',')
    if only and not set(only)<=set(key(w) for w in words(q['k'],q['e'])):raise ValueError(only)
    if opt.mode in ('moments','all'):
        m,u=Natural.load(q,only=only,K=q.get('Kfit',q['K']))
        p,_=Natural.load(q,only=only,K=m.K+3,N=max(m.N,58))
        F,sc=fixedblocks(p,u,mp=True,bits=352)
        S,T=p.amps(p.array(u))
        size=abs(S[:,:,None]*F[p.fs]).sum(axis=1)+abs(T[:,:,None]*F[p.ft]).sum(axis=1)
        err=p.ev(u)
        rms=lambda a:np.mean(abs(a)**2)**.5
        print('GMP-352 series RMS %.7g, next six orders %.7g'%(rms(err[:,:m.L]),rms(err[:,m.L:])))
        for i,w in enumerate(p.words):
            print(' ',key(w),'relative L2 %.7g, absolute RMS %.7g, strength %.7g'%(
              np.linalg.norm(err[i])/max(1e-8,np.linalg.norm(size[i]/sc[i])),rms(err[i]),max(size[i]/sc[i])))
    if opt.mode in ('blocks','all'):
        d=check_blocks(q,only=only)
        print('Maximum relative discrepancy across 22 positions and selected words %.7g'%np.amax(d['rel']))
        for k,r in d['stats'].items():print('  ',k,r['peak'],r['abs_peak'],r['max_scale'])
    if opt.mode in ('packets','all'):
        d=check_packets(q,box=opt.box,dxq=opt.dxq,pmax=opt.pmax,only=only)
        print('Maximum relative discrepancy across 8 reserved packets and selected words %.7g'%np.amax(d['rel']))
        for k,r in d['stats'].items():print('  ',k,r['peak'],r['abs_peak'],r['max_scale'])
if __name__=='__main__':run()

