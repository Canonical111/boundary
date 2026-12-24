"""Generate a separate, preregistered low-weight control from the untouched core.
This script copies source code only. It never opens a fit or a catalogue.
"""
from pathlib import Path
import difflib, hashlib, json
from datetime import datetime, timezone
HERE=Path(__file__).resolve().parent
src=HERE/'blind'
dst=HERE/'broad'
changes={
'engine.py':[(',.5,self.hi,int(38',',1./32.,self.hi,int(38'),('floor=1.):','floor=1./16.):'),
             ('lo[:m.n]=1.;','lo[:m.n]=1./16.;')],
'search.py':[('314159265','271828182'),('rng.uniform(1.,3*K,n)','rng.uniform(1./16.,3*K,n)'),
             ('return (x>1. and','return (x>1./16. and')],
'run.py':[('PLAN=[(0,b) for b in range(32)]+[(p,b) for b in range(16) for p in (1,2)]',
           'PLAN=[(0,b) for b in range(32)]')]}
note="""# Allow relevant boundary fields

Separate comparison to the primary protocol in ../blind/protocol.md. This run uses the
same equations, promotion and recurrence rules. It cannot change the primary catalogue.
All assumptions and schedules of population 0 are identical except for the following.

* Use only this new population 0, batches 0 through 31, 4096 trials each. It uses
  a new master seed 271828182. The two robustness populations of the primary run do
  not enter this additional experiment.
* Draw all nonvacuum weights independently and uniformly from [1/16,3K] before
  sorting. There is no stability gap. The numerical floor for probes and unrestricted
  exchanges is 1/16 in every optimization and the pair eligibility test. The internal
  interpolation domain starts at 1/32. The original ordering buffer for nonprobes in
  the three-field fit remains. In the numerical Laguerre row scale use max(A,1),
  already implemented in the primary kernel, when light external weights make A<1.
* The four-point systems, batch budget, K values, solver schedules, diversity cuts,
  training-only scores and charge-only recurrence are unchanged. Score the resulting
  independent catalogue separately, after the same automatic freeze. Do not combine
  these votes with the main votes.

The source-only patch is in ../broad.patch and can be rebuilt with ../broaden.py.
"""
if __name__=='__main__':
    dst.mkdir(exist_ok=True)
    (dst/'src').mkdir(exist_ok=True)
    diff=[];files={}
    def write(path,s):
        if path.exists():assert path.read_text()==s
        else:path.write_text(s)
        files[str(path.relative_to(HERE))]=hashlib.sha256(s.encode()).hexdigest()
    for path in sorted([*src.glob('*.py'),*src.glob('src/*.cpp')]):
        name=str(path.relative_to(src))
        s=t=path.read_text()
        for u,v in changes.get(name,[]):
            assert u in t
            t=t.replace(u,v)
        write(dst/name,t)
        if t!=s:diff.extend(difflib.unified_diff(s.splitlines(True),t.splitlines(True),'blind/'+name,'broad/'+name))
    write(dst/'protocol.md',note)
    write(HERE/'broad.patch',''.join(diff))
    lock=HERE/'BROAD_LOCK.json'
    if lock.exists():assert json.loads(lock.read_text())['files']==files
    else:lock.write_text(json.dumps(dict(utc=datetime.now(timezone.utc).isoformat(),files=files),indent=2)+'\n')
