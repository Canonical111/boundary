"""Record the lattice inputs, measurement choices and ordinary-only estimates.

All filenames are under the isolated lattice tree. No cross-project reads.
The content hashes serve to catch accidental modification after unblinding.
"""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json
import numpy as np
from ordinary import get
from fixed import settings

FILE=Path('results/lattice_freeze.json')


def sha(path):
    with open(path,'rb') as file: return hashlib.file_digest(file,'sha256').hexdigest()


def source(tag):
    return Path('runs')/(tag+'.npz')


def tensor(tag,i):
    return Path('runs')/tag/f's{i:02}.npz'


def record(tag,points):
    a=get(tag)
    points=sorted(set(map(int,points)))
    assert all(3<=i<=a['n'][-1] for i in points)
    ss=set(points)
    for i in points:
        if i>=5: ss.add(i-1)
    return dict(tag=tag,sha256=sha(source(tag)),options=settings(a),p=a['p'].tolist(),
                projected='shift' in a,points=points,
                tensors={str(i):sha(tensor(tag,i)) for i in sorted(ss)})


def freeze(grid,estimators,inputs):
    rules=[Path('PROTOCOL.md'),Path('notes/blind-predictions.md')]
    files={str(p):sha(p) for p in rules+list(map(Path,inputs))}
    doc=dict(saved_utc=datetime.now(timezone.utc).isoformat(),parameters=estimators,
             files=files,runs={tag:record(tag,pts) for tag,pts in grid.items()})
    with open(FILE,'x') as out: json.dump(doc,out,indent=2,sort_keys=True)
    print(FILE,sha(FILE))


def validate(tag,points):
    doc=json.loads(FILE.read_text())
    row=doc['runs'][tag]
    assert set(map(int,points))<=set(row['points'])
    if row['sha256']!=sha(source(tag)): raise ValueError(f'changed trajectory {tag}')
    for i,h in row['tensors'].items():
        if h!=sha(tensor(tag,int(i))): raise ValueError(f'changed tensor {tag} {i}')
    return doc
