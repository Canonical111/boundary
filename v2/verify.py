"""Cross-check the v2 numerical archive against the original release, without fitting."""
import csv
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from math import isclose
from pathlib import Path

import check_labels
from build_viewer import build

HERE = Path(__file__).resolve().parent


def rows(name):
    with (HERE / (name + '.csv')).open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


def fields(table, *keys):
    return Counter(tuple(r[k] for k in keys) for r in table)


def check_search():
    old = rows('../data/search/promoted_fits')
    accepted = [r for r in old if r['stable'] == '1']
    latest = rows('data/line-fits')
    assert len(old) == 2048 and len(latest) == len(accepted) == 678
    assert fields(accepted, 'batch', 'id', 'c12', 'e12', 'dc') == fields(
        latest, 'batch', 'attempt', 'c', 'rms', 'last_change')
    assert fields(rows('../data/search/windows'), 'c', 'blocks', 'fits') == fields(
        rows('data/line-windows'), 'median_c', 'batches', 'fits')
    print('678 accepted starts and recurrent windows agree with the search archive.')


def check_spectra():
    keys = {r['theory']: r for r in rows('data/catalogue')}
    scalars = rows('data/scalars')
    old = {(r['theory'], r['i']): r for r in rows('../data/legacy/relevant_scalars')}
    assert len(scalars) == len(old) == 65
    for r in scalars:
        index = keys[r['theory']]['companion_key'], r['rank']
        assert isclose(float(old[index]['Delta_work']), float(r['Delta_bootstrap']),
                       rel_tol=0, abs_tol=1e-12), index
    assert len(rows('data/modular-bands')) == 547
    assert len(rows('data/light-primaries')) == 321
    for r in rows('data/modular-counts') + rows('additional/modular'):
        assert Fraction(r['upper']) < Fraction(r['cost']), r
    audit = rows('checks/lattice-audit')
    assert len(audit) == len(keys) == len({r['theory'] for r in audit})
    for r in audit:
        assert r['source'] == keys[r['theory']]['source_id']
    assert {r['theory'] for r in rows('checks/first-twists-by-spin')} == set(keys)
    assert len(rows('checks/lattice-levels')) == 415
    assert len(rows('data/branes')) == 384
    assert sum(int(r['checked_range']) for r in rows('data/branes')) == 78
    print('Scalar ranks, labels, 321 light primaries, 547 bands and 384 branes checked.')


def check_statistics():
    assert len(rows('data/spacings')) == 651
    for theory in ('T1', 'T2'):
        space = [r for r in rows('data/spacings') if r['theory'] == theory]
        hist = [r for r in rows('data/spacing-bins') if r['theory'] == theory]
        assert sum(int(r['count']) for r in hist) == len(space)
        for i, r in enumerate(hist):
            right = float(r['right']) if i + 1 < len(hist) else float('inf')
            count = sum(float(r['left']) <= float(q['s']) < right for q in space)
            assert count == int(r['count']), r
    for s in rows('data/lattice-comparisons'):
        data = [r for r in rows('data/lattice-levels')
                if (r['theory'], r['chi']) == (s['theory'], s['chi'])]
        assert len(data) == 16
        for r in data:
            assert abs(float(r['TNR']) - float(r['forecast']) - float(r['difference'])) < 1e-12
        for first, n in [(True, 5), (False, 11)]:
            errors = [abs(float(r['difference'])) for r in data
                      if (int(r['spin']) == 0 and int(r['rank']) <= 5) == first]
            assert len(errors) == n and abs(sum(errors)/n - float(s['mean' + str(n)])) < 1e-12, s
    print('Spacing histograms and all 15 lattice comparisons reconstructed.')


def check_additional():
    extra = {r['spectrum']: r for r in rows('additional/candidates')}
    assert set(extra) == {'P116', 'P116hat'}
    assert set(extra).isdisjoint(r['source_id'] for r in rows('data/catalogue'))
    for name, r in extra.items():
        other = r['proposed_Z2_orbifold']
        assert name != other and extra[other]['proposed_Z2_orbifold'] == name
        assert extra[other]['c_fit'] == r['c_fit']
        assert {x['chi'] for x in rows('additional/lattice-projected')
                if x['spectrum'] == name} == {'28', '32', '36'}
        assert sum(x['spectrum'] == name for x in rows('additional/lattice-fixed')) == 1
    print('Additional pair is separate from the paper catalogue. Both lattice tests retained.')


def check_strips():
    import numpy as np

    branes = {r['label'] for r in rows('data/branes') if r['theory'] == 'T1'}
    pairs = {tuple(sorted((r['first'], r['second']))): r for r in rows('t1/pairs')}
    assert set(pairs) == set(combinations_with_replacement(sorted(branes), 2))
    for fit, gap in [('primary', 'gap'), ('alternative', 'gap_alt')]:
        with np.load(HERE / 't1' / (fit + '.npz'), allow_pickle=False) as a:
            assert set(a['labels']) == branes
            assert a['z'].shape == (45, len(a['D']))
            offsets, h = a['offset'], a['h']
            assert len(offsets) == len(pairs) + 1 and offsets[0] == 0 and offsets[-1] == len(h)
            assert np.all(np.diff(offsets) > 0) and np.all(h > 0)
            names = [tuple(sorted(pair)) for pair in zip(a['first'], a['second'])]
            assert len(names) == len(pairs) == 1035 and set(names) == set(pairs)
            for i, name in enumerate(names):
                record = pairs[name]
                assert int(record['vac']) == (name[0] == name[1])
                assert abs(min(h[offsets[i]:offsets[i+1]]) - float(record[gap])) < 1e-10, name
    print('Both T1 arrays cover the same 1,035 strips and reproduce their gaps.')


if __name__ == '__main__':
    import sys
    if not __debug__:
        raise SystemExit('Run without -O to enable checks.')
    check_labels.check()
    assert build() == (HERE / "spectra.html").read_text(encoding="utf-8"), "Rebuild spectra.html"
    check_search()
    check_spectra()
    check_statistics()
    check_additional()
    if '--strips' in sys.argv:
        check_strips()
