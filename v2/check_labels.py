"""Verify the PRL numbering and the joins that identify each spectrum. Python 3.9+."""
import csv
from collections import Counter
from decimal import Decimal
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path

HERE = Path(__file__).resolve().parent

def read(name):
    with (HERE/'data'/(name+'.csv')).open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))

def check_t1_boundaries():
    rows = [r for r in read('branes') if r['theory'] == 'T1']
    mapping = read('T1-boundary-labels')
    branes = {r['label']:r for r in rows}
    labels = {r['label']:r for r in mapping}
    assert len(rows) == len(branes) == len(mapping) == len(labels) == 45
    assert len({r['legacy_label'] for r in mapping}) == 45
    assert set(branes) == set(labels)
    last_g = 0
    for i in range(1,16):
        orbit = f'A{i:02d}'
        plus, minus, fixed = [orbit + suffix for suffix in ('+', '-', '_0')]
        for name, pos, eta, n1, n2 in [(plus,'pair+',minus,fixed,''),
                                       (minus,'pair-',plus,fixed,''),
                                       (fixed,'dual',fixed,plus,minus)]:
            link, row = labels[name], branes[name]
            assert link['orbit'] == row['orbit'] == orbit
            assert link['position'] == row['position'] == pos
            assert (link['eta_image'], link['N_image_1'], link['N_image_2']) == (eta,n1,n2)
        g = float(branes[plus]['g'])
        assert g > last_g
        last_g = g
        assert all(branes[plus][k] == branes[minus][k] for k in ('g','gap'))
        assert abs(float(branes[fixed]['g']) / g - 2**0.5) < 1e-12
    assert {k for k,r in branes.items() if float(r['gap']) > 1} == {
        'A01+', 'A01-', 'A01_0', 'A02+', 'A02-'}

def check_twists():
    """Reconstruct the T1 points and interval endpoints from the two charges."""
    ranks = read('T1-twist-ranks')
    assert sum(bool(r['input_lower']) and bool(r['input_upper']) for r in ranks) == 291
    assert Counter(r['kind'] for r in ranks) == {'rank':297, 'bound':4}
    first = read('first-twists')
    for t, last, fitted in [('T1',31,20), ('T2',21,11)]:
        rows = [r for r in first if r['theory'] == t]
        assert [int(r['spin']) for r in rows] == list(range(last+1))
        for j,r in enumerate(rows):
            assert 0 < Decimal(r['lower']) <= Decimal(r['upper'])
            assert bool(r['mixed_fit']) == bool(r['fit']) == (j <= fitted)
            assert int(r['input_ranks']) == (178 if t == 'T2' else 291 if j <= 20 else 245)
            if t == 'T1' and j <= 20:
                pair = [x for x in ranks if int(x['spin']) == j and (x['rank'] == '1' or x['kind'] == 'bound')]
                assert sorted(x['Z2'] for x in pair) == ['-1','1']
                for src,dst in [('lower','lower'), ('upper','upper'), ('first_fit','mixed_fit')]:
                    assert min(Decimal(x[src]) for x in pair) == Decimal(r[dst])
                assert Decimal(r['lower']) > Decimal(r['theta'])

def check():
    if not __debug__:
        raise SystemExit('Run without -O to enable checks.')
    check_t1_boundaries()
    check_twists()
    cat = read('catalogue')
    index = {x['theory']: x for x in cat}
    assert list(index) == ['T'+str(i) for i in range(1,18)] and len(cat) == len(index)
    assert {x['previous_v2'] for x in cat} == set(index)
    assert len({x['source_id'] for x in cat}) == 17
    assert [x['companion_key'] for x in cat[:5]] == ['C117','C148','X','T_gauged','T']
    groups = {r['family'] for r in cat}
    assert len(groups) == 10
    for g in groups:
        rows = [r for r in cat if r['family']==g]
        assert rows[0]['theory']==g
        charges = [Decimal(r['c_fit']) for r in rows]
        assert max(charges)-min(charges) < Decimal('0.000001')
    # Fit differences within one proposed charge do not set the order.
    order = [(Decimal(index[x['family']]['c_fit']), Decimal(x['scalar_gap'])) for x in cat]
    assert order == sorted(order)
    gaps = {x['label']:(x['c'],x['gap']) for x in read('gaps')}
    scalars = read('scalars')
    light = read('light-primaries')
    band = Counter(x['theory'] for x in read('modular-bands'))
    assert list(index) == [r['theory'] for r in read('first-scalars')]
    assert list(index) == [r['theory'] for r in read('modular-counts')]
    for x, s, m in zip(cat,read('first-scalars'),read('modular-counts')):
        t = x['theory']
        assert gaps.pop(t) == (x['c_fit'],x['scalar_gap']), t
        assert (s['first'], s['second']) == (x['scalar_gap'], x['second_scalar']), t
        levels = [q for q in light if q['theory']==t]
        assert (len(levels),band[t]) == (int(m['n_below_2']),int(m['required_slots'])), t
        values = [r['Delta_bootstrap'] for r in scalars if r['theory']==t]
        if not values:
            values = [r['dimension'] for r in levels if int(r['spin'])==0]
        assert sorted(map(float,values))[:2] == [float(s['first']),float(s['second'])], t
        for field in ('Z2_orbifold','Z3_orbifold','S3_orbifold'):
            target = x[field]
            if target:
                assert index[target]['family']==x['family'], (t,field)
                if field != 'S3_orbifold':
                    assert index[target][field]==t, (t,field)
    rational = {x['label']:(str(float(Fraction(x['c_exact']))),str(float(Fraction(x['gap_exact']))))
                for x in read('rational-gaps')}
    assert len(rational) == 6 and gaps == rational
    assert all(1.10 <= float(c) <= 1.22 for c,d in gaps.values())
    pairs = read('involutions')
    expected = {frozenset((a,b)) for a,b in combinations_with_replacement(index,2)
                if index[a]['family']==index[b]['family']}
    assert {frozenset((q['left'],q['right'])) for q in pairs} == expected
    assert len(expected) == len(pairs) == 27
    for q in pairs:
        assert (int(q['surviving'])>0) == (index[q['left']]['Z2_orbifold']==q['right'])
    for x in read('counts'):
        branes = [y for y in read('branes') if y['theory']==x['theory']]
        assert len(branes) == int(x['count'])
        assert sum(int(y['checked_range']) for y in branes) == int(x['through_G'])
    models = read('lattice-models')
    levels = read('lattice-levels')
    for x in read('lattice-comparisons'):
        t = x['theory']
        assert abs(float(x['gap_pred'])-float(index[t]['scalar_gap'])) < 0.00003, t
        assert max(int(y['j']) for y in models if y['theory']==t)+1 == int(x['states']), t
        sel = [q for q in levels if q['theory']==t and q['chi']==x['chi']]
        assert len(sel)==16 and float(sel[0]['forecast'])==float(x['gap_pred']), t
    print('Verified 17 candidates in 10 groups, 6 rational points, spectra, gaugings, branes and lattice data.')

if __name__ == '__main__':
    check()
