"""Build the self-contained spectrum comparison from the v2 CSVs."""
import csv
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SYM = {'Ising': 'Ising', 'SO(3)_7': 'SO(3)₇', 'S3': 'S₃', 'Rep(S3)?': 'Rep(S₃)',
       'Z2': 'ℤ₂', 'none_seen': 'None detected'}


def read(name):
    with (ROOT / 'data' / (name + '.csv')).open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


def build():
    cat, levels = read('catalogue'), read('light-primaries')
    rendered = []
    previous = ''
    for r in cat:
        key = escape(r['theory'])
        group = ' new' if previous != r['family'] else ''
        previous = r['family']
        data = sorted((float(row['dimension']), int(row['spin'])) for row in levels
                      if row['theory'] == key)
        ticks, rows = [], []
        for i, (d, j) in enumerate(data, 1):
            name = {0: 'Scalar', 1: 'Positive spin', -1: 'Negative spin'}[j]
            kind = {0: 'zero', 1: 'plus', -1: 'minus'}[j]
            ticks.append(f'<i class="{kind}" style="left:{50*d:.7f}%" '
                         f'title="{name} · Δ {d:.9f}"></i>')
            rows.append(f'<tr class="{kind}"><td>{i}</td><td>{d:.10f}</td>'
                        f'<td>{j:+d}</td><td>{d-abs(j):.10f}</td></tr>')
        gauged = ' · '.join(f'{z} → {escape(r[k])}' for z, k in [
            ('ℤ₂', 'Z2_orbifold'), ('ℤ₃', 'Z3_orbifold'), ('S₃', 'S3_orbifold')] if r[k])
        rendered.append(f'''<details class="theory{group}" id="{key}">
<summary><span class="id">{key}</span><span class="charge">{float(r["c_fit"]):.8f}</span>
<span class="rail">{''.join(ticks)}</span><span class="n">{len(data)}</span></summary>
<div class="inside"><aside><div class="kicker">Calculation {escape(r['source_id'])}</div>
<h2>{key}</h2><p>Fitted c = {escape(r['c_fit'])}</p><p>Proposed symmetry<br>
<b>{SYM[r['proposed_symmetry']]}</b></p><p>Proposed orbifolds<br>{gauged or 'No proposed match'}</p>
<p>First two scalars in Table I<br>{float(r["scalar_gap"]):.6f} · {float(r["second_scalar"]):.6f}</p>
<p class="subtle">The detailed levels use the modular comparison. Some dimensions differ slightly from the higher-precision scalar catalogue.</p></aside>
<table><thead><tr><th>Rank</th><th>Δ</th><th>J</th><th>Δ − |J|</th></tr></thead>
<tbody>{''.join(rows)}</tbody></table></div></details>''')
    return (ROOT / 'viewer.html.in').read_text(encoding='utf-8').replace(
        '<!--SPECTRA-->', '\n'.join(rendered))


if __name__ == '__main__':
    (ROOT / 'spectra.html').write_text(build(), encoding='utf-8')
