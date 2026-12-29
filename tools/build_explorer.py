"""Build the two offline views from the paper's tables using the standard library."""
import csv
import html
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COLORS = ["#176b66", "#a84d25", "#395e9c", "#744f89", "#935472"]
SUBSCRIPT = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")


def rows(stem):
    with (ROOT / "data" / (stem + ".csv")).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def dataset():
    result = {}
    for r in rows("theories"):
        key = r["theory"]
        result[key] = dict(r, name=key.translate(SUBSCRIPT), scalars=[], spin=[], ends=[],
                           cubic={}, lattice={}, forecasts=[], pairs=[])
    for r in rows("prl-v2/counts"):
        result[r["theory"]]["counts"] = r
    for stem, field in [("relevant_scalars", "scalars"), ("spinning_below_3", "spin"),
                        ("boundaries", "ends"), ("prl-v2/lattice-levels", "forecasts")]:
        for row in rows(stem):
            result[row.pop("theory")][field].append(row)
    # Use Table II for the five detailed spectra. Elsewhere Table S1 counts
    # multiplicities and both orientations, with no inferred symmetry labels.
    for r in sorted(rows("prl-v2/light-primaries"), key=lambda x: float(x["dimension"])):
        d = result[r["theory"]]
        if d["companion_key"]:
            continue
        if r["spin"] == "0":
            d["scalars"].append(dict(i=str(len(d["scalars"]) + 1), Delta_work=r["dimension"]))
        else:
            d["spin"].append(dict(Delta=r["dimension"], J=r["spin"], orientation="signed"))
    for r in rows("annuli"):
        # A compact representation keeps every pair available offline.
        result[r["theory"]]["pairs"].append([r[k] for k in
            ("first", "second", "gap", "gap_alt", "nrel", "nrel_alt")])
    for r in rows("lattice_comparison"):
        result[r["theory"]]["lattice"][r["i"]] = [r["lattice"], r["lattice_minus_bootstrap"]]
    for r in rows("scalar_OPE"):
        result[r["theory"]]["cubic"][",".join(r[k] for k in "ijk")] = [r["C"], r["selection"]]
    return result


def plot(data):
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 992 344" role="img">',
           '<title>Nonidentity scalar primaries below dimension two</title>',
           '<desc>Each circle marks a fitted scalar. Nearby circles are offset vertically.</desc>',
           '<rect width="992" height="344" fill="#f8faf8" rx="12"/>',
           '<g fill="#24354a" font-family="system-ui,sans-serif" font-size="15">',
           '<text x="26" y="33" font-weight="600" font-size="18">Relevant scalar primaries</text>',
           '<text x="952" y="33" text-anchor="end">Bulk dimension Δ</text>']
    for j in range(9):
        x = 154 + 99*j
        svg.append(f'<path d="M{x} 53V302" stroke="#dce4e3"/>')
        svg.append(f'<text x="{x}" y="326" text-anchor="middle">{j/4:g}</text>')
    for i, (key, d) in enumerate((k, v) for k, v in data.items() if v["companion_key"]):
        y, color = 78 + i*50, COLORS[i]
        svg.append(f'<text x="26" y="{y+5}" font-weight="600" fill="{color}">{d["name"]}</text>')
        svg.append(f'<text x="62" y="{y+5}" font-size="12">{html.escape(d["companion_key"])}</text>')
        svg.append(f'<path d="M154 {y}h792" stroke="#c5d1d4"/>')
        lanes = [-99]*4
        for r in d["scalars"]:
            x = 154 + 396*float(r["Delta_work"])
            lane = next(k for k in range(4) if x - lanes[k] > 12)
            lanes[lane] = x
            cy = y + (0, -12, 12, -24)[lane]
            title = html.escape(f"{key} · rank {r['i']} · Δ = {r['Delta_work']}")
            svg.append(f'<circle cx="{x:.2f}" cy="{cy}" r="5.6" fill="{color}" stroke="white">'
                       f'<title>{title}</title></circle>')
    return "\n".join(svg + ["</g></svg>\n"])


def transfer_rows():
    comparisons = rows("T/transfer_tests")
    table = {(r["pair"], r["test"]): r for r in comparisons}
    body = []
    for name in dict.fromkeys(r["pair"] for r in comparisons):
        test = table[name, "test"]
        values = [name, *(table[name, group]["norm"] for group in ("light", "test", "all")),
                  test["max"], test["flip"]]
        body.append("<tr>" + "".join(f"<td>{html.escape(v)}</td>" for v in values) + "</tr>")
    return "\n".join(body)


def outputs():
    data = dataset()
    packed = json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("<", "\\u003c")
    template = Path(__file__).with_name("explorer.html.in").read_text(encoding="utf-8")
    license_text = (ROOT / "LICENSE").read_text(encoding="utf-8")
    script = Path(__file__).with_name("explorer.js").read_text(encoding="utf-8")
    page = template.replace("__SCRIPT__", script).replace("__TRANSFER__", transfer_rows())
    page = page.replace("__LICENSE__", html.escape(license_text))
    return {ROOT / "explorer.html": page.replace("__DATA__", packed),
            ROOT / "docs/scalars.svg": plot(data)}


if __name__ == "__main__":
    for dest, content in outputs().items():
        dest.write_text(content, encoding="utf-8")
        print(dest.relative_to(ROOT))
