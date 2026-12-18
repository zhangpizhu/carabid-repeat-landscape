# -*- coding: utf-8 -*-
"""Compare the two divergence conventions, the age structure of unclassified repeats,
and the scaling of each repeat class with genome size.

Depends on the parser functions in te_results_ingest.py.

Usage: python te_compare_routes.py <out_route_dir> <align_route_dir> [Table1_TE_per_species.csv]
"""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import te_results_ingest as tri

OUT_DIR = sys.argv[1] if len(sys.argv) > 1 else 'out_route'
ALN_DIR = sys.argv[2] if len(sys.argv) > 2 else 'align_route'
TABLE = sys.argv[3] if len(sys.argv) > 3 else os.path.join('_summary', 'Table1_TE_per_species.csv')
SPECIES = tri.SPECIES
GENOME = tri.GENOME


def load(root):
    data = tri.collect(root)
    g, qc = tri.build_matrices(data)
    return g, qc, data


def profile(g):
    """Total base vector per bin (sum over all classes)."""
    tot = np.zeros(len(next(iter(g.values()))))
    for k, v in g.items():
        tot += v
    return tot


def wmean_div(g, classes, labels):
    """Base-weighted mean divergence (bin midpoints)."""
    v = np.zeros(len(labels))
    for k in classes:
        if k in g:
            v += g[k]
    if v.sum() == 0:
        return np.nan
    mids = np.arange(len(labels)) + 0.5
    return float((v * mids).sum() / v.sum())


def main():
    go, qco, _ = load(OUT_DIR)
    ga, qca, _ = load(ALN_DIR)
    labels = next(iter(go.values())) and None
    labs = list(range(50))
    sp_out = [s for s in SPECIES if s in go]
    sp_both = [s for s in SPECIES if s in go and s in ga]

    print('=== 1. Total masked bases under the two conventions (.out = Jukes-Cantor, .align = CpG-adjusted Kimura) ===')
    print('{:<4} {:>11} {:>11} {:>8} {:>7} {:>7} {:>7}'.format(
        'SP', 'masked_out', 'masked_aln', 'diff%', 'peak_o', 'peak_a', 'r_bins'))
    rows = []
    for s in sp_both:
        mo = float(sum(v.sum() for v in go[s].values()))
        ma = float(sum(v.sum() for v in ga[s].values()))
        po, pa = profile(go[s]), profile(ga[s])
        pk_o = int(np.argmax(po)); pk_a = int(np.argmax(pa))
        r = float(np.corrcoef(po, pa)[0, 1])
        rows.append((s, mo, ma, (ma - mo) / mo * 100, pk_o, pk_a, r))
        print('{:<4} {:>11.0f} {:>11.0f} {:>8.2f} {:>7d} {:>7d} {:>7.2f}'.format(*rows[-1]))

    print('\n=== 2. Age structure: mean divergence of unclassified vs classified repeats (bin midpoints) ===')
    UNCL = ['Unknown', 'Unspecified']
    CLS = ['DNA', 'LINE', 'SINE', 'LTR', 'RC', 'PLE']
    print('{:<4} {:>9} {:>9} {:>8}'.format('SP', 'classified', 'unclass', 'delta'))
    deltas = []
    for s in sp_out:
        a = wmean_div(go[s], CLS, labs)
        b = wmean_div(go[s], UNCL, labs)
        deltas.append(b - a)
        print('{:<4} {:>9.2f} {:>9.2f} {:>+8.2f}'.format(s, a, b, b - a))
    print('median delta (uncl - classified): %+.2f bins' % np.median(deltas))

    print('\n=== 3. Class % of genome vs genome size ===')
    csv = {}
    import csv as _csv
    for r in _csv.DictReader(open(TABLE, encoding='utf-8-sig')):
        csv[r['code']] = r
    g = np.array([GENOME[s] / 1e6 for s in sp_out], float)
    print('{:<16} {:>10} {:>10} {:>12}'.format('class', 'r', 'slope', 'range%genome'))
    for k in ['DNA', 'LINE', 'SINE', 'LTR', 'RC', 'PLE', 'Unknown', 'Unspecified']:
        y = np.array([float(csv[s]['pctGenome_' + k]) for s in sp_out])
        r = float(np.corrcoef(g, y)[0, 1]) if y.std() > 0 else float('nan')
        sl = float(np.polyfit(g, y, 1)[0]) if y.std() > 0 else float('nan')
        print('{:<16} {:>10.3f} {:>10.4f} {:>12.2f}'.format(k, r, sl, y.max() - y.min()))

    print('\n=== 4. Within unclassified: Dfam-Unknown vs de novo unmatched ===')
    print('{:<4} {:>8} {:>10} {:>10}'.format('SP', 'uncl%', 'dfamUnk%', 'denovo%'))
    for s in sp_out:
        r = csv[s]
        print('{:<4} {:>8.1f} {:>10.1f} {:>10.1f}'.format(
            s, float(r['pctMasked_unclassified']), float(r['pctMasked_dfam_unknown']),
            float(r['pctMasked_denovo_unmatched'])))

    json.dump({'routes': rows}, open('te_route_compare.json', 'w', encoding='utf-8'),
              ensure_ascii=False, indent=2)


if __name__ == '__main__':
    main()
