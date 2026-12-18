# -*- coding: utf-8 -*-
"""Redraw Figure 4 (rooted species tree + heatmap of repeat-class composition).

Usage: python fig4_phylo.py <tree_file> <Table1_TE_per_species.csv> <output_dir>
Example: python fig4_phylo.py species_tree.nwk _summary/Table1_TE_per_species.csv figures
"""
import os
import sys
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import te_phylo_correction as tp

if len(sys.argv) < 4:
    sys.exit("usage: python fig4_phylo.py <tree_file> <Table1_TE_per_species.csv> <output_dir>")

MM = 1 / 25.4
W = 174 * MM
TREE, T1, OUTDIR = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUTDIR, exist_ok=True)

NAMES = {
    "PCH": "Pogonus chalceus", "LSP": "Leistus spinibarbis", "CPR": "Carabus problematicus",
    "NSA": "Nebria salina", "CFO": "Clivina fossor", "APA": "Abax parallelepipedus",
    "PNI": "Pterostichus niger", "AFU": "Agonum fuliginosum", "PCU": "Poecilus cupreus",
    "DQU": "Dromius quadrimaculatus", "PJA": "Pheropsophus javanus", "HRU": "Harpalus rufipes",
    "OAR": "Ophonus ardosiacus",
    "ILU": "Ignelater luminosus", "PPY": "Photinus pyralis",
}
OUTGROUP = {"ILU", "PPY"}
ORDER = ["DNA", "LINE", "SINE", "LTR", "RC", "PLE", "Unknown", "Unspecified"]

raw = open(TREE, encoding='utf-8', errors='replace').read().strip().rstrip(';') + ';'
tree = tp.parse_newick(raw)
leaves = tp.tips(tree)
pos = {name: i for i, name in enumerate(leaves)}
n = len(leaves)

child_y = {}


def ypos(node):
    if not node.children:
        return pos[node.name]
    if node in child_y:
        return child_y[node]
    ys = [ypos(c) for c in node.children]
    child_y[node] = (min(ys) + max(ys)) / 2
    return child_y[node]


segs = []


def walk(node, x):
    x2 = x + node.length
    if not node.children:
        segs.append((x, x2, pos[node.name], pos[node.name]))
        return
    ys = [ypos(c) for c in node.children]
    y = (min(ys) + max(ys)) / 2
    segs.append((x, x2, y, y))
    for c in node.children:
        segs.append((x2, x2, y, ypos(c)))
        walk(c, x2)


walk(tree, 0.0)
maxx = max(max(s[0], s[1]) for s in segs)

rows = {r['code']: r for r in csv.DictReader(open(T1, encoding='utf-8-sig'))}
keys = [k for k in ORDER if any(float(rows[c]['pctMasked_' + k] or 0) > 0 for c in leaves if c in rows)]
M = np.full((n, len(keys)), np.nan)
for i, c in enumerate(leaves):
    if c in rows:
        M[i] = [float(rows[c]['pctMasked_' + k]) for k in keys]

fig = plt.figure(figsize=(W, W * 0.62))
gs = fig.add_gridspec(1, 3, width_ratios=[0.95, 0.88, 2.15], wspace=0.05)
ax_t = fig.add_subplot(gs[0, 0])
ax_l = fig.add_subplot(gs[0, 1])
ax_h = fig.add_subplot(gs[0, 2])

for x0, x1, y0, y1 in segs:
    ax_t.plot([x0, x1], [y0, y1], color='black', lw=0.8)
ax_t.set_xlim(0, maxx)
ax_t.set_ylim(n - 0.5, -0.5)
ax_t.axis('off')

ax_l.set_xlim(0, 1)
ax_l.set_ylim(n - 0.5, -0.5)
ax_l.axis('off')
for i, c in enumerate(leaves):
    col = '#777777' if c in OUTGROUP else 'black'
    ax_l.text(0.02, i, NAMES[c], fontsize=5.8, va='center', ha='left', style='italic', color=col)

cmap = plt.get_cmap('YlOrRd').copy()
cmap.set_bad('#f2f2f2')
masked = np.ma.masked_invalid(M)
im = ax_h.imshow(masked, aspect='auto', cmap=cmap, vmin=0, vmax=np.nanmax(M))
ax_h.set_xticks(range(len(keys)))
ax_h.set_xticklabels(keys, rotation=45, ha='right', fontsize=6)
ax_h.set_yticks([])
ax_h.tick_params(axis='x', length=2, pad=1)
for s in ax_h.spines.values():
    s.set_linewidth(0.6)

for i in range(n):
    for j in range(len(keys)):
        v = M[i, j]
        if np.isfinite(v) and v >= 0.5:
            ax_h.text(j, i, '%.1f' % v, ha='center', va='center', fontsize=5,
                      color='white' if v > np.nanmax(M) * 0.62 else 'black')

cb = fig.colorbar(im, ax=ax_h, fraction=0.025, pad=0.015)
cb.ax.tick_params(labelsize=5.5)
cb.set_label('% of masked bases', fontsize=6)

fig.subplots_adjust(left=0.02, right=0.97, top=0.97, bottom=0.19)
base = os.path.join(OUTDIR, 'Fig4_phylo_composition')
fig.savefig(base + '.pdf')
fig.savefig(base + '.png', dpi=600)
plt.close(fig)
print('saved', base, '| tips:', len(leaves), '| outgroups:', sorted(OUTGROUP))
