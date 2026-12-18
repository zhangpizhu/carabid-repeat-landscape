# -*- coding: utf-8 -*-
"""Redraw the main figures at journal page width (174 mm, full width); output PNG (600 dpi) + vector PDF.

Input: landscape_pctMasked.csv and Table1_TE_per_species.csv produced by te_results_ingest.py.
Usage: python make_figs_pub.py <ingest_output_dir> <output_dir>
Example: python make_figs_pub.py _te_out_summary pub_figs
"""
import os, sys, csv, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MM = 1 / 25.4
W = 174 * MM          # full text width, 174 mm

NAMES = {
    "PCH": "Pogonus chalceus", "LSP": "Leistus spinibarbis",
    "CPR": "Carabus problematicus", "NSA": "Nebria salina",
    "CFO": "Clivina fossor", "APA": "Abax parallelepipedus",
    "PNI": "Pterostichus niger", "AFU": "Agonum fuliginosum",
    "PCU": "Poecilus cupreus", "DQU": "Dromius quadrimaculatus",
    "PJA": "Pheropsophus javanus", "HRU": "Harpalus rufipes",
    "OAR": "Ophonus ardosiacus",
}
ORDER = ["DNA", "LINE", "SINE", "LTR", "RC", "PLE", "Simple/Satellite", "RNA",
         "Unknown", "Unspecified", "Other"]
COLORS = {"DNA": "#4C72B0", "LINE": "#DD8452", "SINE": "#55A868", "LTR": "#C44E52",
          "RC": "#8172B3", "PLE": "#64B5CD", "Simple/Satellite": "#937860",
          "RNA": "#DA8BC3", "Unknown": "#8C8C8C", "Unspecified": "#D9D9D9", "Other": "#CCB974"}


def ital(n):
    return "$\\it{%s}$" % n.replace(" ", "\\ ")


def load_landscape(path):
    rows = list(csv.DictReader(open(path, encoding="utf-8-sig")))
    codes = []
    data = {}
    for r in rows:
        c = r["code"]
        if c not in data:
            data[c] = {k: [] for k in ORDER}
            codes.append(c)
        for k in ORDER:
            data[c][k].append(float(r[k] or 0))
    return codes, {c: {k: np.array(v) for k, v in d.items()} for c, d in data.items()}


def save(fig, outdir, name):
    os.makedirs(outdir, exist_ok=True)
    fig.savefig(os.path.join(outdir, name + ".pdf"))
    fig.savefig(os.path.join(outdir, name + ".png"), dpi=600)


def landscape(codes, data, outdir, name, title, shared_y=True, drop_uncl=False):
    n = len(codes)
    ncol = 5
    nrow = math.ceil(n / ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(W, W * 0.62), sharex=True)
    plt.rcParams.update({"font.size": 7})
    active = [k for k in ORDER if any(data[c][k].sum() > 0 for c in codes)]
    if drop_uncl:
        active = [k for k in active if k not in ("Unknown", "Unspecified")]

    per = {}
    for c in codes:
        keys = [k for k in active if data[c][k].sum() > 0]
        tot = sum(data[c][k].sum() for k in keys)
        scale = 100.0 / tot if tot else 0
        per[c] = (keys, [data[c][k] * scale for k in keys])

    ymax = max(max(float(np.sum(per[c][1], axis=0).max()) for c in codes), 1.0) * 1.05

    for ax, c in zip(axes.ravel(), codes):
        keys, ys = per[c]
        ax.stackplot(np.arange(len(ys[0])), *ys, labels=keys,
                     colors=[COLORS.get(k, "#BBBBBB") for k in keys], linewidth=0)
        ax.set_xlim(0, len(ys[0]) - 1)
        ax.set_ylim(0, ymax if shared_y else max(np.sum(ys, axis=0).max() * 1.15, 0.5))
        ax.set_title("%s\n%s" % (c, ital(NAMES.get(c, ""))), fontsize=5.6, pad=1.2, linespacing=1.15)
        ax.tick_params(labelsize=5.5, length=2, pad=1)
        for s in ax.spines.values():
            s.set_linewidth(0.6)
    for ax in axes.ravel()[n:]:
        ax.axis("off")
    for ax in axes[-1, :]:
        ax.set_xlabel("Divergence (%)", fontsize=6.5, labelpad=1)
    for ax in axes[:, 0]:
        ax.set_ylabel("% of masked bases" if not drop_uncl else "% of classified", fontsize=6.5, labelpad=1)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    seen, h2, l2 = set(), [], []
    for h, l in zip(handles, labels):
        if l not in seen:
            seen.add(l); h2.append(h); l2.append(l)
    ncol_l = min(len(l2), 6)
    fig.legend(h2, l2, loc="lower center", ncol=ncol_l, frameon=False, fontsize=6,
               handlelength=1.2, columnspacing=1.0, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    save(fig, outdir, name)
    plt.close(fig)


def scatter(rows, outdir, name):
    fig, axes = plt.subplots(1, 3, figsize=(W, W * 0.30))
    g = np.array([float(r["genome_bp"]) for r in rows]) / 1e6
    series = [
        (np.array([float(r["pct_genome_masked"]) for r in rows]), "% of genome", "All repeats"),
        (np.array([float(r["pct_genome_masked"]) - float(r["pctGenome_Unknown"] or 0)
                   - float(r["pctGenome_Unspecified"] or 0) for r in rows]), "% of genome", "Classified"),
        (np.array([float(r["pctMasked_unclassified"]) for r in rows]), "% of masked", "Unclassified share"),
    ]
    for ax, (y, ylab, ttl) in zip(axes, series):
        ax.scatter(g, y, s=9, c="#4C72B0", edgecolor="white", linewidth=0.4, zorder=3)
        m, b = np.polyfit(g, y, 1)
        xs = np.linspace(g.min(), g.max(), 50)
        ax.plot(xs, m * xs + b, "--", color="#C44E52", lw=0.8)
        r = np.corrcoef(g, y)[0, 1]
        ax.set_title("%s  r = %.3f" % (ttl, r), fontsize=7)
        ax.set_xlabel("Genome size (Mb)", fontsize=6.5)
        ax.set_ylabel(ylab, fontsize=6.5)
        ax.tick_params(labelsize=5.5, length=2)
        for s in ax.spines.values():
            s.set_linewidth(0.6)
    fig.tight_layout()
    save(fig, outdir, name)
    plt.close(fig)


def heatmap(rows, outdir, name):
    keys = [k for k in ORDER if any(float(r["pctMasked_" + k] or 0) > 0 for r in rows)]
    M = np.array([[float(r["pctMasked_" + k]) for k in keys] for r in rows])
    fig, ax = plt.subplots(figsize=(W, W * 0.52))
    im = ax.imshow(M, aspect="auto", cmap="YlOrRd", vmin=0, vmax=np.nanmax(M))
    ax.set_xticks(range(len(keys)))
    ax.set_xticklabels(keys, rotation=45, ha="right", fontsize=6)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(["%s %s" % (r["code"], ital(NAMES.get(r["code"], ""))) for r in rows], fontsize=5.8)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M[i, j]
            if v >= 0.5:
                ax.text(j, i, "%.1f" % v, ha="center", va="center", fontsize=5,
                        color="white" if v > np.nanmax(M) * 0.6 else "black")
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01)
    cb.ax.tick_params(labelsize=5.5)
    ax.tick_params(length=2)
    fig.tight_layout()
    save(fig, outdir, name)
    plt.close(fig)


GENOME = {'PCH': 280876046, 'LSP': 235131629, 'CPR': 253974633, 'NSA': 256740106,
          'CFO': 612615498, 'APA': 597012353, 'PNI': 674098515, 'AFU': 695910864,
          'PCU': 748493741, 'DQU': 778793874, 'PJA': 818372737, 'HRU': 890553490,
          'OAR': 911917119}


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else "_te_out_summary"
    outdir = sys.argv[2] if len(sys.argv) > 2 else "pub_figs"
    codes, data = load_landscape(os.path.join(src, "landscape_pctMasked.csv"))
    codes = sorted(codes, key=lambda c: GENOME.get(c, 0))
    rows = list(csv.DictReader(open(os.path.join(src, "Table1_TE_per_species.csv"), encoding="utf-8-sig")))
    rows.sort(key=lambda r: float(r['genome_bp']))
    landscape(codes, data, outdir, "Fig1_landscape", "Repeat landscapes (% of masked bases)", shared_y=False)
    landscape(codes, data, outdir, "Fig1b_landscape_sharedY", "Repeat landscapes, common y-axis")
    landscape(codes, data, outdir, "Fig3_classified_only", "Classified repeats only", drop_uncl=True)
    scatter(rows, outdir, "Fig2_size_relations")
    heatmap(rows, outdir, "Fig4_class_composition")
    print("done ->", outdir)


if __name__ == "__main__":
    main()
