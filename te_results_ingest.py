# -*- coding: utf-8 -*-
"""Summarise parseRM output (out-file convention) for the carabid repeat-landscape analysis.

Input: a directory containing 13 species sub-directories (PCH, LSP, ...), each with
       <CODE>_genomic.fna.out.parseRM.summary.tab and
       <CODE>_genomic.fna.out.landscape.Div.Rclass.tab
       (the directory layout produced by collect_out.sh and unpacked).

Outputs (written to <input_dir>/_summary by default):
  Table1_TE_per_species.csv     per species: genome length, masked bp, % masked, class shares
  landscape_pctMasked.csv       bin x class matrix, % of masked bases
  landscape_pctGenome.csv       bin x class matrix, % of genome
  stats.json                    correlation coefficients and other summary statistics
  fig1_landscape_pctMasked.png  repeat landscape, % of masked bases
  fig2_landscape_pctGenome.png  repeat landscape, % of genome
  fig3_classified_only.png      classified repeats only (Unknown/Unspecified removed)
  fig4_size_vs_repeat.png       genome size vs. total repeats / classified repeats / unclassified share
  fig5_class_composition.png    heatmap of class composition (% of masked bases)

Usage: python te_results_ingest.py <results_dir> [<output_dir>]
"""
import sys, os, re, json, glob, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

SPECIES = ["PCH", "LSP", "CPR", "NSA", "CFO", "APA", "PNI",
           "AFU", "PCU", "DQU", "PJA", "HRU", "OAR"]

# Display names (Latin binomials, as used in the manuscript)
NAMES = {
    "PCH": "Pogonus chalceus", "LSP": "Leistus spinibarbis",
    "CPR": "Carabus problematicus", "NSA": "Nebria salina",
    "CFO": "Clivina fossor", "APA": "Abax parallelepipedus",
    "PNI": "Pterostichus niger", "AFU": "Agonum fuliginosum",
    "PCU": "Poecilus cupreus", "DQU": "Dromius quadrimaculatus",
    "PJA": "Pheropsophus javanus", "HRU": "Harpalus rufipes",
    "OAR": "Ophonus ardosiacus",
}

# RepeatMasker class -> broad class shown in the figures
GROUPS = [
    ("DNA", "DNA"),
    ("LINE", "LINE"),
    ("SINE", "SINE"),
    ("LTR", "LTR"),
    ("RC", "RC"),
    ("PLE", "PLE"),
]
SIMPLE = {"Satellite", "Simple_repeat", "Low_complexity"}
RNA = {"tRNA", "rRNA", "snRNA", "scRNA", "srpRNA"}
UNCL = {"Unknown", "Unspecified"}

ORDER = ["DNA", "LINE", "SINE", "LTR", "RC", "PLE", "Simple/Satellite", "RNA",
         "Unknown", "Unspecified", "Other"]
COLORS = {
    "DNA": "#4C72B0", "LINE": "#DD8452", "SINE": "#55A868", "LTR": "#C44E52",
    "RC": "#8172B3", "PLE": "#64B5CD", "Simple/Satellite": "#937860", "RNA": "#DA8BC3",
    "Unknown": "#8C8C8C", "Unspecified": "#D9D9D9", "Other": "#CCB974",
}
CLS_COLORS = {
    "DNA": "#4C72B0", "LINE": "#DD8452", "SINE": "#55A868", "LTR": "#C44E52",
    "RC": "#8172B3", "PLE": "#64B5CD", "Simple/Satellite": "#937860", "RNA": "#DA8BC3",
}

# Genome lengths (bp; total length from the .tbl file; consistent with the RepeatMasker summary)
# parseRM's --glen argument takes a two-column file ("name<TAB>length"), not a bare number.
GENOME = {
    "PCH": 280876046, "LSP": 235131629, "CPR": 253974633, "NSA": 256740106,
    "CFO": 612615498, "APA": 597012353, "PNI": 674098515, "AFU": 695910864,
    "PCU": 748493741, "DQU": 778793874, "PJA": 818372737, "HRU": 890553490,
    "OAR": 911917119,
}

qc_genome = {}


def group_of(cls):
    if cls in dict(GROUPS):
        return cls
    if cls in SIMPLE:
        return "Simple/Satellite"
    if cls in RNA:
        return "RNA"
    if cls in UNCL:
        return cls
    return "Other"


def num(s):
    s = s.strip().replace(",", "")
    try:
        return float(s)
    except ValueError:
        return np.nan


def read_summary(path):
    """parseRM.summary.tab: TOTAL block (four columns) + BY CLASS block."""
    lines = [l.rstrip("\n").rstrip("\r") for l in open(path, encoding="utf-8", errors="replace")]
    out = {"genome": np.nan, "masked": np.nan, "pct": np.nan, "double": np.nan, "classes": {}}
    i = 0
    n = len(lines)
    while i < n:
        ln = lines[i]
        if ln.startswith("#nt_total_in_genome"):
            if i + 1 < n:
                f = lines[i + 1].split("\t")
                if len(f) >= 4:
                    out["genome"], out["masked"], out["pct"], out["double"] = map(num, f[:4])
            i += 1
            continue
        if ln.strip() == "#BY CLASS":
            i += 2  # skip the header line
            while i < n and lines[i].strip() and not lines[i].startswith("#"):
                f = lines[i].split("\t")
                if len(f) >= 4:
                    out["classes"][f[0]] = {"masked": num(f[1]), "pct": num(f[2]), "double": num(f[3])}
                i += 1
            continue
        i += 1
    return out


def read_landscape(path, nbins=50):
    """landscape.Div.Rclass.tab: class x bin matrix (base counts)."""
    lines = [l.rstrip("\n").rstrip("\r") for l in open(path, encoding="utf-8", errors="replace")]
    mat = {}
    labels = None
    started = False
    for ln in lines:
        if not ln.strip():
            continue
        if not started:
            if ln.startswith("Rclass"):
                started = True
                labels = ln.split("\t")[1:]
            continue
        f = ln.split("\t")
        cls = f[0].strip()
        vals = np.array([num(x) for x in f[1:]], dtype=float)
        if vals.size < nbins:
            vals = np.concatenate([vals, np.zeros(nbins - vals.size)])
        mat[cls] = vals[:nbins]
    if labels is None:
        labels = ["[%d;%d[" % (i, i + 1) for i in range(nbins)]
    return mat, labels


def read_allrep(path):
    """parseRM.all-repeats.tab: family-level table, used to split Dfam (DR*) from de novo unmatched (rnd-*)."""
    out = []
    for ln in open(path, encoding="utf-8", errors="replace"):
        ln = ln.rstrip("\n").rstrip("\r")
        if not ln.strip() or ln.startswith("#"):
            continue
        f = ln.split("\t")
        if len(f) < 7:
            continue
        out.append({"name": f[0], "class": f[1], "fam": f[2], "len": num(f[6])})
    return out


def find_one(pat):
    g = sorted(glob.glob(pat, recursive=True))
    return g[0] if g else None


def collect(root):
    data = {}
    for sp in SPECIES:
        sdir = os.path.join(root, sp)
        base = sdir if os.path.isdir(sdir) else root
        sm = find_one(os.path.join(base, "**", "%s*parseRM.summary.tab" % sp))
        ld = find_one(os.path.join(base, "**", "%s*landscape.Div.Rclass.tab" % sp))
        if sm is None or ld is None:
            print("[WARN] %s missing files: summary=%s landscape=%s" % (sp, sm, ld))
            continue
        s = read_summary(sm)
        if not np.isfinite(s.get("genome", np.nan)) and sp in GENOME:
            s["genome"] = float(GENOME[sp])
            if np.isfinite(s.get("masked", np.nan)):
                s["pct"] = s["masked"] / s["genome"] * 100
        mat, labels = read_landscape(ld)
        ar = find_one(os.path.join(base, "**", "%s*parseRM.all-repeats.tab" % sp))
        data[sp] = {"summary": s, "land": mat, "labels": labels,
                    "allrep": read_allrep(ar) if ar else [],
                    "files": {"summary": sm, "landscape": ld, "allrep": ar}}
    return data


def build_matrices(data, nbins=50):
    """Return (per_species_group_bins[sp][group] = array(nbins)) and QC values."""
    out = {}
    qc = {}
    for sp, d in data.items():
        g = {k: np.zeros(nbins) for k in ORDER}
        for cls, arr in d["land"].items():
            grp = group_of(cls)
            g.setdefault(grp, np.zeros(nbins))
            g[grp][:arr.size] += arr[:nbins]
        out[sp] = g
        tot = sum(g.values())
        lensum = float(tot.sum())
        s = d["summary"]
        # de novo unmatched vs Dfam families without a class assignment
        de_novo = sum(x["len"] for x in d.get("allrep", [])
                      if x["name"].startswith("rnd-") and x["class"] in UNCL)
        dfam_unk = sum(x["len"] for x in d.get("allrep", [])
                       if x["name"].startswith("DR") and x["class"] in UNCL)
        qc[sp] = {
            "genome": s["genome"], "masked_summary": s["masked"],
            "masked_landscape": lensum,
            "diff_pct": (lensum - s["masked"]) / s["masked"] * 100 if s["masked"] else np.nan,
            "pct_masked_recalc": lensum / s["genome"] * 100 if s["genome"] else np.nan,
            "bp_denovo_unmatched": de_novo, "bp_dfam_unknown_class": dfam_unk,
            "has_allrep": bool(d.get("allrep")),
        }
    return out, qc


def write_table(path, g_by_sp, qc):
    rows = []
    for sp in SPECIES:
        if sp not in g_by_sp:
            continue
        g = g_by_sp[sp]
        q = qc[sp]
        tot = float(sum(x.sum() for x in g.values()))
        row = {"code": sp, "species": NAMES.get(sp, sp),
               "genome_bp": q["genome"], "masked_bp": tot,
               "pct_genome_masked": tot / q["genome"] * 100,
               "double_bp": q["masked_summary"] and None,
               "qc_diff_pct": q["diff_pct"]}
        for k in ORDER:
            v = float(g[k].sum())
            row["bp_" + k] = v
            row["pctMasked_" + k] = v / tot * 100 if tot else np.nan
            row["pctGenome_" + k] = v / q["genome"] * 100 if q["genome"] else np.nan
        uncl = float(g["Unknown"].sum() + g["Unspecified"].sum())
        row["pctMasked_unclassified"] = uncl / tot * 100 if tot else np.nan
        dn = q.get("bp_denovo_unmatched")
        df = q.get("bp_dfam_unknown_class")
        row["bp_denovo_unmatched"] = dn
        row["bp_dfam_unknown_class"] = df
        row["pctMasked_denovo_unmatched"] = (dn / tot * 100) if (tot and dn is not None) else np.nan
        row["pctMasked_dfam_unknown"] = (df / tot * 100) if (tot and df is not None) else np.nan
        rows.append(row)
    cols = ["code", "species", "genome_bp", "masked_bp", "pct_genome_masked",
            "pctMasked_unclassified", "pctMasked_denovo_unmatched", "pctMasked_dfam_unknown",
            "bp_denovo_unmatched", "bp_dfam_unknown_class", "qc_diff_pct"] + \
           ["pctMasked_" + k for k in ORDER] + ["pctGenome_" + k for k in ORDER] + \
           ["bp_" + k for k in ORDER]
    with open(path, "w", encoding="utf-8-sig", newline="") as fh:
        fh.write(",".join(cols) + "\n")
        for r in rows:
            fh.write(",".join(
                ("" if r.get(c) is None else
                 ("%.6g" % r[c] if isinstance(r.get(c), float) else str(r.get(c))))
                for c in cols) + "\n")
    return rows


def write_landscape_csv(path, g_by_sp, labels, unit):
    keys = [k for k in ORDER]
    with open(path, "w", encoding="utf-8-sig", newline="") as fh:
        fh.write("code,div_bin," + ",".join(keys) + "\n")
        for sp in SPECIES:
            if sp not in g_by_sp:
                continue
            g = g_by_sp[sp]
            denom = float(sum(x.sum() for x in g.values()))
            scale = 100.0 / denom if (unit == "masked" and denom) else 1.0
            for i, lab in enumerate(labels):
                vals = [("%.4f" % (float(g[k][i]) * scale)) for k in keys]
                fh.write("%s,%s,%s\n" % (sp, lab, ",".join(vals)))


def style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8,
        "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "savefig.dpi": 600, "figure.dpi": 120,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def italic(name):
    return "$\\it{%s}$" % name.replace(" ", "\\ ")


def save_fig(fig, fname):
    """Save both PNG (600 dpi) and vector PDF (Type 42 fonts, suitable for typesetting)."""
    fig.savefig(fname, bbox_inches="tight")
    fig.savefig(fname[:-4] + ".pdf", bbox_inches="tight")
    plt.close(fig)


def fig_landscape(g_by_sp, labels, fname, unit="masked", drop_uncl=False, title=None, ymax=None):
    sps = [s for s in SPECIES if s in g_by_sp]
    ncol, nrow = 5, 3
    fig, axes = plt.subplots(nrow, ncol, figsize=(10.2, 5.4), sharex=True)
    x = np.arange(len(labels))
    cat_colors = CLS_COLORS if drop_uncl else COLORS
    # drop all-zero classes (Simple/Satellite/RNA do not occur under -nolow -norna)
    active = [k for k in ORDER if any(g_by_sp[s].get(k, np.zeros(1)).sum() > 0 for s in sps)]
    for ax, sp in zip(axes.ravel(), sps):
        g = g_by_sp[sp]
        keys = [k for k in active if not (drop_uncl and k in UNCL)]
        keys = [k for k in keys if k in g]
        denom = float(sum(v.sum() for v in g.values()))
        if drop_uncl:
            denom = float(sum(g[k].sum() for k in keys))
        scale = 100.0 / denom if (unit == "masked" and denom) else 1.0
        ys = [g[k] * scale for k in keys]
        ax.stackplot(x, *ys, labels=keys, colors=[cat_colors.get(k, "#BBBBBB") for k in keys],
                     linewidth=0)
        ax.set_xlim(0, len(labels) - 1)
        per_bin = np.sum(np.vstack(ys), axis=0) if ys else np.zeros(len(labels))
        ax.set_ylim(0, ymax if ymax else max(float(per_bin.max()) * 1.15, 0.5))
        ax.set_title("%s  %s" % (sp, italic(NAMES.get(sp, ""))), fontsize=7, pad=2)
        ax.tick_params(labelsize=6, length=2)
        gm = float(sum(v.sum() for v in g.values()))
        if unit == "masked" and qc_genome.get(sp):
            ax.text(0.97, 0.93, "masked %.1f%%" % (100.0 * gm / qc_genome[sp]),
                    transform=ax.transAxes, ha="right", va="top", fontsize=5.8,
                    color="#444444")
    for ax in axes.ravel()[len(sps):]:
        ax.axis("off")
    for ax in axes[-1, :]:
        ax.set_xlabel("Divergence (%)", fontsize=7)
    for ax in axes[:, 0]:
        ylab = "% of genome" if unit != "masked" else ("% of classified masked bases" if drop_uncl else "% of masked bases")
        ax.set_ylabel(ylab, fontsize=7.5)
    handles, labels_ = axes[0, 0].get_legend_handles_labels()
    seen, h2, l2 = set(), [], []
    for h, l in zip(handles, labels_):
        if l not in seen:
            seen.add(l); h2.append(h); l2.append(l)
    # matplotlib fills legends column-wise; reorder so that reading order is row-wise (same as ORDER)
    ncol = 5
    nrow = int(math.ceil(len(h2) / float(ncol)))
    order = []
    for c in range(ncol):
        for r in range(nrow):
            k = r * ncol + c
            if k < len(h2):
                order.append(k)
    h2 = [h2[k] for k in order]
    l2 = [l2[k] for k in order]
    fig.legend(h2, l2, loc="lower center", ncol=ncol, frameon=False,
               fontsize=7, bbox_to_anchor=(0.5, -0.005))
    fig.suptitle(title or "", fontsize=9, y=0.995)
    fig.tight_layout(rect=(0, 0.045, 1, 0.985))
    save_fig(fig, fname)


def fig_size(rows, fname):
    gen = np.array([r["genome_bp"] for r in rows], float) / 1e6
    tot = np.array([r["pct_genome_masked"] for r in rows], float)
    clas = np.array([r["pct_genome_masked"]
                     - (r.get("pctGenome_Unknown") or 0.0)
                     - (r.get("pctGenome_Unspecified") or 0.0) for r in rows], float)
    uncl = np.array([r["pctMasked_unclassified"] for r in rows], float)

    def r_(a, b):
        a = np.asarray(a, float); b = np.asarray(b, float)
        ok = np.isfinite(a) & np.isfinite(b)
        if ok.sum() < 3:
            return float("nan")
        return float(np.corrcoef(a[ok], b[ok])[0, 1])

    fig, axes = plt.subplots(1, 3, figsize=(10.2, 3.3))
    for ax, (y, lab, ttl) in zip(axes, [
        (tot, "% of genome masked", "All repeats"),
        (clas, "% of genome, classified only", "Classified repeats"),
        (uncl, "% of masked, unclassified", "Unclassified share"),
    ]):
        ok = np.isfinite(gen) & np.isfinite(y)
        ax.scatter(gen[ok], y[ok], s=26, c="#4C72B0", edgecolor="white", linewidth=0.5, zorder=3)
        if ok.sum() >= 3:
            m, b = np.polyfit(gen[ok], y[ok], 1)
            xs = np.linspace(gen[ok].min(), gen[ok].max(), 50)
            ax.plot(xs, m * xs + b, "--", color="#C44E52", lw=0.9, zorder=2)
        ax.set_xlabel("Genome size (Mb)")
        ax.set_ylabel(lab)
        ax.set_title("%s   r = %.3f" % (ttl, r_(gen, y)), fontsize=8)
    fig.tight_layout()
    save_fig(fig, fname)
    return {"r_size_vs_total": r_(gen, tot), "r_size_vs_classified": r_(gen, clas),
            "r_size_vs_unclassified_share": r_(gen, uncl)}


def fig_heatmap(rows, fname):
    keys = [k for k in ORDER if any((r.get("pctMasked_" + k) or 0) > 0 for r in rows)]
    M = np.array([[r["pctMasked_" + k] for k in keys] for r in rows])
    fig, ax = plt.subplots(figsize=(7.4, 0.32 * len(rows) + 1.2))
    im = ax.imshow(M, aspect="auto", cmap="YlOrRd", vmin=0, vmax=np.nanmax(M))
    ax.set_xticks(range(len(keys)))
    ax.set_xticklabels(keys, rotation=45, ha="right", fontsize=7)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(["%s (%s)" % (r["code"], NAMES.get(r["code"], "")) for r in rows], fontsize=6.5)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M[i, j]
            if np.isfinite(v) and v >= 0.5:
                ax.text(j, i, "%.1f" % v, ha="center", va="center", fontsize=5.5,
                        color="white" if v > np.nanmax(M) * 0.6 else "black")
    ax.set_title("% of masked bases by repeat class", fontsize=8)
    cb = fig.colorbar(im, ax=ax, shrink=0.8)
    cb.ax.tick_params(labelsize=6)
    fig.tight_layout()
    save_fig(fig, fname)


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else "."
    outdir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(root, "_summary")
    os.makedirs(outdir, exist_ok=True)
    style()
    data = collect(root)
    print("collected: %d / %d" % (len(data), len(SPECIES)))
    if not data:
        sys.exit("no parseRM outputs found")
    g_by_sp, qc = build_matrices(data)
    global qc_genome
    qc_genome = {sp: qc[sp]["genome"] for sp in qc}
    rows = write_table(os.path.join(outdir, "Table1_TE_per_species.csv"), g_by_sp, qc)
    labels = next(iter(data.values()))["labels"]
    write_landscape_csv(os.path.join(outdir, "landscape_pctMasked.csv"), g_by_sp, labels, "masked")
    write_landscape_csv(os.path.join(outdir, "landscape_pctGenome.csv"), g_by_sp, labels, "genome")
    stats = {"qc": qc, "correlations": {}, "n_species": len(data)}
    stats["correlations"] = fig_size(rows, os.path.join(outdir, "fig4_size_vs_repeat.png"))
    fig_landscape(g_by_sp, labels, os.path.join(outdir, "fig1_landscape_pctMasked.png"),
                  "masked", False, "Repeat landscape across 13 carabid beetles (% of masked bases)")
    fig_landscape(g_by_sp, labels, os.path.join(outdir, "fig2_landscape_pctGenome.png"),
                  "genome", False, "Repeat landscape across 13 carabid beetles (% of genome)")
    fig_landscape(g_by_sp, labels, os.path.join(outdir, "fig3_classified_only.png"),
                  "masked", True, "Repeat landscape, classified repeats only (% of masked bases)")
    # common y-axis version (compare peak heights across species; fig1 is the independent-y version)
    global_max = 0.0
    for s in g_by_sp:
        v = sum(g_by_sp[s][k] for k in g_by_sp[s])
        d = v.sum()
        if d:
            global_max = max(global_max, float(v.max()) / d * 100)
    fig_landscape(g_by_sp, labels, os.path.join(outdir, "fig1b_landscape_sharedY.png"),
                  "masked", False, "Repeat landscape, common y-axis (compare peak height across species)",
                  ymax=global_max * 1.05)
    fig_heatmap(rows, os.path.join(outdir, "fig5_class_composition.png"))
    with open(os.path.join(outdir, "stats.json"), "w", encoding="utf-8") as fh:
        json.dump(stats, fh, ensure_ascii=False, indent=2)
    # console summary
    print("%-5s %12s %10s %8s %8s" % ("SP", "genome_Mb", "%masked", "%uncl", "qc_diff"))
    for r in rows:
        print("%-5s %12.1f %10.2f %8.2f %8.2f" % (
            r["code"], r["genome_bp"] / 1e6, r["pct_genome_masked"],
            r["pctMasked_unclassified"], r["qc_diff_pct"]))
    print(json.dumps(stats["correlations"], indent=2))
    print("outputs ->", outdir)


if __name__ == "__main__":
    main()
