# -*- coding: utf-8 -*-
"""Phylogenetic independent contrasts (Felsenstein PIC).

Tests whether the correlation between repeat content and genome size is merely
phylogenetic inertia, using independent contrasts computed on the species tree.

Usage: python te_phylo_correction.py <treefile> <Table1.csv>
Output: console + te_phylo_pic.json written next to Table1.csv
"""
import sys, os, json, csv
import numpy as np


# ---------------- Newick parsing ----------------
class Node(object):
    __slots__ = ("children", "length", "name")

    def __init__(self):
        self.children = []
        self.length = 0.0
        self.name = ""


def parse_newick(s):
    s = s.strip()
    i = 0
    n = len(s)

    def parse_node():
        nonlocal i
        node = Node()
        if s[i] == "(":
            i += 1
            while True:
                node.children.append(parse_node())
                if s[i] == ",":
                    i += 1
                    continue
                if s[i] == ")":
                    i += 1
                    break
                raise ValueError("bad newick at %d: %r" % (i, s[i:i + 20]))
            # internal node label/support: read up to : , ) ;
            start = i
            while i < n and s[i] not in ":,);":
                i += 1
            node.name = s[start:i].strip()
        else:
            start = i
            while i < n and s[i] not in ":,();":
                i += 1
            node.name = s[start:i].strip()
        if i < n and s[i] == ":":
            i += 1
            start = i
            while i < n and s[i] not in ",();":
                i += 1
            try:
                node.length = float(s[start:i])
            except ValueError:
                node.length = 0.0
        return node

    root = parse_node()
    return root


def tips(node):
    if not node.children:
        return [node.name]
    out = []
    for c in node.children:
        out += tips(c)
    return out


def prune(node, keep):
    """Drop leaves not in keep; collapse single-child nodes and sum branch lengths."""
    if not node.children:
        return node if node.name in keep else None
    new = []
    for c in node.children:
        p = prune(c, keep)
        if p is not None:
            new.append(p)
    if not new:
        return None
    if len(new) == 1:
        child = new[0]
        child.length = child.length + node.length
        return child
    node.children = new
    return node


# ---------------- PIC ----------------
def pic(node, trait):
    """Return (node value, cumulative variance, list of contrasts [(contrast, variance)])."""
    if not node.children:
        return trait[node.name], 0.0, []
    vals = []
    contrasts = []
    for c in node.children:
        v, var, cs = pic(c, trait)
        vals.append((v, var + c.length))
        contrasts += cs
    # merge polytomies sequentially (zero-length internal branches)
    v1, a1 = vals[0]
    for v2, a2 in vals[1:]:
        diff = v1 - v2
        var = a1 + a2
        contrasts.append((diff, var))
        v1 = (v1 * a2 + v2 * a1) / var
        a1 = a1 * a2 / var
    return v1, a1, contrasts


def standardized(contrasts):
    c = np.array([x[0] for x in contrasts], float)
    v = np.array([x[1] for x in contrasts], float)
    ok = v > 0
    return c[ok] / np.sqrt(v[ok])


def pic_r(raw, tx, ty, keep):
    cx = standardized(pic(prune(parse_newick(raw), keep), tx)[2])
    cy = standardized(pic(prune(parse_newick(raw), keep), ty)[2])
    k = min(len(cx), len(cy))
    r = float(np.corrcoef(cx[:k], cy[:k])[0, 1])
    # slope through the origin (standard PIC regression)
    slope = float(np.sum(cx[:k] * cy[:k]) / np.sum(cx[:k] ** 2)) if np.sum(cx[:k] ** 2) else np.nan
    return r, slope, k


def main():
    treefile, table = sys.argv[1], sys.argv[2]
    raw = open(treefile, encoding="utf-8", errors="replace").read().strip()
    if not raw.endswith(";"):
        raw += ";"
    tree = parse_newick(raw)
    all_tips = tips(tree)

    rows = list(csv.DictReader(open(table, encoding="utf-8-sig")))
    codes = [r["code"] for r in rows]
    print("tree tips: %d | trait rows: %d | shared: %d" % (len(all_tips), len(rows), len(set(codes) & set(all_tips))))

    def col(name):
        return {r["code"]: float(r[name]) for r in rows}

    genome = col("genome_bp")
    total = col("pct_genome_masked")
    uncl = col("pctMasked_unclassified")
    classified = {k: total[k] - float(next(r for r in rows if r["code"] == k)["pctGenome_Unknown"])
                  - float(next(r for r in rows if r["code"] == k)["pctGenome_Unspecified"]) for k in total}

    keep = [c for c in codes if c in set(all_tips)]
    res = {}
    for label, y in [("size_vs_total", total), ("size_vs_classified", classified),
                     ("size_vs_unclassified_share", uncl)]:
        r, slope, k = pic_r(raw, genome, y, keep)
        # raw (uncorrected) correlation for comparison
        xv = np.array([genome[c] for c in keep], float)
        yv = np.array([y[c] for c in keep], float)
        r0 = float(np.corrcoef(xv, yv)[0, 1])
        res[label] = {"pearson_r": r0, "pic_r": r, "pic_slope": slope, "n_contrasts": k}
        print("%-28s Pearson r=%+.3f   PIC r=%+.3f  (n=%d)" % (label, r0, r, k))

    out = os.path.join(os.path.dirname(table) or ".", "te_phylo_pic.json")
    json.dump({"n_species": len(keep), "tips_used": keep, "results": res},
              open(out, "w", encoding="utf-8"), ensure_ascii=False, indent=2)
    print("->", out)


if __name__ == "__main__":
    main()
