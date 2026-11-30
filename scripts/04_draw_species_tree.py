#!/usr/bin/env python3
"""Draw Fig. 2: the KBase species tree (Insert Set of Genomes Into SpeciesTree v2.2.0; 49 core COG families,
FastTree2) of the 12 pangenome genomes and their 10 nearest public relatives.

Usage:
    python scripts/04_draw_species_tree.py [--tree data/kbase_reports/SpeciesTree_corrected_labels.newick] [--out results/figures]
Writes Fig2_species_tree.{png,pdf,svg} and a clean Newick (Fig2_species_tree.nwk) with readable tip names.
The tree is midpoint-rooted on the Methanobacterium clade; support values are FastTree local supports.
"""
import argparse, io, os, re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from Bio import Phylo

fams = [f.name for f in font_manager.fontManager.ttflist]
FONT = next((f for f in ("Arial", "Liberation Sans", "Helvetica", "DejaVu Sans") if f in fams), "DejaVu Sans")
plt.rcParams.update({"font.family": FONT, "font.size": 7, "pdf.fonttype": 42, "svg.fonttype": "none"})

ap = argparse.ArgumentParser()
ap.add_argument("--tree", default="data/kbase_reports/SpeciesTree_corrected_labels.newick")
ap.add_argument("--out", default="results/figures")
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)

# KBase label -> (italic part, plain part, is user genome)
NAMES = {
    "194524/4/1": ("Methanothermobacter", "sp. KEPCO-2 (this study)"),
    "194524/102/1": ("Methanothermobacter", "sp. KEPCO-1"),
    "194524/101/1": ("Methanothermobacter", "sp. THM-2"),
    "194524/129/1": ("Methanothermobacter", "sp. THM-1"),
    "194524/95/1": ("Methanothermobacter", "sp. CaT2"),
    "194524/105/1": ("Methanothermobacter marburgensis", "Marburg"),
    "194524/267/1": ("Methanothermobacter marburgensis", "Clermont"),
    "194524/91/1": ("Methanothermobacter thermautotrophicus", "ΔH"),
    "194524/92/1": ("Methanothermobacter defluvii", "DSM 7466"),
    "194524/97/1": ("Methanothermobacter wolfeii", "BSEL-1"),
    "194524/107/1": ("Methanothermobacter wolfeii", "SIV6"),
    "194524/89/1": ("Methanothermobacter tenebrarum", "RMAS"),
}

def pretty(label):
    m = re.search(r"User Genome (\d+/\d+/\d+)", label)
    if m:
        it, pl = NAMES[m.group(1)]; return it, pl, True, m.group(1) == "194524/4/1"
    m = re.match(r"(.+?) \[GCF (\d+\.\d)\]", label)
    name, acc = m.group(1), "GCF_" + m.group(2)
    parts = name.split(" ")
    if len(parts) >= 2 and parts[1] == "sp.":
        it, pl = parts[0], " ".join(parts[1:])
    else:
        it, pl = " ".join(parts[:2]), " ".join(parts[2:])
    return it, (pl + " " if pl else "") + acc, False, False

raw = open(a.tree).read().strip()
# protect labels containing spaces/brackets so Bio.Phylo can parse them
labels = re.findall(r"[(,]([^(),:]+?\[[^\]]+\]):", raw)
tmp = raw
for i, l in enumerate(labels):
    tmp = tmp.replace(l + ":", f"T{i}:", 1)
tree = Phylo.read(io.StringIO(tmp), "newick")
lab = {f"T{i}": pretty(l) for i, l in enumerate(labels)}
outg = [c for c in tree.get_terminals() if lab[c.name][0].startswith("Methanobacterium")]
tree.root_with_outgroup(tree.common_ancestor(outg))
tree.ladderize(reverse=True)

# clean Newick
clean = io.StringIO()
t2 = Phylo.read(io.StringIO(tmp), "newick"); t2.root_with_outgroup(t2.common_ancestor([c for c in t2.get_terminals() if lab[c.name][0].startswith("Methanobacterium")])); t2.ladderize(reverse=True)
for c in t2.get_terminals():
    it, pl, _, _ = lab[c.name]; c.name = re.sub(r"[^A-Za-z0-9_.-]+", "_", f"{it} {pl}").strip("_")
Phylo.write(t2, os.path.join(a.out, "Fig2_species_tree.nwk"), "newick")

fig, ax = plt.subplots(figsize=(7.2, 5.2))
def lab_fn(c):
    return None
Phylo.draw(tree, axes=ax, do_show=False, label_func=lambda c: "", show_confidence=False)
xmax = max(tree.distance(c) for c in tree.get_terminals())
# tip labels
ys = {c: i + 1 for i, c in enumerate(tree.get_terminals())}
for c, y in ys.items():
    x = tree.distance(c)
    it, pl, user, k2 = lab[c.name]
    col = "#c0392b" if k2 else ("black" if it.startswith("Methanothermobacter") else "#7f7f7f")
    w = "bold" if k2 else "normal"
    t = ax.text(x + xmax * 0.012, y, r"$\it{" + it.replace(" ", r"\ ") + "}$ " + pl, va="center", fontsize=6.6, color=col, fontweight=w)
def ny(cl):  # node y as drawn by Bio.Phylo: midpoint of first and last child
    return ys[cl] if cl.is_terminal() else (ny(cl.clades[0]) + ny(cl.clades[-1])) / 2
# support values >= 0.9 on internal nodes (FastTree local support)
for cl in tree.get_nonterminals():
    if cl.confidence is not None and cl != tree.root and cl.confidence >= 0.9 and len(cl.get_terminals()) < len(tree.get_terminals()):
        x = tree.distance(cl); y = ny(cl)
        ax.text(x - xmax * 0.008, y - 0.35, f"{cl.confidence:.2f}".rstrip("0").rstrip("."), fontsize=5, ha="right", va="bottom", color="#555555")
for line in ax.get_lines():
    line.set_linewidth(0.8)
for coll in ax.collections:
    coll.set_linewidth(0.8)
ax.set_xlim(-xmax * 0.02, xmax * 1.6); ax.set_ylim(len(ys) + 0.8, 0.2)
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.set_yticks([]); ax.set_ylabel(""); ax.set_xlabel("Substitutions per site", fontsize=7)
ax.tick_params(axis="x", labelsize=6)
for ext in ("png", "pdf", "svg"):
    fig.savefig(os.path.join(a.out, f"Fig2_species_tree.{ext}"), dpi=600 if ext == "png" else None, bbox_inches="tight")
print("tips", len(ys))
