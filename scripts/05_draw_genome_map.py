#!/usr/bin/env python3
"""Fig. 1: circular genome map of Methanothermobacter sp. KEPCO-2 from the Flye assembly and the Prokka GFF3.
Usage: python draw_fig1.py <assembly.fasta> <prokka.gff> <out_prefix>
Rings (outside in): Mb scale; CDS forward strand; CDS reverse strand; tRNA and rRNA genes;
GC content (deviation from the genome mean, 5-kb windows, 1-kb step); GC skew (G-C)/(G+C)."""
import sys, re, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib import font_manager
from pycirclize import Circos
fams = [f.name for f in font_manager.fontManager.ttflist]
plt.rcParams.update({"font.family": next((f for f in ("Arial", "Liberation Sans", "DejaVu Sans") if f in fams)),
                     "pdf.fonttype": 42, "svg.fonttype": "none"})
fa, gff, out = sys.argv[1:4]
seq = "".join(l.strip() for l in open(fa) if not l.startswith(">")).upper(); L = len(seq)
genes, cds = {}, set()
for l in open(gff):
    if l.startswith("#") or l.count("\t") < 8: continue
    c = l.rstrip("\n").split("\t"); a = dict(x.strip().split("=", 1) for x in c[8].split(";") if "=" in x)
    if c[2] == "gene": genes[a["ID"]] = (int(c[3]) - 1, int(c[4]), c[6], a.get("product", ""))
    if c[2] == "CDS": cds.add(a["Parent"].replace("_mRNA", ""))
CDSf = [(s, e) for g, (s, e, st, p) in genes.items() if g in cds and st == "+"]
CDSr = [(s, e) for g, (s, e, st, p) in genes.items() if g in cds and st == "-"]
rna = [(s, e, "rRNA" if "ribosomal RNA" in p else "tRNA") for g, (s, e, st, p) in genes.items() if g not in cds]
print("CDS +", len(CDSf), "CDS -", len(CDSr), "tRNA", sum(r[2] == "tRNA" for r in rna), "rRNA", sum(r[2] == "rRNA" for r in rna))
W, S = 5000, 1000
pos = np.arange(0, L, S); gc = []; sk = []
for p in pos:
    w = (seq + seq[:W])[p:p + W]; g, c = w.count("G"), w.count("C")
    gc.append((g + c) / W); sk.append((g - c) / (g + c) if g + c else 0)
gc = np.array(gc) - np.mean(gc); sk = np.array(sk)
x = pos + W / 2; x[x > L] = L
C = {"cds": "#2b5c8a", "tRNA": "#c0392b", "rRNA": "#8e44ad", "gcp": "#4d4d4d", "gcn": "#9e9e9e", "skp": "#1b9e77", "skn": "#d95f02"}
circos = Circos({"KEPCO-2": L}, space=0)
sec = circos.sectors[0]
sec.axis(fc="none", ec="none")
t0 = sec.add_track((97, 98)); t0.axis(fc="black")
t0.xticks_by_interval(100_000, label_size=6, label_orientation="vertical",
                      label_formatter=lambda v: f"{v/1e6:.1f} Mb" if v % 500_000 == 0 else "", tick_length=1.5)
t1 = sec.add_track((89, 95.5)); t1.axis(fc="#f4f6f8", ec="none")
for s, e in CDSf: t1.rect(s, e, fc=C["cds"], ec="none", lw=0)
t2 = sec.add_track((82, 88.5)); t2.axis(fc="#f4f6f8", ec="none")
for s, e in CDSr: t2.rect(s, e, fc=C["cds"], ec="none", lw=0)
t3 = sec.add_track((76, 81)); t3.axis(fc="none", ec="none")
for s, e, k in rna: t3.rect(s - 1500, e + 1500, fc=C[k], ec="none", lw=0)
t4 = sec.add_track((58, 74)); t4.axis(fc="none", ec="none")
v = np.abs(gc).max()
t4.fill_between(x, np.where(gc > 0, gc, 0), vmin=-v, vmax=v, color=C["gcp"], lw=0)
t4.fill_between(x, np.where(gc < 0, gc, 0), vmin=-v, vmax=v, color=C["gcn"], lw=0)
t5 = sec.add_track((38, 56)); t5.axis(fc="none", ec="none")
v = np.abs(sk).max()
t5.fill_between(x, np.where(sk > 0, sk, 0), vmin=-v, vmax=v, color=C["skp"], lw=0)
t5.fill_between(x, np.where(sk < 0, sk, 0), vmin=-v, vmax=v, color=C["skn"], lw=0)
circos.text(f"$\\it{{Methanothermobacter}}$ sp.\nKEPCO-2\n\n{L:,} bp\nGC {100*(seq.count('G')+seq.count('C'))/L:.1f}%\ncircular chromosome",
            size=8, r=0)
fig = circos.plotfig(figsize=(7.2, 7.2), dpi=600)
fig.legend(handles=[Patch(color=C["cds"], label="CDS (outer, forward; inner, reverse strand)"), Patch(color=C["tRNA"], label="tRNA gene"),
                    Patch(color=C["rRNA"], label="rRNA gene"), Patch(color=C["gcp"], label="GC content above mean"),
                    Patch(color=C["gcn"], label="GC content below mean"), Patch(color=C["skp"], label="GC skew +"),
                    Patch(color=C["skn"], label="GC skew −")], loc="lower center", ncol=4, frameon=False, fontsize=6.5,
           bbox_to_anchor=(0.5, -0.005))
for ext in ("png", "pdf", "svg"):
    fig.savefig(f"{out}.{ext}", dpi=600 if ext == "png" else None, bbox_inches="tight")
