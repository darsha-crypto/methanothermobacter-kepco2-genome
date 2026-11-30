#!/usr/bin/env python3
"""Turn the KBase FastANI report (index.html of FastANI v1.33 app, all-vs-all of 12 genomes) into tables.

Usage:
    python scripts/03_fastani_matrix.py [--report data/kbase_reports/fastani_report_index.html] [--out results/ani]

Writes FastANI_pairwise.tsv (query, reference, ANI, matched and total fragments) and
FastANI_matrix_mean_reciprocal.tsv (mean of the two directions; NA = below FastANI's ~80% reporting limit).
"""
import argparse, html, os, re

LAB = {"Kepco2_polished.contigs": "Methanothermobacter sp. KEPCO-2",
       "GCF_008033705.1_assembly": "Methanothermobacter sp. KEPCO-1",
       "GCF_009917665.1_assembly": "Methanothermobacter sp. THM-2",
       "GCF_009914355.1_assembly": "Methanothermobacter sp. THM-1",
       "GCF_000828575.1_assembly": "Methanothermobacter sp. CaT2",
       "GCF_000145295.1_assembly": "Methanothermobacter marburgensis Marburg",
       "Methanothermobacter_marburgensis_Clermont_GCF_041928885.1.assembly": "Methanothermobacter marburgensis Clermont",
       "Methanothermobacter_thermautotrophicus_DeltaH.assembly": "Methanothermobacter thermautotrophicus Delta H",
       "GCF_003385755.1_assembly": "Methanothermobacter defluvii DSM 7466",
       "Methanothermobacter_wolfeii_strain.BSEL-1": "Methanothermobacter wolfeii BSEL-1",
       "GCF_900095815.1_assembly": "Methanothermobacter wolfeii SIV6",
       "Methanothermobacter_tenebrarum.RMAS.assembly": "Methanothermobacter tenebrarum RMAS"}

ap = argparse.ArgumentParser()
ap.add_argument("--report", default="data/kbase_reports/fastani_report_index.html")
ap.add_argument("--out", default="results/ani")
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
t = re.sub(r"<script.*?</script>", "", open(a.report).read(), flags=re.S)
w = html.unescape(re.sub(r"<[^>]+>", " ", t)).split()
i = w.index("Visualization") + 1; rows = []
while i + 5 < len(w) and w[i + 5] == "PDF":
    rows.append((LAB[w[i]], LAB[w[i + 1]], float(w[i + 2]), int(w[i + 3]), int(w[i + 4]))); i += 6
G = list(LAB.values()); d = {(q, r): v for q, r, v, *_ in rows}
with open(os.path.join(a.out, "FastANI_pairwise.tsv"), "w") as o:
    o.write("query\treference\tANI_percent\tmatched_fragments\ttotal_query_fragments\n")
    for r in sorted(rows, key=lambda r: -r[2]):
        o.write("\t".join(map(str, r)) + "\n")
with open(os.path.join(a.out, "FastANI_matrix_mean_reciprocal.tsv"), "w") as o:
    o.write("\t" + "\t".join(G) + "\n")
    for x in G:
        vals = []
        for y in G:
            v = [d[k] for k in ((x, y), (y, x)) if k in d]
            vals.append("100" if x == y else ("%.2f" % (sum(v) / len(v)) if v else "NA"))
        o.write(x + "\t" + "\t".join(vals) + "\n")
k = "Methanothermobacter sp. KEPCO-2"
for y in G[1:]:
    v = [d[t] for t in ((k, y), (y, k)) if t in d]
    print(f"{y}\t{sum(v)/len(v):.2f}")
