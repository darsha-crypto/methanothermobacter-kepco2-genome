"""Run inside the KBase Narrative 194524 (Python kernel) to build data/pangenome15_summary.json.

Inputs (KBase objects of workspace 194524, 4 December 2026):
  Methanothermobacter_15_Pangenome      OrthoMCL pangenome (Build Pangenome with OrthoMCL v2.0, module 0.0.8)
  pg15_<accession>_<strain>.RAST        RASTtk v1.073 genomes (Annotate Genome/Assembly with RASTtk v1.9.5)
  pg15_<accession>_<strain>.COG         Annotate Domains in a Genome v1.0.10, library COGs-1.0-3.19-only
  Methanothermobacter_15_SpeciesTree    Insert Set of Genomes Into SpeciesTree v2.2.0 (app 0.1.4)
  FastANI report 194524/386/1           Compute ANI with FastANI (app 0.1.3)
COG2CAT maps each COG to its functional category (first letter of column 2 of NCBI cog-20.def.tab).
The narrative kernel has no numpy, so everything is plain Python.
"""
import collections, json, math, random, re
from biokbase.narrative.clients import get as gc

WS = 194524
ws = gc("workspace")
COG2CAT = {}  # filled from cog-20.def.tab before running

genomes = {i[1]: f"{WS}/{i[0]}/{i[4]}" for i in ws.list_objects({"ids": [WS], "type": "KBaseGenomes.Genome"})
           if i[1].startswith("pg15_") and i[1].endswith(".RAST")}
P = ws.get_objects2({"objects": [{"ref": f"{WS}/Methanothermobacter_15_Pangenome"}]})["data"][0]["data"]
G = P["genome_refs"]; n = len(G); gi = {g: i for i, g in enumerate(G)}
name = {ref: nm[5:-5] for nm, ref in genomes.items()}

# best-scoring COG per gene
cog = {}
for i in ws.list_objects({"ids": [WS], "type": "KBaseGeneFamilies.DomainAnnotation"}):
    if not (i[1].startswith("pg15_") and i[1].endswith(".COG")): continue
    d = ws.get_objects2({"objects": [{"ref": f"{WS}/{i[0]}/{i[4]}"}]})["data"][0]["data"]
    best = {}
    for genes in d["data"].values():
        for g in genes:
            b, s = None, -1
            for acc, hits in g[4].items():
                if acc.startswith("COG"):
                    for h in hits:
                        if h[3] > s: s, b = h[3], acc
            if b: best[g[0]] = b
    cog[d["genome_ref"]] = best

# families: gene counts per genome and majority COG category
fam = []
for o in P["orthologs"]:
    cnt = [0] * n; cats = collections.Counter()
    for gid, _, ref in o["orthologs"]:
        cnt[gi[ref]] += 1
        c = cog.get(ref, {}).get(gid)
        if c in COG2CAT: cats[COG2CAT[c][0]] += 1
    fam.append((cnt, cats.most_common(1)[0][0] if cats else ""))
cls = lambda c: "core" if all(c) else ("singleton" if sum(1 for x in c if x) == 1 else "accessory")

# per genome: protein-coding genes, genes in homolog families, singleton genes, homolog families,
# gene families, genome-specific families
per = []
for i, g in enumerate(G):
    r = [0] * 6
    for cnt, c in fam:
        if cnt[i]:
            r[0] += cnt[i]; r[4] += 1
            if sum(cnt) > 1: r[1] += cnt[i]; r[3] += 1
            else: r[2] += 1
            if cls(cnt) == "singleton": r[5] += 1
    per.append(r)

# accumulation curves (1,000 random orders) and Heaps' law fit to the medians
bits = [sum(1 << j for j, (cnt, _) in enumerate(fam) if cnt[i]) for i in range(n)]
random.seed(1); pan = [[] for _ in range(n)]; core = [[] for _ in range(n)]
for _ in range(1000):
    o = list(range(n)); random.shuffle(o); u = 0; a = None
    for k, i in enumerate(o):
        u |= bits[i]; a = bits[i] if a is None else a & bits[i]
        pan[k].append(bin(u).count("1")); core[k].append(bin(a).count("1"))
def q(v, p):
    v = sorted(v); x = (len(v) - 1) * p; lo = int(x); hi = min(lo + 1, len(v) - 1); return v[lo] + (v[hi] - v[lo]) * (x - lo)
acc = [[k + 1] + [round(q(pan[k], p)) for p in (.5, .025, .975)] + [round(q(core[k], p)) for p in (.5, .025, .975)] for k in range(n)]
xs = [math.log(a[0]) for a in acc]; ys = [math.log(a[1]) for a in acc]
mx, my = sum(xs) / n, sum(ys) / n
gamma = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
# FastANI, species tree and the methanogenesis gene matrix (patterns of scripts/07_methanogenesis_gene_matrix.py,
# copies counted per family assigned by majority vote) were added to the same JSON in the narrative.
