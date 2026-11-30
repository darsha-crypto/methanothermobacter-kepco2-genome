#!/usr/bin/env python3
"""Fig. 6 data: genes of hydrogenotrophic methanogenesis, energy conservation, formate and N2 utilization in the
12 pangenome genomes.
1. Genes are found by their RASTtk product names (patterns in ROWS) in data/annotation/*_RASTtk.gff.gz.
2. Copies are then counted per orthologous family of the pangenome (results/pangenome/Pangenome_gene_families.tsv);
   each family is assigned to the gene named by most of its members, so misnamed members are still counted.
3. Manual corrections, each checked against the NCBI PGAP annotation of the genome:
   - nifE: only the nif-operon family cluster1645; the core NifE-like paralog family cluster995 (all 12 genomes,
     including those without nitrogenase) is excluded.
   - nifN: dropped (could not be confirmed in a second annotation).
   - M. wolfeii SIV6 mtrD and mtrE: present in PGAP (tetrahydromethanopterin S-methyltransferase subunits D/E) but
     not called by RASTtk; set to 1 and marked with a dagger in the figure (in 08_draw_methanogenesis_genes.py).
Usage: python scripts/07_methanogenesis_gene_matrix.py   (writes results/methanogenesis/)
"""
import json,csv,collections,os
os.makedirs('results/methanogenesis',exist_ok=True)
import glob,re,collections,urllib.parse,json,os
G=[('Methanothermobacter_sp_KEPCO-2','sp. KEPCO-2'),('Methanothermobacter_sp_KEPCO-1','sp. KEPCO-1'),('Methanothermobacter_sp_THM-2','sp. THM-2'),
('Methanothermobacter_marburgensis_Marburg','M. marburgensis Marburg'),('Methanothermobacter_marburgensis_Clermont','M. marburgensis Clermont'),
('Methanothermobacter_sp_CaT2','sp. CaT2'),('Methanothermobacter_thermautotrophicus_DeltaH','M. thermautotrophicus ΔH'),('Methanothermobacter_defluvii_DSM7466','M. defluvii DSM 7466'),
('Methanothermobacter_sp_THM-1','sp. THM-1'),('Methanothermobacter_wolfeii_BSEL-1','M. wolfeii BSEL-1'),('Methanothermobacter_wolfeii_SIV6','M. wolfeii SIV6'),('Methanothermobacter_tenebrarum_RMAS','M. tenebrarum RMAS')]
ROWS=[
('CO$_2$ → methyl-H$_4$MPT',[
 ('fwdA','Formyl-MFR dehydrogenase A',r'^Formylmethanofuran dehydrogenase subunit A'),
 ('fwdB','Formyl-MFR dehydrogenase B (W)',r'Formylmethanofuran dehydrogenase \(tungsten\) subunit B'),
 ('fwdC','Formyl-MFR dehydrogenase C (W)',r'Formylmethanofuran dehydrogenase \(tungsten\) subunit C'),
 ('fwdD','Formyl-MFR dehydrogenase D (W)',r'Formylmethanofuran dehydrogenase \(tungsten\) subunit D'),
 ('fmdB','Formyl-MFR dehydrogenase B (Mo)',r'Formylmethanofuran dehydrogenase \(molybdenum\) subunit B'),
 ('fmdC','Formyl-MFR dehydrogenase C/D (Mo)',r'Formylmethanofuran dehydrogenase \(molybdenum\) subunit C'),
 ('ftr','Formyl-MFR:H$_4$MPT formyltransferase',r'^Formylmethanofuran--tetrahydromethanopterin N-formyltransferase'),
 ('mch','Methenyl-H$_4$MPT cyclohydrolase',r'methenyltetrahydromethanopterin cyclohydrolase'),
 ('mtd','F$_{420}$-dependent methylene-H$_4$MPT dehydrogenase',r'^F420-dependent methylenetetrahydromethanopterin dehydrogenase'),
 ('hmd','H$_2$-forming methylene-H$_4$MPT dehydrogenase',r'^H\(2\)-dependent N5,N10-methylenetetrahydromethanopterin dehydrogenase$'),
 ('mer','Methylene-H$_4$MPT reductase',r'^F420-dependent N\(5\),N\(10\)-methylenetetrahydromethanopterin reductase')]),
('Methyl transfer and methane formation',[
 *[(f'mtr{x}',f'Methyl-H$_4$MPT:CoM methyltransferase {x}',rf'coenzyme M methyltransferase subunit {x}\b') for x in 'ABCDEFGH'],
 ('mcrA','Methyl-CoM reductase α',r'^Methyl coenzyme M reductase alpha subunit|methyl-coenzyme M reductase subunit alpha'),
 ('mcrB','Methyl-CoM reductase β',r'^Methyl coenzyme M reductase beta subunit|methyl-coenzyme M reductase subunit beta'),
 ('mcrG','Methyl-CoM reductase γ',r'^Methyl coenzyme M reductase gamma subunit|methyl-coenzyme M reductase subunit gamma'),
 ('mcrD','Methyl-CoM reductase operon protein D',r'^Methyl coenzyme M reductase operon protein D'),
 ('mcrC','Methyl-CoM reductase operon protein C',r'^Methyl coenzyme M reductase operon protein C')]),
('Hydrogenases and heterodisulfide reductase',[
 ('frhA','F$_{420}$-reducing hydrogenase α',r'^Coenzyme F420 hydrogenase alpha subunit'),
 ('frhB','F$_{420}$-reducing hydrogenase β',r'^Coenzyme F420 hydrogenase beta subunit'),
 ('frhG','F$_{420}$-reducing hydrogenase γ',r'^Coenzyme F420 hydrogenase gamma subunit'),
 ('mvhA','Methyl-viologen-reducing hydrogenase α',r"^CoB--CoM-reducing hydrogenase \(Cys\) alpha"),
 ('mvhG','Methyl-viologen-reducing hydrogenase γ',r'^CoB--CoM-reducing hydrogenase \(Cys\) gamma'),
 ('mvhD','Methyl-viologen-reducing hydrogenase δ',r'^CoB--CoM-reducing hydrogenase \(Cys\) delta'),
 ('hdrA','Heterodisulfide reductase A',r'^CoB--CoM heterodisulfide reductase subunit A'),
 ('hdrB','Heterodisulfide reductase B',r'^CoB--CoM heterodisulfide reductase subunit B'),
 ('hdrC','Heterodisulfide reductase C',r'^CoB--CoM heterodisulfide reductase subunit C'),
 ('ehaO','Energy-converting hydrogenase A, large subunit',r'Energy conserving hydrogenase Eha large subunit'),
 ('ehbN','Energy-converting hydrogenase B, large subunit',r'Energy conserving hydrogenase Ehb large subunit')]),
('ATP synthesis',[
 ('atpA','A$_1$A$_o$ ATP synthase A',r'^V-type ATP synthase subunit A|^ATP synthase subunit A$'),
 ('atpB','A$_1$A$_o$ ATP synthase B',r'^V-type ATP synthase subunit B')]),
('Formate and N$_2$ utilization',[
 ('fdhA','Formate dehydrogenase α',r'^(Tungsten-containing )?[Ff]ormate dehydrogenase,? (alpha subunit(?! related)|subunit alpha)|^NAD-dependent formate dehydrogenase alpha'),
 ('fdhB','Formate dehydrogenase β',r'^(Tungsten-containing )?[Ff]ormate dehydrogenase,? beta subunit(?! related)'),
 ('nifH','Nitrogenase Fe protein',r'NifH$|^nitrogenase iron protein$'),
 ('nifD','Nitrogenase MoFe α',r'^Nitrogenase \(molybdenum-iron\) alpha chain|^nitrogenase molybdenum-iron protein subunit alpha|^nitrogenase subunit alpha'),
 ('nifK','Nitrogenase MoFe β',r'^Nitrogenase \(molybdenum-iron\) beta chain|^nitrogenase molybdenum-iron protein subunit beta'),
 ('nifE','FeMo-cofactor scaffold NifE',r'NifE$'),
 ('nifN','FeMo-cofactor scaffold NifN',r'NifN$'),
 ('nifB','FeMo-cofactor synthesis NifB',r'NifB$')])]
def load(fn):
    out=[]
    for l in gzip.open(fn,'rt'):
        c=l.rstrip('\n').split('\t')
        if len(c)>8 and c[2]=='gene':
            m=re.search(r'product=([^;]+)',c[8]); i=re.search(r'ID=([^;]+)',c[8])
            out.append((i.group(1),urllib.parse.unquote(m.group(1)).strip() if m else ''))
    return out
import gzip
ann={g:load(f'data/annotation/{g}_RASTtk.gff.gz') for g,_ in G}
M={}; hits={}
for grp,rows in ROWS:
    for gene,desc,pat in rows:
        r=re.compile(pat)
        for g,_ in G:
            h=[(i,p) for i,p in ann[g] if r.search(p)]
            M[(gene,g)]=len(h); hits[(gene,g)]=h

fam=list(csv.DictReader(open('results/pangenome/Pangenome_gene_families.tsv'),delimiter='\t'))
gmap={'Methanothermobacter_sp_KEPCO-2':'Methanothermobacter sp. KEPCO-2','Methanothermobacter_sp_KEPCO-1':'Methanothermobacter sp. KEPCO-1','Methanothermobacter_sp_THM-2':'Methanothermobacter sp. THM-2','Methanothermobacter_marburgensis_Marburg':'Methanothermobacter marburgensis Marburg','Methanothermobacter_marburgensis_Clermont':'Methanothermobacter marburgensis Clermont','Methanothermobacter_sp_CaT2':'Methanothermobacter sp. CaT2','Methanothermobacter_thermautotrophicus_DeltaH':'Methanothermobacter thermautotrophicus Delta H','Methanothermobacter_defluvii_DSM7466':'Methanothermobacter defluvii DSM 7466','Methanothermobacter_sp_THM-1':'Methanothermobacter sp. THM-1','Methanothermobacter_wolfeii_BSEL-1':'Methanothermobacter wolfeii BSEL-1','Methanothermobacter_wolfeii_SIV6':'Methanothermobacter wolfeii SIV6','Methanothermobacter_tenebrarum_RMAS':'Methanothermobacter tenebrarum RMAS'}
g2f={}
for r in fam:
    for g,c in gmap.items():
        for x in r[c].split(','):
            if x: g2f[(g,x)]=r['family_id']
fr={r['family_id']:r for r in fam}
votes=collections.defaultdict(collections.Counter)  # family -> gene votes
for (gene,g),h in hits.items():
    for i,p in h:
        f=g2f.get((g,i))
        if f: votes[f][gene]+=1
owner={f:c.most_common(1)[0][0] for f,c in votes.items()}
M2={}; detail={}
for grp,rows in ROWS:
    for gene,desc,pat in rows:
        fs=[f for f,o in owner.items() if o==gene]
        for g,_ in G:
            ids=[x for f in fs for x in fr[f][gmap[g]].split(',') if x]
            # genes hit by name but not in any family (should not happen) are added
            extra=[i for i,p in hits[(gene,g)] if (g,i) not in g2f]
            M2[(gene,g)]=len(ids)+len(extra); detail[(gene,g)]=ids+extra
        print(gene.ljust(6),fs[:4],' '.join(str(M2[(gene,g)]) for g,_ in G), '' if [M2[(gene,g)] for g,_ in G]==[M[(gene,g)] for g,_ in G] else '  <- differs from name count')

fid='cluster1645'
for g,c in gmap.items():
    ids=[x for x in fr[fid][c].split(',') if x]; M2[('nifE',g)]=len(ids); detail[('nifE',g)]=ids
for g in ['Methanothermobacter_wolfeii_SIV6']:
    for gene in ('mtrD','mtrE'): M2[(gene,g)]=1; detail[(gene,g)]=['NCBI PGAP only']
json.dump({'genomes':G,'rows':[(grp,[(a,b) for a,b,_ in rows if a!='nifN']) for grp,rows in ROWS],'M':{f'{a}|{b}':v for (a,b),v in M2.items()},'genes':{f'{a}|{b}':v for (a,b),v in detail.items()}},open('results/methanogenesis/gene_matrix_family.json','w'),ensure_ascii=False)
import re
clean=lambda t: re.sub(r'[$_{}^]','',t).replace('\\it','')
with open('results/methanogenesis/Methanogenesis_gene_copies_12_genomes.tsv','w') as o:
    o.write('group\tgene\tdescription\t'+'\t'.join(g for g,_ in G)+'\n')
    for grp,rows in ROWS:
        for gene,desc,pat in rows:
            if gene=='nifN': continue
            o.write(f'{clean(grp)}\t{gene}\t{clean(desc)}\t'+'\t'.join(str(M2[(gene,g)]) for g,_ in G)+'\n')
print('written results/methanogenesis/')
