import mappy as mp, sys, gzip, json, multiprocessing as mpc
ref, reads, out = sys.argv[1], sys.argv[2], sys.argv[3]
REF = {n: len(s) for n, s, _ in mp.fastx_read(ref)}
def init():
    global A; A = mp.Aligner(ref, preset='map-pb')
def work(batch):
    res = []
    for name, seq in batch:
        best = None
        for h in A.map(seq):
            if h.is_primary: best = h; break
        if best is None: res.append((len(seq), None)); continue
        res.append((len(seq), (best.ctg, best.r_st, best.r_en, best.mapq, best.mlen, best.blen)))
    return res
def batches():
    b = []
    for name, seq, _ in mp.fastx_read(reads):
        b.append((name, seq))
        if len(b) == 200: yield b; b = []
    if b: yield b
if __name__ == '__main__':
    diff = {c: [0] * (L + 1) for c, L in REF.items()}
    nr = mapped = 0; bases = mbases = 0; mlen = blen = 0; q0 = 0
    with mpc.Pool(2, initializer=init) as pool:
        for res in pool.imap_unordered(work, batches()):
            for L, h in res:
                nr += 1; bases += L
                if h is None: continue
                c, s, e, q, ml, bl = h
                mapped += 1; mbases += L; mlen += ml; blen += bl
                if q == 0: q0 += 1
                diff[c][s] += 1; diff[c][e] -= 1
            if nr % 20000 < 200: print('reads', nr, flush=True)
    W = 1000; rows = []; allcov = []
    for c, L in REF.items():
        d = diff[c]; cur = 0; acc = 0; w0 = 0
        cov = [0]*L
        for i in range(L):
            cur += d[i]; cov[i] = cur
        for s in range(0, L, W):
            seg = cov[s:s+W]; rows.append((c, s, s + len(seg), sum(seg)/len(seg)))
        allcov.append(cov)
    flat = sorted(x for cov in allcov for x in cov); n = len(flat)
    mean = sum(flat)/n; med = flat[n//2]
    sd = (sum((x-mean)**2 for x in flat)/n) ** 0.5
    stats = dict(reads=nr, bases=bases, mapped_reads=mapped, pct_reads_mapped=100*mapped/nr, mapped_bases=mbases, pct_bases_mapped=100*mbases/bases,
                 identity_matches_over_block=100*mlen/max(blen,1), mapq0_reads=q0, genome_bp=n, mean_depth=mean, median_depth=med, sd_depth=sd,
                 min_depth=flat[0], max_depth=flat[-1], pct_ge10x=100*sum(1 for x in flat if x>=10)/n, pct_within_50pct_of_mean=100*sum(1 for x in flat if 0.5*mean<=x<=1.5*mean)/n,
                 per_contig={c: dict(length=L, mean=sum(cov)/L) for (c, L), cov in zip(REF.items(), allcov)})
    json.dump(stats, open(out + '_stats.json', 'w'), indent=1)
    with open(out + '_depth_1kb.tsv', 'w') as f:
        f.write('contig\tstart\tend\tmean_depth\n')
        for r in rows: f.write('%s\t%d\t%d\t%.2f\n' % r)
    print(json.dumps({k: v for k, v in stats.items() if k != 'per_contig'}, indent=0))
