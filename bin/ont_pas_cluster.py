#!/usr/bin/env python3
"""
Cluster read 3' ends from all samples into polyA sites (PAS), flag likely
internal priming, annotate against a GTF and write a PAS x sample count table.

Input: <sample>.read_ends.tsv.gz files from ont_strand_qc.py
       (chrom, pos0, strand, count).

Outputs:
  pas_clusters.bed     BED6+: chrom, start, end, pas_id, total_reads, strand,
                       mode_pos, gene_id, gene_name, region, internal_priming,
                       downstream_A, n_samples
  pas_counts.tsv       pas_id, gene_id, gene_name, region, internal_priming, <sample...>
  pas_sample_summary.tsv  sample, read_end_reads, reads_in_pas, reads_in_pas_filtered, pas_detected
"""
import argparse
import bisect
import gzip
import os
import re
from collections import defaultdict

import pysam


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--ends", nargs="+", required=True)
    p.add_argument("--fasta", required=True, help="indexed genome FASTA (for internal priming check)")
    p.add_argument("--gtf", required=True)
    p.add_argument("--cluster_dist", type=int, default=24, help="max gap (nt) between 3' ends in one cluster")
    p.add_argument("--min_reads", type=int, default=5, help="min reads per cluster summed over samples")
    p.add_argument("--downstream_window", type=int, default=20, help="nt downstream of the PAS checked for A-richness")
    p.add_argument("--max_downstream_A", type=int, default=12, help="flag internal priming if >= this many A in the window")
    p.add_argument("--gene_extension", type=int, default=5000, help="nt downstream of a gene end still assigned to it")
    return p.parse_args()


def sample_name(path):
    b = os.path.basename(path)
    return re.sub(r"\.read_ends\.tsv(\.gz)?$", "", b)


def load_gtf(path):
    """Per (chrom, strand): gene spans and exon / last-exon intervals with gene ids."""
    genes = {}
    tx_exons = defaultdict(list)
    opener = gzip.open if path.endswith(".gz") else open
    attr = lambda a, k: (re.search(r'%s "([^"]*)"' % k, a) or [None, None])[1]
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[6] not in "+-":
                continue
            gid = attr(f[8], "gene_id")
            if f[2] == "gene":
                genes[gid] = (f[0], int(f[3]) - 1, int(f[4]), f[6], attr(f[8], "gene_name") or gid)
            elif f[2] == "exon":
                tx_exons[(gid, attr(f[8], "transcript_id"))].append((f[0], int(f[3]) - 1, int(f[4]), f[6]))
                if gid not in genes:
                    genes[gid] = None
    # genes missing 'gene' lines: build span from exons
    span = {}
    for (gid, _), ex in tx_exons.items():
        c, s, e, st = ex[0][0], min(x[1] for x in ex), max(x[2] for x in ex), ex[0][3]
        o = span.get(gid)
        span[gid] = (c, min(s, o[1]) if o else s, max(e, o[2]) if o else e, st)
    for gid, v in list(genes.items()):
        if v is None and gid in span:
            c, s, e, st = span[gid]
            genes[gid] = (c, s, e, st, gid)
    feats = defaultdict(list)  # (chrom, strand) -> [(start, end, priority, gene_id)]
    for (gid, _), ex in tx_exons.items():
        st = ex[0][3]
        ex.sort(key=lambda x: x[1])
        last = ex[-1] if st == "+" else ex[0]
        for x in ex:
            pr = 0 if x is last else 1
            feats[(x[0], st)].append((x[1], x[2], pr, gid))
    for gid, v in genes.items():
        if not v:
            continue
        c, s, e, st, _ = v
        feats[(c, st)].append((s, e, 2, gid))
        ds = (e, e + EXT) if st == "+" else (max(0, s - EXT), s)
        feats[(c, st)].append((ds[0], ds[1], 3, gid))
    index = {}
    for k, v in feats.items():
        v.sort()
        maxlen = max(e - s for s, e, _, _ in v)
        index[k] = ([x[0] for x in v], v, maxlen)
    return genes, index


REGIONS = ["terminal_exon", "exon", "intron", "downstream"]


def annotate(index, genes, chrom, strand, pos):
    k = index.get((chrom, strand))
    if not k:
        return ".", ".", "intergenic"
    starts, v, maxlen = k
    lo = bisect.bisect_left(starts, pos - maxlen)
    hi = bisect.bisect_right(starts, pos)
    best = None
    for s, e, pr, gid in v[lo:hi]:
        if s <= pos < e and (best is None or pr < best[0]):
            best = (pr, gid)
    if not best:
        return ".", ".", "intergenic"
    gid = best[1]
    name = genes[gid][4] if genes.get(gid) else gid
    return gid, name, REGIONS[best[0]]


def main():
    global EXT
    a = parse_args()
    EXT = a.gene_extension
    samples = [sample_name(p) for p in a.ends]
    pos = defaultdict(lambda: defaultdict(lambda: [0] * len(samples)))  # (chrom,strand) -> pos -> counts
    totals = [0] * len(samples)
    for i, p in enumerate(a.ends):
        with gzip.open(p, "rt") as fh:
            for line in fh:
                c, x, st, n = line.rstrip("\n").split("\t")
                pos[(c, st)][int(x)][i] += int(n)
                totals[i] += int(n)

    fa = pysam.FastaFile(a.fasta)
    refs = set(fa.references)
    genes, index = load_gtf(a.gtf)

    clusters = []
    for (chrom, st), d in sorted(pos.items()):
        xs = sorted(d)
        cur = None
        for x in xs:
            if cur and x - cur["end"] <= a.cluster_dist:
                cur["end"] = x
                cur["pos"].append(x)
            else:
                if cur:
                    clusters.append(cur)
                cur = {"chrom": chrom, "strand": st, "start": x, "end": x, "pos": [x]}
        if cur:
            clusters.append(cur)

    in_pas = [0] * len(samples)
    in_pas_f = [0] * len(samples)
    detected = [0] * len(samples)
    n = 0
    with open("pas_clusters.bed", "w") as bed, open("pas_counts.tsv", "w") as tab:
        tab.write("\t".join(["pas_id", "chrom", "position", "strand", "gene_id", "gene_name", "region", "internal_priming"] + samples) + "\n")
        for cl in clusters:
            d = pos[(cl["chrom"], cl["strand"])]
            counts = [sum(d[x][i] for x in cl["pos"]) for i in range(len(samples))]
            tot = sum(counts)
            if tot < a.min_reads:
                continue
            mode = max(cl["pos"], key=lambda x: sum(d[x]))
            if cl["chrom"] in refs:
                L = fa.get_reference_length(cl["chrom"])
                if cl["strand"] == "+":
                    seq = fa.fetch(cl["chrom"], mode + 1, min(L, mode + 1 + a.downstream_window)).upper()
                else:
                    seq = fa.fetch(cl["chrom"], max(0, mode - a.downstream_window), mode).upper()
                    seq = seq[::-1].translate(str.maketrans("ACGT", "TGCA"))
                nA = seq.count("A")
                ip = nA >= a.max_downstream_A or "AAAAAAAA" in seq
            else:
                nA, ip = -1, False
            gid, gname, region = annotate(index, genes, cl["chrom"], cl["strand"], mode)
            n += 1
            pid = "PAS%07d" % n
            bed.write("\t".join(map(str, [cl["chrom"], cl["start"], cl["end"] + 1, pid, tot, cl["strand"], mode,
                                          gid, gname, region, ip, nA, sum(1 for c in counts if c)])) + "\n")
            tab.write("\t".join(map(str, [pid, cl["chrom"], mode, cl["strand"], gid, gname, region, ip] + counts)) + "\n")
            for i, c in enumerate(counts):
                in_pas[i] += c
                if not ip:
                    in_pas_f[i] += c
                    detected[i] += 1 if c else 0
    with open("pas_sample_summary.tsv", "w") as fh:
        fh.write("sample\tread_end_reads\treads_in_pas\treads_in_pas_filtered\tpas_detected\n")
        for i, s in enumerate(samples):
            fh.write("%s\t%d\t%d\t%d\t%d\n" % (s, totals[i], in_pas[i], in_pas_f[i], detected[i]))
    print("%d PAS clusters written" % n)


if __name__ == "__main__":
    main()
