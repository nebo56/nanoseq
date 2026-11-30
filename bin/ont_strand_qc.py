#!/usr/bin/env python3
"""
Assign a transcript strand to every aligned ONT RNA read, split the BAM by
strand (for strand-specific bigWigs), collect read 3' ends (polyA site
candidates) and compute alignment / depth / strand QC against a GTF.

Strand assignment (genome strand of the RNA molecule):
  directRNA, or --stranded cDNA : alignment strand of the read
  unstranded cDNA               : minimap2 ts:A tag (splice motif) for spliced
                                  reads, otherwise a polyA/polyT run at the
                                  read end; reads with neither stay unassigned

3' ends are reported for reads with an assigned strand. With
--pas_require_polya (default for cDNA) only reads with a polyA tail at the
3' end (soft-clipped or terminal A-run) are used, i.e. full-length reads.

Outputs (prefix = --prefix):
  <prefix>.plus.bam / <prefix>.minus.bam   reads per assigned genome strand
  <prefix>.read_ends.tsv.gz                chrom, pos0, strand, count
  <prefix>.ont_qc.json                     per-sample QC metrics
"""
import argparse
import bisect
import gzip
import json
import re
import statistics
import sys
from collections import Counter, defaultdict

import pysam

POLYA = re.compile(r"A{10,}")
POLYT = re.compile(r"T{10,}")


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bam", required=True)
    p.add_argument("--gtf", required=True)
    p.add_argument("--prefix", required=True)
    p.add_argument("--protocol", required=True, choices=["directRNA", "cDNA"])
    p.add_argument("--stranded", action="store_true", help="cDNA library is stranded (reads in RNA orientation)")
    p.add_argument("--pas_require_polya", choices=["auto", "true", "false"], default="auto")
    p.add_argument("--polya_flank", type=int, default=20,
                   help="aligned bases next to the soft clip searched for a polyA/T run (A{10,})")
    p.add_argument("--min_mapq", type=int, default=10, help="MAPQ for a read to count as uniquely mapped")
    p.add_argument("--threads", type=int, default=1)
    return p.parse_args()


# ---------------------------------------------------------------- annotation
def gtf_attr(attrs, key):
    m = re.search(r'%s "([^"]*)"' % key, attrs)
    return m.group(1) if m else None


def merge(iv):
    iv.sort()
    out = []
    for s, e in iv:
        if out and s <= out[-1][1]:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return [o[0] for o in out], [o[1] for o in out]


def load_gtf(path):
    """Merged exon / gene / rRNA intervals per (chrom, strand)."""
    exons, genes, rrna = defaultdict(list), defaultdict(list), defaultdict(list)
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[6] not in "+-":
                continue
            key = (f[0], f[6])
            s, e = int(f[3]) - 1, int(f[4])
            if f[2] == "exon":
                exons[key].append([s, e])
            elif f[2] == "gene":
                genes[key].append([s, e])
                btype = gtf_attr(f[8], "gene_type") or gtf_attr(f[8], "gene_biotype") or ""
                if btype in ("rRNA", "Mt_rRNA", "rRNA_pseudogene"):
                    rrna[key].append([s, e])
    # GTFs without gene lines: use transcript span from exons per gene_id is
    # overkill here, fall back to exon hull per chromosome strand.
    if not genes:
        sys.stderr.write("WARNING: GTF has no 'gene' lines; intronic bases will be counted as intergenic\n")
    return ({k: merge(v) for k, v in exons.items()},
            {k: merge(v) for k, v in genes.items()},
            {k: merge(v) for k, v in rrna.items()})


def overlap(index, key, blocks):
    """Bases of blocks covered by merged intervals index[key]."""
    iv = index.get(key)
    if not iv:
        return 0
    starts, ends = iv
    tot = 0
    for bs, be in blocks:
        i = bisect.bisect_right(ends, bs)
        while i < len(starts) and starts[i] < be:
            tot += max(0, min(be, ends[i]) - max(bs, starts[i]))
            i += 1
    return tot


# ---------------------------------------------------------------- reads
def read_ends(read, flank):
    """Soft-clipped sequence plus `flank` aligned bases at the left and right end (reference orientation)."""
    seq = read.query_sequence or ""
    cig = read.cigartuples or []
    lc = cig[0][1] if cig and cig[0][0] == 4 else 0
    rc = cig[-1][1] if cig and cig[-1][0] == 4 else 0
    return seq[: lc + flank], seq[max(0, len(seq) - rc - flank):]


def assign_strand(read, protocol, stranded, flank):
    """Return (genome strand of the RNA, method, polyA tail at the RNA 3' end)."""
    left, right = read_ends(read, flank)
    a_right, t_left = POLYA.search(right) is not None, POLYT.search(left) is not None
    if protocol == "directRNA" or stranded:
        strand = "-" if read.is_reverse else "+"
        return strand, "orientation", a_right if strand == "+" else t_left
    ts = read.get_tag("ts") if read.has_tag("ts") else "?"
    if ts in ("+", "-"):
        # minimap2 ts:A is relative to the read; flip for reverse-strand alignments
        strand = "+" if (ts == "+") != read.is_reverse else "-"
        return strand, "splice_motif", a_right if strand == "+" else t_left
    # unspliced cDNA read: only an unambiguous tail on one side decides
    if a_right and not t_left:
        return "+", "polyA", True
    if t_left and not a_right:
        return "-", "polyA", True
    return ".", "none", False


def n50(lengths):
    if not lengths:
        return 0
    lengths = sorted(lengths, reverse=True)
    half, acc = sum(lengths) / 2, 0
    for L in lengths:
        acc += L
        if acc >= half:
            return L
    return lengths[-1]


def main():
    a = parse_args()
    require_polya = a.pas_require_polya == "true" or (a.pas_require_polya == "auto" and a.protocol == "cDNA")
    exons, genes, rrna = load_gtf(a.gtf)

    bam = pysam.AlignmentFile(a.bam, "rb", threads=a.threads)
    out = {s: pysam.AlignmentFile("%s.%s.bam" % (a.prefix, n), "wb", template=bam, threads=a.threads)
           for s, n in (("+", "plus"), ("-", "minus"))}

    c = Counter()
    method = Counter()
    read_len, aln_len = [], []
    ends = Counter()
    bases = Counter()
    for read in bam.fetch(until_eof=True):
        if read.is_secondary:
            c["secondary"] += 1
            continue
        if read.is_supplementary:
            c["supplementary"] += 1
            continue
        c["reads"] += 1
        if read.query_length:
            read_len.append(read.query_length)
        if read.is_unmapped:
            continue
        c["mapped"] += 1
        if read.mapping_quality >= a.min_mapq:
            c["unique"] += 1
        chrom = read.reference_name
        if chrom in ("chrM", "MT", "M"):
            c["chrM"] += 1
        blocks = read.get_blocks()
        alen = sum(e - s for s, e in blocks)
        aln_len.append(alen)
        if "N" in (read.cigarstring or ""):
            c["spliced"] += 1

        strand, how, polya = assign_strand(read, a.protocol, a.stranded, a.polya_flank)
        method[how] += 1
        if polya:
            c["polyA"] += 1

        # read distribution over aligned bases (strand-agnostic)
        ex = overlap(exons, (chrom, "+"), blocks) + overlap(exons, (chrom, "-"), blocks)
        gn = overlap(genes, (chrom, "+"), blocks) + overlap(genes, (chrom, "-"), blocks)
        ex, gn = min(ex, alen), min(max(gn, ex), alen)
        bases["aligned"] += alen
        bases["exonic"] += ex
        bases["intronic"] += gn - ex
        bases["intergenic"] += alen - gn
        if overlap(rrna, (chrom, "+"), blocks) or overlap(rrna, (chrom, "-"), blocks):
            c["rRNA"] += 1

        if strand == ".":
            continue
        c["strand_assigned"] += 1
        read.set_tag("XS", strand, value_type="A")
        out[strand].write(read)

        # strand concordance: reads overlapping exons of one strand only
        anti = "-" if strand == "+" else "+"
        s_ex, a_ex = overlap(exons, (chrom, strand), blocks), overlap(exons, (chrom, anti), blocks)
        if s_ex and not a_ex:
            c["sense_exonic"] += 1
            method["sense_" + how] += 1
        elif a_ex and not s_ex:
            c["antisense_exonic"] += 1
            method["antisense_" + how] += 1

        if require_polya and not polya:
            continue
        pos = read.reference_end - 1 if strand == "+" else read.reference_start
        ends[(chrom, pos, strand)] += 1
        c["read_ends"] += 1

    for f in out.values():
        f.close()
    for s in ("plus", "minus"):
        pysam.index("%s.%s.bam" % (a.prefix, s))

    with gzip.open("%s.read_ends.tsv.gz" % a.prefix, "wt") as fh:
        for (chrom, pos, strand), n in sorted(ends.items()):
            fh.write("%s\t%d\t%s\t%d\n" % (chrom, pos, strand, n))

    def pct(x, y):
        return round(100.0 * x / y, 2) if y else None

    one_strand = c["sense_exonic"] + c["antisense_exonic"]
    qc = {
        "sample": a.prefix,
        "protocol": a.protocol + ("_stranded" if a.stranded and a.protocol == "cDNA" else ""),
        "raw_reads": c["reads"],
        "mapped_reads": c["mapped"],
        "pct_mapped": pct(c["mapped"], c["reads"]),
        "uniquely_mapped_reads": c["unique"],
        "pct_uniquely_mapped": pct(c["unique"], c["reads"]),
        "pct_multimapped": pct(c["mapped"] - c["unique"], c["reads"]),
        "supplementary_alignments": c["supplementary"],
        "secondary_alignments": c["secondary"],
        "median_read_length": int(statistics.median(read_len)) if read_len else 0,
        "read_length_n50": n50(read_len),
        "median_aligned_length": int(statistics.median(aln_len)) if aln_len else 0,
        "aligned_bases": bases["aligned"],
        "pct_spliced": pct(c["spliced"], c["mapped"]),
        "pct_exonic_bases": pct(bases["exonic"], bases["aligned"]),
        "pct_intronic_bases": pct(bases["intronic"], bases["aligned"]),
        "pct_intergenic_bases": pct(bases["intergenic"], bases["aligned"]),
        "pct_rRNA": pct(c["rRNA"], c["mapped"]),
        "pct_chrM": pct(c["chrM"], c["mapped"]),
        "pct_polyA_tail": pct(c["polyA"], c["mapped"]),
        "pct_strand_assigned": pct(c["strand_assigned"], c["mapped"]),
        "strand_assignment": {k: method[k] for k in ("orientation", "splice_motif", "polyA", "none") if method[k]},
        "strand_specificity_by_method": {
            k: round(method["sense_" + k] / (method["sense_" + k] + method["antisense_" + k]), 4)
            for k in ("orientation", "splice_motif", "polyA")
            if method["sense_" + k] + method["antisense_" + k]},
        "strand_specificity": round(c["sense_exonic"] / one_strand, 4) if one_strand else None,
        "pas_requires_polyA": require_polya,
        "read_end_reads": c["read_ends"],
    }
    with open("%s.ont_qc.json" % a.prefix, "w") as fh:
        json.dump(qc, fh, indent=2)
    json.dump(qc, sys.stdout, indent=2)


if __name__ == "__main__":
    main()
