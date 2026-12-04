#!/usr/bin/env python3
"""
Merge per-sample ONT QC (ont_strand_qc.py JSON), polyA site summary and gene
counts into one qc_summary.tsv with a qc_pass flag and the reasons for a fail.

A sample passes only if every threshold holds. Thresholds are placeholders
until the Flow / DeepMind definition of 'pass' is fixed; all are parameters.
"""
import argparse
import csv
import json
import os
import re
import sys


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--qc_json", nargs="+", required=True)
    p.add_argument("--pas_summary", default=None)
    p.add_argument("--gene_counts", default=None, help="bambu counts_gene.txt (genes x samples)")
    p.add_argument("--gene_min_reads", type=float, default=1)
    p.add_argument("--min_mapped_reads", type=float, default=250000)
    p.add_argument("--min_pct_mapped", type=float, default=60)
    p.add_argument("--min_strand_specificity", type=float, default=0.9)
    p.add_argument("--min_genes", type=int, default=5000)
    p.add_argument("--min_pct_exonic", type=float, default=50)
    p.add_argument("--max_pct_rrna", type=float, default=20)
    p.add_argument("--out", default="qc_summary.tsv")
    return p.parse_args()


def genes_detected(path, min_reads):
    if not path or not os.path.exists(path):
        return {}
    with open(path) as fh:
        rd = csv.reader(fh, delimiter="\t")
        header = next(rd)
        cols = header[1:]
        # bambu may add a GENEID / TXNAME column; keep only numeric sample columns
        det = [0] * len(cols)
        numeric = [True] * len(cols)
        for row in rd:
            for i, v in enumerate(row[1:]):
                try:
                    if float(v) >= min_reads:
                        det[i] += 1
                except ValueError:
                    numeric[i] = False
    names = [re.sub(r"(\.sorted)?(\.bam)?$", "", c) for c in cols]
    return {n: d for n, d, ok in zip(names, det, numeric) if ok}


def main():
    a = parse_args()
    pas = {}
    if a.pas_summary and os.path.exists(a.pas_summary):
        with open(a.pas_summary) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                pas[r["sample"]] = r
    genes = genes_detected(a.gene_counts, a.gene_min_reads)

    rows = []
    for p in sorted(a.qc_json):
        q = json.load(open(p))
        s = q["sample"]
        g = genes.get(s)
        if g is None:  # bambu column names can carry suffixes
            g = next((v for k, v in genes.items() if k.startswith(s) or s.startswith(k)), None)
        notes = []

        def check(ok, msg):
            if not ok:
                notes.append(msg)

        def ge(x, t):
            return x is not None and x >= t

        check(ge(q["uniquely_mapped_reads"], a.min_mapped_reads),
              "uniquely mapped reads %s < %d" % (q["uniquely_mapped_reads"], a.min_mapped_reads))
        check(ge(q["pct_mapped"], a.min_pct_mapped), "mapped %s%% < %s%%" % (q["pct_mapped"], a.min_pct_mapped))
        check(ge(q["strand_specificity"], a.min_strand_specificity),
              "strand specificity %s < %s" % (q["strand_specificity"], a.min_strand_specificity))
        check(ge(q["pct_exonic_bases"], a.min_pct_exonic),
              "exonic bases %s%% < %s%%" % (q["pct_exonic_bases"], a.min_pct_exonic))
        check(q["pct_rRNA"] is not None and q["pct_rRNA"] <= a.max_pct_rrna,
              "rRNA %s%% > %s%%" % (q["pct_rRNA"], a.max_pct_rrna))
        if genes:
            check(g is not None and g >= a.min_genes, "genes detected %s < %d" % (g, a.min_genes))
        pr = pas.get(s, {})
        row = {
            "sample": s,
            "protocol": q["protocol"],
            "raw_reads": q["raw_reads"],
            "mapped_reads": q["mapped_reads"],
            "pct_mapped": q["pct_mapped"],
            "uniquely_mapped_reads": q["uniquely_mapped_reads"],
            "pct_uniquely_mapped": q["pct_uniquely_mapped"],
            "pct_multimapped": q["pct_multimapped"],
            "median_read_length": q["median_read_length"],
            "read_length_n50": q["read_length_n50"],
            "median_aligned_length": q["median_aligned_length"],
            "aligned_bases": q["aligned_bases"],
            "pct_spliced": q["pct_spliced"],
            "pct_exonic_bases": q["pct_exonic_bases"],
            "pct_intronic_bases": q["pct_intronic_bases"],
            "pct_intergenic_bases": q["pct_intergenic_bases"],
            "pct_rRNA": q["pct_rRNA"],
            "pct_chrM": q["pct_chrM"],
            "pct_duplication": "NA",
            "genes_detected": g if g is not None else "NA",
            "pct_strand_assigned": q["pct_strand_assigned"],
            "strand_specificity": q["strand_specificity"],
            "inferred_strandedness": "forward" if q["protocol"] != "cDNA" else "unstranded (strand from splice motif / polyA)",
            "pct_polyA_tail": q["pct_polyA_tail"],
            "read_end_reads": q["read_end_reads"],
            "reads_in_pas": pr.get("reads_in_pas_filtered", "NA"),
            "pas_detected": pr.get("pas_detected", "NA"),
            "qc_pass": "true" if not notes else "false",
            "qc_notes": "; ".join(notes),
        }
        rows.append(row)

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    npass = sum(r["qc_pass"] == "true" for r in rows)
    sys.stderr.write("%d of %d samples pass QC (%.1f%%)\n" % (npass, len(rows), 100.0 * npass / len(rows)))


if __name__ == "__main__":
    main()
