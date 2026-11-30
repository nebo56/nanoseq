# Running this fork on Flow (ONT long-read RNA, contract outputs)

This branch (`feat/flow-contract`, based on nf-core/nanoseq 3.1.0) adds what
the DeepMind specialised RNA-seq contract asks for on top of nanoseq:

| Contract item | Where it comes from |
| --- | --- |
| Sorted, indexed BAM | nanoseq minimap2 → `SAMTOOLS_SORT` / `SAMTOOLS_INDEX` (`*.sorted.bam`, `.bai`) |
| Strand-specific bigWig | **new** `ONT_STRAND_QC` → `BEDTOOLS_GENOMECOV_STRAND` → `UCSC_BEDGRAPHTOBIGWIG_STRAND` (`<sample>.plus.bigWig`, `<sample>.minus.bigWig`, CPM) |
| Isoform tables | nanoseq bambu (`counts_transcript.txt`, `counts_gene.txt`, `extended_annotations.gtf`) |
| polyA site table | **new** `ONT_PAS_CLUSTER` (`pas_clusters.bed`, `pas_counts.tsv`) |
| Alignment / depth / strand QC + `qc_pass` | **new** `ONT_QC_SUMMARY` (`qc/qc_summary.tsv`), plus NanoPlot, samtools stats, MultiQC |

## Flow-style input

Flow writes a samplesheet with `sample,fastq_1`. When the header has those
columns the pipeline takes the sample names as given and uses `--fasta` and
`--gtf` for every sample (the original nanoseq samplesheet still works).
`flow/schema.json` is the Flow pipeline schema.

One execution = one library protocol:

* `--protocol directRNA` for direct RNA,
* `--protocol cDNA` for direct cDNA and PCR-cDNA (add `--stranded` only for
  stranded kits that keep reads in RNA orientation).

Always set for public FASTQ (fixed in `flow/schema.json`):
`--skip_demultiplexing --skip_modification_analysis --skip_differential_analysis --skip_fusion_analysis`.

## How strand is assigned

| Library | Read strand |
| --- | --- |
| direct RNA, stranded cDNA | alignment orientation |
| unstranded cDNA, spliced read | minimap2 `ts:A` splice-motif tag (flipped for reverse alignments) |
| unstranded cDNA, unspliced read | polyA (A{10,}) at the right end or polyT at the left end of the read (soft clip + 20 nt), only if one side has it |
| otherwise | unassigned (left out of the stranded bigWigs; counted in `pct_strand_assigned`) |

On SG-NEx K562 chr22 slices, the strand specificity (strand-assigned
exonic reads on the annotated gene strand) was 0.998 for direct RNA, 0.974
for direct cDNA and 0.975 for PCR-cDNA.

## polyA sites

A read 3' end is the last aligned base on the RNA strand. For cDNA, only
reads with a polyA tail at that end are used by default (full-length reads);
for direct RNA all reads are used, because sequencing starts at the polyA tail.
Ends from all samples of the run are merged when they are within
`--pas_cluster_dist` (24 nt) and kept with `>= --pas_min_reads` (5) reads.
Each site gets a gene and region (terminal_exon, exon, intron, downstream
5 kb, intergenic) and an `internal_priming` flag (>= 12 A in the 20 nt
downstream, or an 8-A run).

## qc_pass

A sample passes if every threshold holds (all parameters, placeholders until
the contract's definition of pass is agreed):

| Parameter | Default |
| --- | --- |
| `--qc_min_mapped_reads` (MAPQ >= 10 primary) | 250,000 |
| `--qc_min_pct_mapped` | 60 |
| `--qc_min_strand_specificity` | 0.9 |
| `--qc_min_genes` (bambu, >= 1 read) | 5,000 |
| `--qc_min_pct_exonic` | 50 |
| `--qc_max_pct_rrna` | 20 |

`qc_notes` lists every failed check.

## Known limits

* One genome FASTA + GTF per run. The FASTA must be uncompressed (pysam
  reads it for the internal priming check).
* `pct_duplication` is NA (no UMIs in ONT bulk RNA).
* polyA tail **length** is not estimated. That needs signal data
  (pod5/fast5/blow5) and a tool such as dorado `--estimate-poly-a`, which is not part
  of this pipeline.
* Containers for the new steps: `quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0`
  (the tag follows the bioconda build string; check that it pulls on Flow).
* bambu 3.0.8 (nanoseq's pin) fails on a run with a single sample
  (`names(warnings) <- sampleNames` in `handleWarnings`). Run at least two
  samples per execution, or use `--quantification_method stringtie2`.

## Local test (2026-11-27)

SG-NEx K562, 15,000 chr22 reads per sample, chr22 FASTA + Ensembl 91 GTF,
Flow-style samplesheets, docker. Both runs completed and wrote BAM/BAI,
plus/minus bigWigs, bambu tables, polyA sites and `qc_summary.tsv`:

| Sample | Protocol | Strand specificity | polyA tail % | Reads in PAS | qc_pass |
| --- | --- | --- | --- | --- | --- |
| K562_directcDNA_rep1 | cDNA | 0.938 | 72.7 | 9,281 | true |
| K562_PCRcDNA_rep1 | cDNA | 0.953 | 80.5 | 10,285 | true |
| K562_directRNA_rep4 | directRNA | 0.998 | 3.7 | 13,046 | true |
| K562_directRNA_rep5 | directRNA | 0.997 | 4.3 | 13,250 | true |

(Read-count and gene thresholds were lowered for the slice test.) For direct
RNA, 86% of polyA sites fall in annotated terminal exons.
