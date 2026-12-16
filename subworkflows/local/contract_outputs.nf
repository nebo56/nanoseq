/*
 * Contract outputs for ONT RNA: per-read strand assignment, strand-specific
 * bigWigs, polyA site (PAS) table and per-sample QC with qc_pass.
 */

include { ONT_STRAND_QC                                         } from '../../modules/local/ont_strand_qc'
include { BEDTOOLS_GENOMECOV_STRAND                             } from '../../modules/local/bedtools_genomecov_strand'
include { UCSC_BEDGRAPHTOBIGWIG as UCSC_BEDGRAPHTOBIGWIG_STRAND } from '../../modules/local/ucsc_bedgraphtobigwig'
include { ONT_PAS_CLUSTER                                       } from '../../modules/local/ont_pas_cluster'
include { ONT_QC_SUMMARY                                        } from '../../modules/local/ont_qc_summary'

workflow CONTRACT_OUTPUTS {
    take:
    ch_sortbam     // channel: [ val(meta), path(sizes), val(is_transcripts), path(bam), path(bai) ]
    ch_gtf         // value channel: path(gtf)
    ch_fasta_fai   // value channel: [ path(fasta), path(fai) ]
    ch_gene_counts // channel: path(counts_gene.txt), may be empty

    main:
    ch_versions = Channel.empty()

    /*
     * Assign a transcript strand to each read, split BAM by strand, collect 3' ends, QC
     */
    ONT_STRAND_QC (
        ch_sortbam
            .filter { !it[2].toString().toBoolean() } // genome alignments only (is_transcripts may arrive as a string)
            .map { meta, sizes, is_tx, bam, bai -> [ meta, bam, bai ] }
            .combine(ch_gtf)
    )
    ch_versions = ch_versions.mix(ONT_STRAND_QC.out.versions.first())

    /*
     * Strand-specific bigWigs (CPM of uniquely mapped reads unless --bigwig_raw)
     */
    ch_sizes = ch_sortbam.map { meta, sizes, is_tx, bam, bai -> [ meta, sizes ] }
    ch_scale = ONT_STRAND_QC.out.qc_json
        .map { meta, json ->
            def qc = new groovy.json.JsonSlurper().parse(json)
            def n  = qc.uniquely_mapped_reads ?: 0
            [ meta, (params.bigwig_raw || n == 0) ? 1 : 1000000.0 / n ]
        }
    ch_strand_bams = ONT_STRAND_QC.out.plus_bam
        .map { meta, bam, bai -> [ meta, 'plus', bam, bai ] }
        .mix( ONT_STRAND_QC.out.minus_bam.map { meta, bam, bai -> [ meta, 'minus', bam, bai ] } )
        .combine( ch_sizes, by: 0 )
        .combine( ch_scale, by: 0 )
        .map { meta, strand, bam, bai, sizes, scale ->
            [ meta + [ id: "${meta.id}.${strand}", sample: meta.id, strand: strand ], sizes, bam, bai, scale ]
        }
    BEDTOOLS_GENOMECOV_STRAND ( ch_strand_bams )
    UCSC_BEDGRAPHTOBIGWIG_STRAND ( BEDTOOLS_GENOMECOV_STRAND.out.bedgraph )
    ch_versions = ch_versions.mix(BEDTOOLS_GENOMECOV_STRAND.out.versions.first())
    ch_versions = ch_versions.mix(UCSC_BEDGRAPHTOBIGWIG_STRAND.out.versions.first())

    /*
     * polyA site clusters across all samples of this run
     */
    ONT_PAS_CLUSTER (
        ONT_STRAND_QC.out.read_ends.map { it[1] }.collect(),
        ch_fasta_fai,
        ch_gtf
    )
    ch_versions = ch_versions.mix(ONT_PAS_CLUSTER.out.versions)

    /*
     * One QC table with qc_pass for all samples
     */
    ONT_QC_SUMMARY (
        ONT_STRAND_QC.out.qc_json.map { it[1] }.collect(),
        ONT_PAS_CLUSTER.out.summary,
        ch_gene_counts.ifEmpty( file("$projectDir/assets/NO_FILE2") )
    )
    ch_versions = ch_versions.mix(ONT_QC_SUMMARY.out.versions)

    emit:
    bigwig     = UCSC_BEDGRAPHTOBIGWIG_STRAND.out.bigwig
    pas_bed    = ONT_PAS_CLUSTER.out.bed
    pas_counts = ONT_PAS_CLUSTER.out.counts
    qc_summary = ONT_QC_SUMMARY.out.tsv
    qc_json    = ONT_STRAND_QC.out.qc_json
    versions   = ch_versions
}
