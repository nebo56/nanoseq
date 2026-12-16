process ONT_QC_SUMMARY {
    label 'process_single'

    conda "conda-forge::python=3.8.3"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.8.3' :
        'quay.io/biocontainers/python:3.8.3' }"

    input:
    path qc_json
    path pas_summary
    path gene_counts

    output:
    path "qc_summary.tsv", emit: tsv
    path "versions.yml"  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def pas   = pas_summary.name != 'NO_FILE' ? "--pas_summary $pas_summary" : ''
    def genes = gene_counts.name != 'NO_FILE2' ? "--gene_counts $gene_counts" : ''
    """
    ont_qc_summary.py \\
        --qc_json $qc_json \\
        $pas \\
        $genes \\
        --min_mapped_reads ${params.qc_min_mapped_reads} \\
        --min_pct_mapped ${params.qc_min_pct_mapped} \\
        --min_strand_specificity ${params.qc_min_strand_specificity} \\
        --min_genes ${params.qc_min_genes} \\
        --min_pct_exonic ${params.qc_min_pct_exonic} \\
        --max_pct_rrna ${params.qc_max_pct_rrna}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """
}
