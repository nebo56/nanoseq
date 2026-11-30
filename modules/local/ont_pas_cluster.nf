process ONT_PAS_CLUSTER {
    label 'process_medium'

    conda "bioconda::pysam=0.24.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pysam:0.24.1--py312hf5ad864_0' :
        'quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0' }"

    input:
    path read_ends
    tuple path(fasta), path(fai)
    path gtf

    output:
    path "pas_clusters.bed"        , emit: bed
    path "pas_counts.tsv"          , emit: counts
    path "pas_sample_summary.tsv"  , emit: summary
    path "versions.yml"            , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    ont_pas_cluster.py \\
        --ends $read_ends \\
        --fasta $fasta \\
        --gtf $gtf \\
        --cluster_dist ${params.pas_cluster_dist} \\
        --min_reads ${params.pas_min_reads}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pysam: \$(python -c "import pysam; print(pysam.__version__)")
    END_VERSIONS
    """
}
