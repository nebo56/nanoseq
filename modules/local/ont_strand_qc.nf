process ONT_STRAND_QC {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::pysam=0.24.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pysam:0.24.1--py312hf5ad864_0' :
        'quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0' }"

    input:
    tuple val(meta), path(bam), path(bai), path(gtf)

    output:
    tuple val(meta), path("*.plus.bam"), path("*.plus.bam.bai")  , emit: plus_bam
    tuple val(meta), path("*.minus.bam"), path("*.minus.bam.bai"), emit: minus_bam
    tuple val(meta), path("*.read_ends.tsv.gz")                   , emit: read_ends
    tuple val(meta), path("*.ont_qc.json")                        , emit: qc_json
    path "versions.yml"                                           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def stranded = params.stranded ? '--stranded' : ''
    """
    ont_strand_qc.py \\
        --bam $bam \\
        --gtf $gtf \\
        --prefix ${meta.id} \\
        --protocol ${params.protocol} \\
        $stranded \\
        --pas_require_polya ${params.pas_require_polya} \\
        --threads $task.cpus > /dev/null

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pysam: \$(python -c "import pysam; print(pysam.__version__)")
    END_VERSIONS
    """
}
