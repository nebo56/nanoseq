process BEDTOOLS_GENOMECOV_STRAND {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::bedtools=2.29.2"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bedtools:2.29.2--hc088bd4_0' :
        'quay.io/biocontainers/bedtools:2.29.2--hc088bd4_0' }"

    input:
    tuple val(meta), path(sizes), path(bam), path(bai), val(scale)

    output:
    tuple val(meta), path(sizes), path("*.bedGraph"), emit: bedgraph
    path "versions.yml"                             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // meta.id carries the strand suffix (.plus / .minus); scale = 1e6 / mapped reads (CPM) or 1
    """
    bedtools genomecov -split -bg -scale $scale -ibam $bam \\
        | LC_ALL=C sort -k1,1 -k2,2n > ${meta.id}.bedGraph

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: \$(bedtools --version | sed -e "s/bedtools v//g")
    END_VERSIONS
    """
}
