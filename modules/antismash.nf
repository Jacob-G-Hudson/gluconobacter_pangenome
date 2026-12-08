/*
* Run antismash to predict BGC
*/

process ANTISMASH {

    conda 'bioconda::antismash=8.0.4'

    input:
    tuple val(meta), path(sample_file)

    output:
    tuple val(meta), path("${meta.id}"),                emit: antismash
    tuple val(meta), path("${meta.id}/${meta.id}.gbk"), emit: antismash_gbk
    tuple val(meta), path("${meta.id}/*region*.gbk"),   emit: antismash_region_gbk

    script:
    def args = task.ext.args ?: ''
    """
    antismash \
        $args \
        -t bacteria \
        --output-dir ${meta.id} \
        --genefinding-tool none \
        --cpus ${task.cpus} \
        '${sample_file}'
    """
}
