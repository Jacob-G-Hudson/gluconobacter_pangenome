/*
* Run antismash to predict BGC
*/

process ANTISMASH {

    label 'process_low'

    conda 'bioconda::antismash=8.0.4'

    input:
    tuple val(meta), path(sample_file)

    output:
    tuple val(meta), path("${prefix}"),                emit: antismash
    tuple val(meta), path("${prefix}/${prefix}.gbk"), emit: antismash_gbk
    tuple val(meta), path("${prefix}/*region*.gbk"),   emit: antismash_region_gbk
    tuple val("${task.process}"), val('antismash'), eval("antismash --version | sed 's/antiSMASH //'"), topic: versions, emit: versions_antismash


    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    antismash \
        $args \
        -t bacteria \
        --output-dir ${prefix} \
        --genefinding-tool none \
        --cpus ${task.cpus} \
        '${sample_file}'
    """
}
