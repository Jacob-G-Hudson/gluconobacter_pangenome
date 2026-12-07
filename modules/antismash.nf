/*
* Run antismash to predict BGC
*/

process ANTISMASH {

    conda 'bioconda::antismash=8.0.4'

    input:
    tuple val(meta), path(sample_file)
    path antismash_db

    output:
    tuple val(meta), path("${meta.id}"),                emit: antismash
    tuple val(meta), path("${meta.id}/${meta.id}.gbk"), emit: antismash_gbk
    tuple val(meta), path("${meta.id}/*region*.gbk"),   emit: antismash_region_gbk

    script:
    """
    antismash \
        --databases '${antismash_db}' \
        -t bacteria \
        --output-dir ${meta.id} \
        --genefinding-tool none \
        --cpus ${task.cpus} \
        '${sample_file}'
    """
}
