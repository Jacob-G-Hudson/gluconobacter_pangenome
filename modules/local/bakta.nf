/*
* Run bakta to annotate a genome
*/
process BAKTA {

    label 'process_low'

    conda 'bioconda::bakta=1.12.2'

    input:
    tuple val(meta), path(sample_file)

    // each file should be its own output
    output:
    tuple val(meta), path("${prefix}/${prefix}.faa"),  emit: faa
    tuple val(meta), path("${prefix}/${prefix}.gbff"), emit: gbff
    tuple val(meta), path("${prefix}"),                emit: bakta
    tuple val("${task.process}"), val('bakta'), eval("bakta --version | sed 's/bakta //'"), topic: versions, emit: versions_bakta


    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"

    """
    bakta \
        --skip-plot  \
        --gram - \
        --locus-tag '${prefix}' \
        --locus '${prefix}' \
        --genus '${meta.genus}' \
        --species '${meta.species}' \
        --strain '${meta.strain}' \
        --prefix '${prefix}' \
        --output '${prefix}' \
        --threads ${task.cpus} \
        $args \
        '${sample_file}' 
    """
}
