/*
 * Run busco on genomes
 */

 process BUSCO {

    label 'process_low'

    conda "bioconda::busco=6.1.0"

    input:
    tuple val(meta), path(sample_file)

    output:
    tuple val(meta), path("${prefix}"), emit: busco_dir
    tuple val(meta), path("${prefix}/short_summary*.json"), emit: busco_report
    tuple val("${task.process}"), val('busco'), eval("busco --version | sed 's/busco //'"), topic: versions, emit: versions_busco


    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"

    """
    busco \
        -i ${sample_file} \
        -o ${prefix} \
        -l acetobacteraceae_odb12.2 \
        -m genome \
        -c ${task.cpus} \
        --offline \
        $args
    """
}
