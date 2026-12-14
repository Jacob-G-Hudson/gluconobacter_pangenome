/*
 * Run skANI on genomes
 */
process SKANI{

    label 'process_max'

    conda "bioconda::skani=0.4.0"

    input:
    tuple val(meta), path(all_files)

    output:
    tuple val(meta), path("${prefix}.tsv"), emit: skani
    tuple val("${task.process}"), val('skani'), eval("skani --version | sed 's/skani //'"), topic: versions, emit: versions_skani

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}_skani_ani_af_table"
    """
    skani triangle \
        ${all_files} \
        -t ${task.cpus} \
        -o '${prefix}.tsv' \
        --medium \
        -E \
        --min-af 0 \
    """
    
}