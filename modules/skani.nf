/*
 * Run skANI on genomes
 */
process SKANI{

    conda "bioconda::skani=0.4.0"

    input:
    tuple val(meta), path(all_files)

    output:
    tuple val(meta), path('skani_ani_af_table.tsv'), emit: skani

    script:
    def args = task.ext.args ?: ''
    """
    skani triangle \
        ./*fna \
        -t ${task.cpus} \
        -o 'skani_ani_af_table.tsv' \
        --medium \
        -E \
        --min-af 0 \
    """
    
}