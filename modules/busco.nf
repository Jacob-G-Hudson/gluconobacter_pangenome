/*
 * Run busco on genomes
 */

 process BUSCO {

    conda "bioconda::busco=6.1.0"

    input:
    tuple val(meta), path(sample_file)

    output:
    tuple val(meta), path("${meta.id}"), emit: busco

    script:
    def args = task.ext.args ?: ''
    """
    busco \
        -i ${sample_file} \
        -o ${meta.id} \
        -l acetobacteraceae_odb12.2 \
        -m genome \
        -c ${task.cpus} \
        --offline \
        $args
    """
}
