/*
* Run bakta to annotate a genome
*/
process BAKTA {

    conda 'bioconda::bakta=1.12.2'

    input:
    tuple val(meta), path(sample_file)

    // each file should be its own output
    output:
    tuple val(meta), path("${meta.id}/${meta.id}.faa"),  emit: faa
    tuple val(meta), path("${meta.id}/${meta.id}.gbff"), emit: gbff
    tuple val(meta), path("${meta.id}"),                          emit: bakta

    script:
    def args = task.ext.args ?: ''
    """
    bakta \
        --skip-plot  \
        --gram - \
        --locus-tag '${meta.id}' \
        --locus '${meta.id}' \
        --genus '${meta.genus}' \
        --species '${meta.species}' \
        --strain '${meta.strain}' \
        --prefix '${meta.id}' \
        --output '${meta.id}' \
        --threads ${task.cpus} \
        $args \
        '${sample_file}' 
    """
}
