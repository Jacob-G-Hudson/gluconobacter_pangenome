/*
* Run bakta to annotate a genome
*/
process BAKTA {

    conda 'bioconda::bakta=1.12.2'

    input:
    tuple val(meta), path(sample_file)
    path bakta_db

    // each file should be its own output
    output:
    tuple val(meta), path("${meta.assembly_id}/${meta.assembly_id}.faa"),  emit: faa
    tuple val(meta), path("${meta.assembly_id}/${meta.assembly_id}.gbff"), emit: gbff
    tuple val(meta), path("${meta.assembly_id}"),                          emit: bakta

    script:
    """
    bakta \
        --db '${bakta_db}' \
        --skip-plot  \
        --gram - \
        --locus-tag ${meta.assembly_id} \
        --prefix ${meta.assembly_id} \
        --output ${meta.assembly_id} \
        --threads ${task.cpus} \
        '${sample_file}'
    """
}
