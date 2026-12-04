/*
* Run bakta to annotate a genome
*/
process BAKTA {

    conda 'bioconda::bakta=1.12.2'

    input:
    tuple val(meta), path(sample_file)
    path bakta_db
    
    output:
    tuple val(meta), path(sample_file), path("${meta.assembly_id}")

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
