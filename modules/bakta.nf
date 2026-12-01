/*
* Run bakta to annotate a genome
*/
process BAKTA {

    conda 'bioconda::bakta=1.12.2'

    input:
    tuple val(meta), path(sample_file)
    path bakta_db
    
    output:
    tuple val(meta.assembly_id), path("${meta.assembly_id}")

    script:
    // skipped loads of options to speed up run time for troubelshooting
    """
    bakta \
        --db '${bakta_db}' \
        --skip-trna \
        --skip-tmrna \
        --skip-rrna \
        --skip-ncrna \
        --skip-ncrna-region \
        --skip-crispr \
        --skip-pseudo \
        --skip-sorf \
        --skip-gap \
        --skip-ori \
        --skip-filter \
        --skip-plot  \
        --gram - \
        --locus-tag ${meta.assembly_id} \
        --prefix ${meta.assembly_id} \
        --output ${meta.assembly_id} \
        --threads ${task.cpus} \
        '${sample_file}'
    """
}
