/*
* Run bakta to annotate a genome
*/
process BAKTA {

    conda 'bioconda::bakta=1.12.2'

    input:
    tuple path(sample_file), val(sample_name)
    path bakta_db
    
    output:
    tuple val(sample_name), path("${sample_name}")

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
        --locus-tag ${sample_name} \
        --prefix ${sample_name} \
        --output ${sample_name} \
        --threads ${task.cpus} \
        '${sample_file}'
    """
}
