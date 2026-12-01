/*
 * Run busco on genomes
 */

 process BUSCO {

    conda "bioconda::busco=6.1.0"

    input:
    tuple path(sample_file), val(sample_name)
    path busco_download_path

    output:
    tuple val(sample_name), path("${sample_name}")

    script:
    """
    busco \
        -i ${sample_file} \
        -o ${sample_name} \
        -l acetobacteraceae_odb12.2 \
        -m genome \
        -c ${task.cpus} \
        --offline \
        --download_path '${busco_download_path}' 
    """
}
