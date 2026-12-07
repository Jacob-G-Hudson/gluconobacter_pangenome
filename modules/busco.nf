/*
 * Run busco on genomes
 */

 process BUSCO {

    conda "bioconda::busco=6.1.0"

    input:
    tuple val(meta), path(sample_file)
    path busco_download_path

    output:
    tuple val(meta), path("${meta.assembly_id}"), emit: busco

    script:
    """
    busco \
        -i ${sample_file} \
        -o ${meta.assembly_id} \
        -l acetobacteraceae_odb12.2 \
        -m genome \
        -c ${task.cpus} \
        --offline \
        --download_path '${busco_download_path}' 
    """
}
