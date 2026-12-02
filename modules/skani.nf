/*
 * Run skANI on genomes
 */
process SKANI{

    conda "bioconda::skani=0.4.0"

    input:
    path all_files
    val output_file

    output:
    path output_file

    script:
    """
    skani triangle \
        ./*fna \
        -t ${task.cpus} \
        -o ${output_file} \
        --medium \
        --full-matrix 
    """
    
}