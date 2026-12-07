/*
 * Run skANI on genomes
 */
process SKANI{

    conda "bioconda::skani=0.4.0"

    input:
    tuple val(meta), path(all_files)
    val output_file

    output:
    tuple val(meta), path(output_file), emit: skani

    script:
    """
    skani triangle \
        ./*fna \
        -t ${task.cpus} \
        -o ${output_file} \
        --medium \
        -E \
        --min-af 0 \
    """
    
}