/*
* Run antismash to predict BGC
*/

process ANTISMASH {

    conda 'bioconda::antismash=8.0.4'

    input:
    tuple val(meta), path(sample_file)
    path antismash_db

    output:
    tuple val(meta), path(sample_file), path("${meta.assembly_id}")

    script:
    """
    command -v hmmscan
    hmmscan -h | head -n 2

    antismash \
        --databases '${antismash_db}' \
        -t bacteria \
        --output-dir ${meta.assembly_id} \
        --genefinding-tool none \
        --cpus ${task.cpus} \
        '${meta.bakta_out_dir}/${meta.assembly_id}.gbff'
    """
}
