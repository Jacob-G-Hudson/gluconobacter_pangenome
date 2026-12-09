
/*
 * Run orthofinder on the outputs of bakta
 */

process ORTHOFINDER {

    label 'process_max'
    
    // NB brotli-python needs to be included seperately for some reason
    conda 'bioconda::orthofinder=3.2 conda-forge::brotli-python'

    input:
    tuple val(meta), path(faa_files)

    output:
    tuple val(meta), path("./orthofinder_results"),                                          emit: orthofinder
    tuple val(meta), path("./orthofinder_results/Results_/Single_Copy_Ortholog_Sequences/"), emit: SCO


    script:
    """
    orthofinder \
        -f . \
        -o ./orthofinder_results \
        -n "" \
        -t ${task.cpus} \
        -a ${task.cpus}
    """

}
