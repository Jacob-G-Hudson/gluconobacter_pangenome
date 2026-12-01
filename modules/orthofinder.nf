
/*
 * Run orthofinder on the outputs of bakta
 */

process ORTHOFINDER {
    
    // NB brotli-python needs to be included seperately for some reason
    conda 'bioconda::orthofinder=3.2 conda-forge::brotli-python'

    input:
    path bakta_results_ch

    output:
    path './orthofinder_results/'

    script:
    """
    orthofinder \
        -f . \
        -o ./orthofinder_results/ \
        -t ${task.cpus} \
        -a ${task.cpus}
    """

}
