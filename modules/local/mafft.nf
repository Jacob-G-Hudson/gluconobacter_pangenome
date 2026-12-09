/*
 * Run mafft on the outputs of orthofinder
 */
 process MAFFT {

    label 'process_low'
    
    conda 'conda-forge::mafft=7.526'

    input:
    tuple val(meta), path(orthogroup_file)

    output:
    tuple val(meta), path("${meta.orthogroup_name}.aln"), emit: mafft

    script:
    """
    mafft --auto \
          --thread ${task.cpus} \
          ${orthogroup_file} > ${meta.orthogroup_name}.aln
    """
 }