/*
 * Run mafft on the outputs of orthofinder
 */
 process MAFFT {
    
    conda 'conda-forge::mafft=7.526'

    input:
    tuple val(meta), path(orthogroup_file)

    output:
    path "${meta.orthogroup_name}.aln"

    script:
    """
    mafft --auto \
          --thread ${task.cpus} \
          ${orthogroup_file} > ${meta.orthogroup_name}.aln
    """
 }