/*
 * Run trimal on the outputs of mafft
 */
 process TRIMAL {
    
    label 'process_low'
    
    conda 'bioconda::trimal=1.5.1'

    input:
    tuple val(meta), path(alignment_file)

    output:
    tuple val(meta), path("${meta.orthogroup_name}_trimmed.aln"), emit: trimal

    script:
    """
    trimal -in ${alignment_file} \
           -out ${meta.orthogroup_name}_trimmed.aln \
           -automated1
    """
 }