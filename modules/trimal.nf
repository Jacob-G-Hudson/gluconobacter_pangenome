/*
 * Run trimal on the outputs of mafft
 */
 process TRIMAL {
    
    conda 'bioconda::trimal=1.5.1'

    input:
    tuple val(meta), path(alignment_file)

    output:
    path "${meta.alignment_name}_trimmed.aln"

    script:
    """
    trimal -in ${alignment_file} \
           -out ${meta.alignment_name}_trimmed.aln \
           -automated1
    """
 }