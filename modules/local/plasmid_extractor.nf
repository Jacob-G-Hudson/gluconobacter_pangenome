/*
 * Find all contigs with a fasta header containing both "plasmid" and "complete", then extract those contigs
 * to a new fasta file for mobsuite cluster. 
 */

 process PLASMID_EXTRACTOR {

    label 'process_low'

    conda 'bioconda::seqkit=2.14.0'

    input:
    tuple val(meta), path(sample_file)

    output:
    tuple val(meta), path("${prefix}_plasmids.fna"), emit: plasmid_fna

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"

    """
    seqkit grep \
        -r \
        -n \
        -p "plasmid.*complete" \
        -p "complete.*plasmid" \
        -p "circular" \
        '${sample_file}' > '${prefix}_plasmids.fna'

    sed -i 's/ .*//' '${prefix}_plasmids.fna'
    """
}