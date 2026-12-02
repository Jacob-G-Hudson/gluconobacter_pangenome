/*
 * Run iqtree on the outputs of trimal
 */
 process IQTREE {
    
    conda 'bioconda::iqtree=3.1.4'

    input:
    path 'alignments/*'

    output:
    path "core_genome_tree.treefile"

    script:
    """
    # remove any locus ID's from the sequence headers in the alignments
    sed -i -E '/^>/s/_[0-9]+([[:space:]].*)?\$//' alignments/*.aln

    iqtree -s alignments/ \
           --threads-max ${task.cpus} \
           -T AUTO \
           -bb 1000 \
           -alrt 1000 \
           --prefix "core_genome_tree"
    """
 }