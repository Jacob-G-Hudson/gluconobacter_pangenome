/*
 * Run iqtree on the outputs of trimal
 */
 process IQTREE {
    
    conda 'bioconda::iqtree=3.1.4'

    input:
    path(alignment_files)

    output:
    path "core_genome_tree.phy"

    script:
    """
    iqtree -s ./*.aln \
           --threads-max ${task.cpus} \
           -T AUTO \
           -bb 1000 \
           -alrt 1000
           --prefix "core_genome_tree"
    """
 }