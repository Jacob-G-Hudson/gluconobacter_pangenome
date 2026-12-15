// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MOBSUITE_RECON {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mob_suite:3.1.9--pyhdfd78af_0':
        'quay.io/biocontainers/mob_suite:3.1.9--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(fasta), path(plasmid_db), path(plasmid_mash), path(plasmid_meta), path(plasmid_blastdb)

    output:
    tuple val(meta), path("${prefix}/${prefix}.chromosome.fasta")    , emit: chromosome
    tuple val(meta), path("${prefix}/${prefix}.contig_report.txt")   , emit: contig_report
    tuple val(meta), path("${prefix}/${prefix}.plasmid_*.fasta")     , emit: plasmids        , optional: true
    tuple val(meta), path("${prefix}/${prefix}.mobtyper_results.txt"), emit: mobtyper_results, optional: true
    tuple val("${task.process}"), val('mobsuite'), eval("mob_recon --version 2>&1 | sed 's/.*mob_recon //; s/ .*//'"), emit: versions_mobsuite, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def is_compressed = fasta.getName().endsWith(".gz") ? true : false
    def fasta_name = fasta.getName().replace(".gz", "")
    """
    if [ "${is_compressed}" == "true" ]; then
        gzip -c -d ${fasta} > ${fasta_name}
    fi

    mob_recon \\
        --infile ${fasta_name} \\
        --plasmid_db ${plasmid_db}\\
        --plasmid_mash_db ${plasmid_mash} \\
        --plasmid_meta ${plasmid_meta} \\
        ${args} \\
        --num_threads ${task.cpus} \\
        --outdir ${prefix} \\
        --sample_id ${prefix} \\
        --prefix '${prefix}' 
    """

    stub:
    """
    mkdir -p results

    touch results/chromosome.fasta
    touch results/contig_report.txt
    """
}
