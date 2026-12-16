// TODO nf-core: If in doubt look at other nf-core/modules to see how we are doing things! :)
//               https://github.com/nf-core/modules/tree/master/modules/nf-core/
//               You can also ask for help via your pull request or on the #modules channel on the nf-core Slack workspace:
//               https://nf-co.re/join
// TODO nf-core: A module file SHOULD only define input and output files as command-line parameters.
//               All other parameters MUST be provided using the "task.ext" directive, see here:
//               https://www.nextflow.io/docs/latest/process.html#ext
//               where "task.ext" is a string.
//               Any parameters that need to be evaluated in the context of a particular sample
//               e.g. single-end/paired-end data MUST also be defined and evaluated appropriately.
// TODO nf-core: Software that can be piped together SHOULD be added to separate module files
//               unless there is a run-time, storage advantage in implementing in this way
//               e.g. it's ok to have a single module for bwa to output BAM instead of SAM:
//                 bwa mem | samtools view -B -T ref.fasta
// TODO nf-core: Optional inputs are not currently supported by Nextflow. However, using an empty
//               list (`[]`) instead of a file can be used to work around this issue.

process BAKTA_BAKTA {
    tag "$meta.id"
    label 'process_low'

    // TODO nf-core: See section in main README for further information regarding finding and adding container addresses to the section below.
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/YOUR-TOOL-HERE':
        'quay.io/biocontainers/YOUR-TOOL-HERE' }"

    input:
    // TODO nf-core: Update the information obtained from bio.tools and make sure that it is correct
    
    tuple val(meta),  path(sequence_assembly)    
    tuple val(meta2), path(replicons)    
    tuple val(meta3), path(regions)    
    tuple val(meta4), path(proteins)   
    tuple val(meta5), path(hmms)

    output:
    tuple val(meta), path("${prefix}.tsv"), emit: annotation_tsv
    tuple val(meta), path("${prefix}.gff3"), emit: gff3
    tuple val(meta), path("${prefix}.gbff"), emit: gbff
    tuple val(meta), path("${prefix}.embl"), emit: embl
    tuple val(meta), path("${prefix}.fna"), emit: fna
    tuple val(meta), path("${prefix}.ffn"), emit: ffn
    tuple val(meta), path("${prefix}.faa"), emit: faa
    tuple val(meta), path("${prefix}.inference.tsv"), emit: inference
    tuple val(meta), path("${prefix}.hypotheticals.tsv"), emit: hypotheticals_tsv
    tuple val(meta), path("${prefix}.hypotheticals.faa"), emit: hypotheticals_faa
    tuple val(meta), path("${prefix}.txt"), emit: txt
    tuple val(meta), path("${prefix}.json"), emit: json
    tuple val(meta), path("${prefix}.png"), emit: png,  optional: true 
    tuple val(meta), path("${prefix}.svg"), emit: svg,  optional: true


    tuple val("${task.process}"), val('bakta'), eval("bakta --version | sed 's/bakta //g'"), topic: versions, emit: versions_bakta

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def replicons_opt = replicons ? "--replicons '${replicons}'" : ''
    def regions_opt = regions ? "--regions '${regions}'" : ''
    def proteins_opt = proteins ? "--proteins '${proteins}'" : ''
    def hmms_opt = hmms ? "--hmms '${hmms}'" : ''
    // TODO nf-core: Where possible, a command MUST be provided to obtain the version number of the software e.g. 1.10
    //               If the software is unable to output a version number on the command-line then it can be manually specified
    //               e.g. https://github.com/nf-core/modules/blob/master/modules/nf-core/homer/annotatepeaks/main.nf
    //               Each software used MUST provide the software name and version number in the YAML version file (versions.yml)
    // TODO nf-core: It MUST be possible to pass additional parameters to the tool as a command-line string via the "task.ext.args" directive
    // TODO nf-core: If the tool supports multi-threading then you MUST provide the appropriate parameter
    //               using the Nextflow "task" variable e.g. "--threads $task.cpus"
    // TODO nf-core: Please replace the example samtools command below with your module's command
    // TODO nf-core: Please indent the command appropriately (4 spaces!!) to help with readability ;)
    """
    bakta \\
        $args \\
        --output '${prefix}' \\
        --threads ${task.cpus} \\
        ${sequence_assembly} \\
        ${replicons_opt} \\
        ${regions_opt} \\
        ${hmms_opt} \\
        ${proteins_opt} 
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    if (args.tokenize().contains('--skip-plot')) {
        plot_command = ''
    } else {
        plot_command = """
            touch ${prefix}.png
            touch ${prefix}.svg
            touch ${prefix}.json
        """ 
    }

    """
    echo $args
    
    touch ${prefix}.tsv
    touch ${prefix}.gff3
    touch ${prefix}.gbff
    touch ${prefix}.embl
    touch ${prefix}.fna
    touch ${prefix}.ffn
    touch ${prefix}.faa
    touch ${prefix}.inference.tsv
    touch ${prefix}.hypotheticals.tsv
    touch ${prefix}.hypotheticals.faa
    touch ${prefix}.txt
    ${plot_command}
    """
}
