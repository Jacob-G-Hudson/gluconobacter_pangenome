
process BAKTA_BAKTA {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/YOUR-TOOL-HERE':
        'quay.io/biocontainers/YOUR-TOOL-HERE' }"

    input:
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
    prefix = task.ext.prefix ?: "${meta.id}"
    def replicons_opt = replicons ? "--replicons '${replicons}'" : ''
    def regions_opt = regions ? "--regions '${regions}'" : ''
    def proteins_opt = proteins ? "--proteins '${proteins}'" : ''
    def hmms_opt = hmms ? "--hmms '${hmms}'" : ''

    """
    bakta \\
        $args \\
        --prefix ${prefix} \\
        --threads ${task.cpus} \\
        ${sequence_assembly} \\
        ${replicons_opt} \\
        ${regions_opt} \\
        ${hmms_opt} \\
        ${proteins_opt} 
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"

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
