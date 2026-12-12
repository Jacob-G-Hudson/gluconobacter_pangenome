/*
* Generate taxomony.tsv file that can be used for mobsuite cluster and typer
*/
process PLASMID_TAXONOMY {

    label 'process_low'

    input:
    tuple val(meta), path(sample_file)

    output:
    tuple val(meta), path("${prefix}_taxonomy.tsv"), emit: taxonomy

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"

    """
    awk 'BEGIN { OFS="\\t"; print "sample_id", "organism" }
    /^>/ {
    id=substr(\$0, 2)
    split(id, fields, /[[:space:]]+/)
    sample_id=fields[1]
    organism=fields[2] " " fields[3]
    print sample_id, organism
    }' '${sample_file}' > ${prefix}_taxonomy.tsv
    """
}