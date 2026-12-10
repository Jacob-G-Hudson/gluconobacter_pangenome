/*
 * Parse results from genome QC workflow and emit them to the main workflow
 */

 process GENOME_QC_PARSE {

    label 'process_low'

    conda "conda-forge::jq=1.8.2"

    input:
    tuple val(meta), path(sample_file), path(busco_report), path(checkm2_report)

    output:
    tuple val(meta), env('busco_completeness'), env('checkm2_completeness'), env('checkm2_contamination'), emit: genome_qc_parse

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"

    """
    busco_completeness=\$(jq -er '.results["Complete percentage"] | numbers' "${busco_report}")

    read -r checkm2_completeness checkm2_contamination < <(
        awk -F '\t' 'NR == 2 { print \$2, \$3 }' "${checkm2_report}"
    )
    """

 }

