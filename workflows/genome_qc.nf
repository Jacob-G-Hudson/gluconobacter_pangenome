#!/usr/bin/env nextflow

/*
 * Load modules
 */
 // Local modules
 include { BUSCO } from '../modules/local/busco.nf'
 include { GENOME_QC_PARSE } from '../modules/local/genome_qc_parse.nf'

 // workflows
 include {CHECKM2} from '../workflows/checkM2.nf'

 workflow GENOME_QC {

    take:
    ch_samplesheet

    main:
    // run busco
    BUSCO(ch_samplesheet)

    // run checkm2
    CHECKM2(ch_samplesheet)

    // Construct results for genome_qc_parse
    genome_qc_parse_input = ch_samplesheet
        .join(BUSCO.out.busco_report)
        .join(CHECKM2.out.checkm2_tsv)

    // parse the results
    GENOME_QC_PARSE(genome_qc_parse_input)

    GENOME_QC_PARSE.out.genome_qc_parse

    emit:
    busco = BUSCO.out.busco_dir
    checkm2 = CHECKM2.out.checkm2
    genome_qc = GENOME_QC_PARSE.out.genome_qc_parse


 }