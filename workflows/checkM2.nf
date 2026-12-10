/*
 * Load modules
 */
 // Local nf-core modules
 include { CHECKM2_PREDICT           } from '../modules/nf-core/checkm2/predict/main.nf'
 include { CHECKM2_DATABASEDOWNLOAD  } from '../modules/nf-core/checkm2/databasedownload/main.nf'

 workflow CHECKM2 {

    take:
    ch_samplesheet

    main:
    // run checkm2 database download
    CHECKM2_DATABASEDOWNLOAD(params.db_zenodo_id)

    // run checkm2
    CHECKM2_PREDICT(ch_samplesheet, CHECKM2_DATABASEDOWNLOAD.out.database)

    emit:
    checkm2 = CHECKM2_PREDICT.out.checkm2_output
    checkm2_tsv = CHECKM2_PREDICT.out.checkm2_tsv

    
 }