#!/usr/bin/env nextflow

/*
 * Load modules
 */

 include {ANTISMASH} from '../modules/local/antismash.nf'

 workflow BGC_DETECTION{

    take:
    bakta_results_ch
    antismash_db

    main:
    // run antismash to predict BGC
    ANTISMASH(bakta_results_ch, file(antismash_db))

    // Make antismash output channel
    antismash_results_ch = ANTISMASH.out
                            .map {meta, sample_file, antismash_out_dir ->
                            [meta + [antismash_out_dir: antismash_out_dir], sample_file]
                            }

    // Run BIGSLICE etc. for BGC clustering

    emit:
    antismash = ANTISMASH.out
 }