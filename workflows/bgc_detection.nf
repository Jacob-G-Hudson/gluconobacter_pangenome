#!/usr/bin/env nextflow

/*
 * Load modules
 */

 // Modules I made myself
include { ANTISMASH              } from '../modules/local/antismash.nf'

// nf-core modules
include { BIGSCAPE_BIGSCAPE } from '../modules/nf-core/bigscape/bigscape/main'


 workflow BGC_DETECTION{

    take:
    bakta_gbff_ch

    main:
    // run antismash
    ANTISMASH(bakta_gbff_ch)

    // create channel with all antismash gbk files together for bigscape
    antismash_gbk_ch = ANTISMASH.out.antismash_region_gbk.flatMap{_meta, antismash_region_gbk -> antismash_region_gbk}
                                    .collect()
                                    .map {region_gbk_files ->
                                     [[id: "all_assemblies"], region_gbk_files]
                                     }
   // run bigscape
   BIGSCAPE_BIGSCAPE(antismash_gbk_ch)

    emit:
    antismash_results     = ANTISMASH.out.antismash
    bigscape_results      = BIGSCAPE_BIGSCAPE.out.output
 }