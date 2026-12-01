#!/usr/bin/env nextflow

/*
 * Load modules
 */
include { BAKTA } from '../modules/bakta.nf'
include { ORTHOFINDER } from '../modules/orthofinder.nf'

workflow CORE_GENOME_PHYLOGENY {

    take:
    per_file_ch

    main:
    BAKTA(per_file_ch, file(params.bakta_db))

    // create channel of bakta results for orthofinder
    bakta_results_ch = BAKTA.out
                            .map {sample_name, bakta_out_dir -> file("${bakta_out_dir}/${sample_name}.faa")}
                            .collect()

    // run orthofinder
    ORTHOFINDER(bakta_results_ch)

    emit:
    bakta = BAKTA.out
    orthofinder = ORTHOFINDER.out
  
}

