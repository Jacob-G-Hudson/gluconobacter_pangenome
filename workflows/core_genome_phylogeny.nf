#!/usr/bin/env nextflow

/*
 * Load modules
 */
include { BAKTA } from '../modules/bakta.nf'
include { ORTHOFINDER } from '../modules/orthofinder.nf'
include { MAFFT } from '../modules/mafft.nf'
include { TRIMAL } from '../modules/trimal.nf'
include { IQTREE } from '../modules/iqtree.nf'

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

    // make orthofinder channel for mafft
    orthofinder_results_ch = ORTHOFINDER.out 
                                        .flatMap {orthofinder_results ->
                                                 files("${orthofinder_results}/**/Single_Copy_Ortholog_Sequences/OG*.fa")
                                                 }
                                        .map { orthogroup_file -> 
                                            tuple([orthogroup_name:orthogroup_file.baseName], orthogroup_file) 
                                         }

    //run mafft
    MAFFT(orthofinder_results_ch)

    mafft_results_ch = MAFFT.out
                            .map { alignment_file -> 
                                tuple([alignment_name:alignment_file.baseName], file(alignment_file))
                                }

    //run trimal
    TRIMAL(mafft_results_ch)
  
    //run iqtree
    IQTREE(TRIMAL.out.collect())

    emit:
    bakta = BAKTA.out
    orthofinder = ORTHOFINDER.out
    iqtree = IQTREE.out
  
}

