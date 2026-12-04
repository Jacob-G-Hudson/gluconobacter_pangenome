#!/usr/bin/env nextflow

/*
 * Load modules
 */
include { ORTHOFINDER } from '../modules/orthofinder.nf'
include { MAFFT } from '../modules/mafft.nf'
include { TRIMAL } from '../modules/trimal.nf'
include { IQTREE } from '../modules/iqtree.nf'

workflow CORE_GENOME_PHYLOGENY {

    take:
    bakta_results_ch

    main:
    // make results channel for orthofinder containing all faa files from bakta results
   bakta_proteome_ch = bakta_results_ch.map {meta, sample_file ->
                            file("${meta.bakta_out_dir}/${meta.assembly_id}.faa")
                            }
                            .collect()
    // run orthofinder
    ORTHOFINDER(bakta_proteome_ch)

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
    orthofinder = ORTHOFINDER.out
    iqtree = IQTREE.out
  
}

