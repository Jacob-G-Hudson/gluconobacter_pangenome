#!/usr/bin/env nextflow

/*
 * Load modules
 */
include { ORTHOFINDER } from '../modules/local/orthofinder.nf'
include { MAFFT } from '../modules/local/mafft.nf'
include { TRIMAL } from '../modules/local/trimal.nf'
include { IQTREE } from '../modules/local/iqtree.nf'

workflow CORE_GENOME_PHYLOGENY {

    take:
    bakta_faa_ch

    main:
    // make results channel for orthofinder containing all faa files from bakta results
   bakta_proteome_ch = bakta_faa_ch.map {_meta, bakta_faa ->  file(bakta_faa)}
                                    .collect()
                                    .map {faa_files ->
                                     [[id: "all_assemblies"], faa_files]
                                     }
                                     
    // run orthofinder
    ORTHOFINDER(bakta_proteome_ch)

    // make orthofinder channel for mafft
    orthofinder_results_ch = ORTHOFINDER.out.SCO
                                        .flatMap{_meta, SCO_dir 
                                            -> files("${SCO_dir}/OG*.fa")
                                        }
                                        .map {orthogroup_file ->
                                             [[orthogroup_name:orthogroup_file.baseName], orthogroup_file]
                                        }

    //run mafft
    MAFFT(orthofinder_results_ch)

    //run trimal
    TRIMAL(MAFFT.out.mafft)

    trimal_results_ch = TRIMAL.out.trimal.map {_meta, trimal_file ->  file(trimal_file)}
                                    .collect()
                                    .map {faa_files ->
                                     [[id: "all_sco_aln_trimmed"], faa_files]
                                     }
  
    //run iqtree
    IQTREE(trimal_results_ch)

    emit:
    orthofinder = ORTHOFINDER.out.orthofinder
    iqtree      = IQTREE.out.iqtree
  
}

