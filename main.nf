#!/usr/bin/env nextflow

/*
 * Load modules
 */
include { BAKTA }                 from './modules/bakta.nf'
include { CORE_GENOME_PHYLOGENY } from './workflows/core_genome_phylogeny.nf'
include { BGC_DETECTION }         from './workflows/bgc_detection.nf'
include { BUSCO }                 from './modules/busco.nf'
include { SKANI }                 from './modules/skani.nf'

workflow {
    
    main:
    // create channels from the input file
    per_file_ch = channel.fromPath(params.sample_sheet)
                         .splitCsv(header:true)
                         .map { row ->
                                [[assembly_id: row.assembly_id, note: row.note], file(row.path)]
                              }

    // run bakta to annotate genomes
    BAKTA(per_file_ch, file(params.bakta_db))

    // Create channels of bakta results for CORE_GENOME_PHYLOGENY and BGC_DETECTION
    bakta_faa_ch  = BAKTA.out.faa
    bakta_gbff_ch = BAKTA.out.gbff

    // create channel of bakta results for CORE_GENOME_PHYLOGENY and BGC_DETECTION
    //bakta_results_ch = BAKTA.out
    //                       .view()
    //                       .map {meta, sample_file, bakta_out_dir ->
    //                        [meta + [bakta_out_dir: bakta_out_dir], sample_file]
    //                        }
    //                        .view()

    // run core genome phylogeny workflow
    // CORE_GENOME_PHYLOGENY(bakta_faa_ch)

    // run bgc detection workflow
   // BGC_DETECTION(bakta_gbff_ch, file(params.antismash_db))

    //run BUSCO
    BUSCO(per_file_ch, file(params.busco_download_path))

    // create channel with all paths togetherfor skani
    all_file_ch = per_file_ch.map { _meta, all_files -> all_files }
                             .collect()
                             .map { all_files -> [[id: "all_assemblies"], all_files] }

    // run skANI
    SKANI(all_file_ch, params.skani_results)

    publish:
    bakta_results       = BAKTA.out.bakta
    //orthofinder_results = CORE_GENOME_PHYLOGENY.out.orthofinder
    //iqtree_results      = CORE_GENOME_PHYLOGENY.out.iqtree
    busco_results       = BUSCO.out.busco
    skani_results       = SKANI.out.skani
    //antismash_results = BGC_DETECTION.out.antismash
    
    
  
}

output {
    bakta_results {
        path "./${params.batch}/bakta_results"
    //}
   //orthofinder_results {
    //   path "./${params.batch}/"
   }
    //iqtree_results {
     //   path "./${params.batch}/iqtree_results"
    //}
    busco_results {
        path "./${params.batch}/busco_results"
    }
    skani_results {
        path "./${params.batch}/skani_results"
    }
  //  antismash_results {
   //     path "./${params.batch}/antismash_results"
    //}
}