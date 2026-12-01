#!/usr/bin/env nextflow

/*
 * Load modules
 */

include {CORE_GENOME_PHYLOGENY} from './workflows/core_genome_phylogeny.nf'
include { BUSCO } from './modules/busco.nf'
include { SKANI } from './modules/skani.nf'

workflow {
    main:
    // create channels from the input file
    per_file_ch = channel.fromPath(params.sample_sheet)
                         .splitCsv(header:true)
                         .map { row ->
                                [[assembly_id: row.assembly_id, note: row.note], file(row.path)]
                              }
    // run core genome phylogeny workflow
    CORE_GENOME_PHYLOGENY(per_file_ch)

    //run BUSCO
    BUSCO(per_file_ch, file(params.busco_download_path))

    // create channel with all paths togetherfor skani
    all_file_ch = per_file_ch.map { meta, all_files -> all_files }
                             .collect()

    // run skANI
    SKANI(all_file_ch, params.skani_results)

    publish:
    bakta_results = CORE_GENOME_PHYLOGENY.out.bakta
    orthofinder_results = CORE_GENOME_PHYLOGENY.out.orthofinder
    iqtree_results = CORE_GENOME_PHYLOGENY.out.iqtree
    busco_results = BUSCO.out
    skani_results = SKANI.out

    
    
  
}

output {
    bakta_results {
        path './bakta_results'
    }
    orthofinder_results {
        path './'
    }
    iqtree_results {
        path './iqtree_results'
    }
    busco_results {
        path './busco_results'
    }
    skani_results {
        path './skani_results'
    }
}