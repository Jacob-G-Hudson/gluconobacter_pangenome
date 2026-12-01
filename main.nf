#!/usr/bin/env nextflow

/*
 * Load modules
 */

include { BAKTA } from './modules/bakta.nf'
include { ORTHOFINDER } from './modules/orthofinder.nf'
include { BUSCO } from './modules/busco.nf'
include { SKANI } from './modules/skani.nf'

/*
 * Pipeline parameters
 */
params {
    sample_sheet: Path = './raw_data/sample_sheet_test.csv'
    bakta_db: Path = './raw_data/bakta_db_light/unpacked/db-light'
    busco_download_path: Path = "./raw_data/busco_downloads"
    skani_results: String = 'skani_ani_matrix.tsv'
}

workflow {
    main:
    // create channels from the input file
    per_file_ch = channel.fromPath(params.sample_sheet)
                         .splitCsv(header:true)
                         .map { row ->
                                [[assembly_id: row.assembly_id, note: row.note], file(row.path)]
                              }
    // run bakta
    BAKTA(per_file_ch, params.bakta_db)

    //run BUSCO
    BUSCO(per_file_ch, params.busco_download_path)

    // create channel with all paths togetherfor skani
    all_file_ch = per_file_ch.map { meta, all_files -> all_files }
                             .collect()

    // run skANI
    SKANI(all_file_ch, params.skani_results)

    // create channel of bakta results for orthofinder
    bakta_results_ch = BAKTA.out
                            .map {sample_name, bakta_out_dir -> file("${bakta_out_dir}/${sample_name}.faa")}
                            .collect()

    // run orthofinder
    ORTHOFINDER(bakta_results_ch)



    publish:
    bakta_results = BAKTA.out
    busco_results = BUSCO.out
    skani_results = SKANI.out
    orthofinder_results = ORTHOFINDER.out
    
    
  
}

output {
    bakta_results {
        path './bakta_results'
    }
    busco_results {
        path './busco_results'
    }
    skani_results {
        path './skani_results'
    }
    orthofinder_results {
        path './orthofinder_results'
    }
}