#!/usr/bin/env nextflow

/*
 * Load modules
 */

include { BAKTA } from './modules/bakta.nf'
include { ORTHOFINDER } from './modules/orthofinder.nf'
include { BUSCO } from './modules/busco.nf'

/*
 * Pipeline parameters
 */
params {
    sample_sheet: Path = './data/sample_sheet_test.csv'
    bakta_db: Path = './data/bakta_db_light/unpacked/db-light'
    busco_download_path: Path = "./data/busco_downloads"
}

workflow {

    main:
    // create channels from the input file
    sample_sheet_ch = channel.fromPath(params.sample_sheet)
                                //.view {sample_sheet -> "Before split: $sample_sheet"}
                                .splitCsv(header:true)
                                //.view {sample_sheet -> "After split: ${sample_sheet}"}
                                .map {row -> tuple(file(row['path']), row['assembly_id'])}
                                //.view {sample_sheet -> "After map: ${sample_sheet}"}

    // run bakta
    BAKTA(sample_sheet_ch, params.bakta_db)

    // create channel of bakta results for orthofinder
    bakta_results_ch = BAKTA.out
                            .map {sample_name, bakta_out_dir -> file("${bakta_out_dir}/${sample_name}.faa")}
                            .collect()
                            .view {bakta_results -> "Bakta results: ${bakta_results}"}

    // run orthofinder
    ORTHOFINDER(bakta_results_ch)

    //run BUSCO
    BUSCO(sample_sheet_ch, params.busco_download_path)

    publish:
    bakta_results = BAKTA.out
    orthofinder_results = ORTHOFINDER.out
    busco_results = BUSCO.out
  
}

output {
    bakta_results {
        path './bakta_results'
    }
    orthofinder_results {
        path '.'
    }
    busco_results {
        path './busco_results'
    }
}