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
    sample_sheet: Path = './raw_data/sample_sheet_test.csv'
    bakta_db: Path = './raw_data/bakta_db_light/unpacked/db-light'
    busco_download_path: Path = "./raw_data/busco_downloads"
}

workflow {
    main:
    // create channels from the input file
    sample_sheet_ch = channel.fromPath(params.sample_sheet)
                                .splitCsv(header:true)
                                .map { row ->
                                    [[assembly_id: row.assembly_id, note: row.note], file(row.path)]
                                }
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
        path './orthofinder_results'
    }
    busco_results {
        path './busco_results'
    }
}