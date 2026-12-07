/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { BAKTA                  } from '../modules/bakta.nf'
include { CORE_GENOME_PHYLOGENY  } from '../workflows/core_genome_phylogeny.nf'
include { BGC_DETECTION          } from '../workflows/bgc_detection.nf'
include { BUSCO                  } from '../modules/busco.nf'
include { SKANI                  }  from '../modules/skani.nf'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow GLUCONOBACTERPANGENOMICS {

    take:
    ch_samplesheet // channel: samplesheet read in from --input
    outdir

    main:
    // create channels from the input file
    per_file_ch = channel.fromPath(params.sample_sheet)
                         .splitCsv(header:true)
                         .map { row ->
                                [[assembly_id: row.assembly_id, note: row.note], file(row.path)]
                             }

    // run bakta to annotate genomes
    BAKTA(ch_samplesheet, file(params.bakta_db))

    // Create channels of bakta results for CORE_GENOME_PHYLOGENY and BGC_DETECTION
    bakta_faa_ch  = BAKTA.out.faa
    bakta_gbff_ch = BAKTA.out.gbff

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


    def ch_versions = channel.empty()

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'gluconobacterpangenomics_software_'  + 'versions.yml',
            sort: true,
            newLine: true
        )
    emit:
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
    bakta_results       = BAKTA.out.bakta
    //orthofinder_results = CORE_GENOME_PHYLOGENY.out.orthofinder
    //iqtree_results      = CORE_GENOME_PHYLOGENY.out.iqtree
    busco_results       = BUSCO.out.busco
    skani_results       = SKANI.out.skani
    //antismash_results = BGC_DETECTION.out.antismash

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
