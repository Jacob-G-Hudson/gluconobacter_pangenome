/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
// Default modules and subworkflows for nf-core pipelines
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'

// Modules I made myself
include { BAKTA                  } from '../modules/bakta.nf'
include { BUSCO                  } from '../modules/busco.nf'
include { SKANI                  }  from '../modules/skani.nf'
include { ANTISMASH              } from '../modules/antismash.nf'

// workflows I made myself
include { CORE_GENOME_PHYLOGENY  } from '../workflows/core_genome_phylogeny.nf'
include { BGC_DETECTION          } from '../workflows/bgc_detection.nf'

// nf-core modules
include { BIGSCAPE_BIGSCAPE } from '../modules/nf-core/bigscape/bigscape/main'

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
    BUSCO(ch_samplesheet, file(params.busco_download_path))

    // create channel with all paths together for skani
    // TODO check if this needs to be moved to main.nf
    all_file_ch = ch_samplesheet.map { _meta, all_files -> all_files }
                             .collect()
                             .map { all_files -> [[id: "all_assemblies"], all_files] }

    // run skANI
    SKANI(all_file_ch, params.skani_results)

    // run antismash
    ANTISMASH(bakta_gbff_ch, file(params.antismash_db))

    // create channel with all antismash gbk files together for bigscape
    antismash_gbk_ch = ANTISMASH.out.antismash_region_gbk.flatMap{_meta, antismash_region_gbk -> antismash_region_gbk}
                                    .collect()
                                    .map {region_gbk_files ->
                                     [[id: "all_assemblies"], region_gbk_files]
                                     }

    // run bigscape
    BIGSCAPE_BIGSCAPE(antismash_gbk_ch, params.pfam_db)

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
    versions              = ch_versions                 // channel: [ path(versions.yml) ]
    bakta_results         = BAKTA.out.bakta
    //orthofinder_results = CORE_GENOME_PHYLOGENY.out.orthofinder
    //iqtree_results      = CORE_GENOME_PHYLOGENY.out.iqtree
    busco_results         = BUSCO.out.busco
    skani_results         = SKANI.out.skani
    antismash_results     = ANTISMASH.out.antismash
    bigscape_results      = BIGSCAPE_BIGSCAPE.out.output

}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
