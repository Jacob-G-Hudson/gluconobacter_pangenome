/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
// Default modules and subworkflows for nf-core pipelines
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'

// Modules I made myself
include { BAKTA_BAKTA            } from '../modules/local/bakta/bakta/main.nf'
include { SKANI                  } from '../modules/local/skani.nf'

// workflows I made myself
include { GENOME_QC              } from '../workflows/genome_qc.nf'
include { CORE_GENOME_PHYLOGENY  } from '../workflows/core_genome_phylogeny.nf'
include { BGC_DETECTION          } from '../workflows/bgc_detection.nf'
include { PLASMID_DETECTION      } from '../workflows/plasmid_detection.nf'


// nf-core modules
 include { AMRFINDERPLUS_RUN } from '../modules/nf-core/amrfinderplus/run/main' 
 include { AMRFINDERPLUS_UPDATE } from '../modules/nf-core/amrfinderplus/update/main' 
 include { ABRICATE_RUN } from '../modules/nf-core/abricate/run/main' 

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

    // run genome quality control workflow
    GENOME_QC(ch_samplesheet)

    qc_genomes_ch = ch_samplesheet
        .join(GENOME_QC.out.genome_qc)
        .map { meta, sample_file, busco_completeness, checkm2_completeness, checkm2_contamination ->
            [meta + [busco_completeness: busco_completeness, checkm2_completeness: checkm2_completeness, checkm2_contamination: checkm2_contamination], sample_file]
        }
        .filter { meta, sample_file ->
        meta.busco_completeness.toBigDecimal() >= params.busco_completeness_threshold &&
        meta.checkm2_completeness.toBigDecimal() >= params.checkm2_completeness_threshold &&
        meta.checkm2_contamination.toBigDecimal() <= params.checkm2_contamination_threshold
        }

    // run bakta to annotate genomes
    BAKTA_BAKTA(qc_genomes_ch,
                tuple([], []),
                tuple([], []),
                tuple([], []),
                tuple([], []))

    // // Create channels of bakta results for CORE_GENOME_PHYLOGENY and BGC_DETECTION
    // bakta_faa_ch  = BAKTA.out.faa
    // bakta_gbff_ch = BAKTA.out.gbff

    // // run core genome phylogeny workflow
    // CORE_GENOME_PHYLOGENY(bakta_faa_ch)

    // // run bgc detection workflow
    // BGC_DETECTION(bakta_gbff_ch)

    // // create channel with all paths together for skani
    // all_file_ch = qc_genomes_ch.map { _meta, all_files -> all_files }
    //                          .collect()
    //                          .map { all_files -> [[id: "all_assemblies"], all_files] }

    // // run skANI
    // SKANI(all_file_ch)

    // rubn plasmid detection workflow
    PLASMID_DETECTION(qc_genomes_ch)

    // run amrfinderplus to detect antimicrobial resistance genes
    // TODO move into own workflow
    // AMRFINDERPLUS_UPDATE()

    // amrfinder_plus_ch = BAKTA_BAKTA.out.faa.map{meta, faa_file ->
    //                                                  [meta, faa_file, [], true] 
    //                                             }


    //AMRFINDERPLUS_RUN(amrfinder_plus_ch, AMRFINDERPLUS_UPDATE.out.db)

    // Run abricate to detect antimicrobial resistance genes
    //ABRICATE_RUN(qc_genomes_ch, [])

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
    
    busco_results         = GENOME_QC.out.busco
    checkm2_results       = GENOME_QC.out.checkm2

    bakta_results         = BAKTA_BAKTA.out.annotation_tsv

    //orthofinder_results = CORE_GENOME_PHYLOGENY.out.orthofinder
    //iqtree_results      = CORE_GENOME_PHYLOGENY.out.iqtree
    //skani_results         = SKANI.out.skani
    // genomad_results            = PLASMID_DETECTION.out.genomad_results
    // mobsuite_plasmids          = PLASMID_DETECTION.out.mobsuite_plasmids
    // mobsuite_contig_report     = PLASMID_DETECTION.out.mobsuite_contig_report
    // mobsuite_chromosome        = PLASMID_DETECTION.out.mobsuite_chromosome
    // mobsuite_typer_results     = PLASMID_DETECTION.out.mobsuite_typer_results
    // skani_plasmid_results      = PLASMID_DETECTION.out.skani_plas_results

    checkv_results             = PLASMID_DETECTION.out.checkv_results
    skani_phage_results         = PLASMID_DETECTION.out.skani_phage_results

    // amrfinder_report    = AMRFINDERPLUS_RUN.out.report
    // amrfinder_mutations = AMRFINDERPLUS_RUN.out.mutation_report

    // abricate_report     = ABRICATE_RUN.out.report
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
