## Introduction

This is a bioinformatics pipeline for examining the distribution of biosynthetic gene clusters (BGCs) across bacterial species. Any number of .fna files can be given, which are then used to generate species clusters from average nucleotide identiy, and clusters of BGCs. These are both then compared to a core-genome phylogeny.

![Pipeline workflow schematic](docs/images/metro_map.svg)

**Genome QC**
- BUSCO completeness check
- CheckM2 completeness and contamination check 
- Filter genomes with quality ≥ --busco_completeness_threshold & quality ≥ --CheckM2_completeness_threshold & contamination ≤ --checkm2_contamination_threshold

**Gene Prediction**
- Bakta predict genes

**BGC Detection**
- antiSMASH identify BGCs
- BiG-SCAPE cluster BGCs into families with MIBiG reference database

**Species Clustering**
- skani calculate average nucleotide identity (ANI)
- Orthofinder identify single-copy orthologues (SCOs)
- MAFFT align each SCO
- trimAL trim alignments
- IQ-Tree produce concatenated gene phylogeny
- Taxonomic identification of strains using phylogeny and ANI

**Plasmid Reconstruction**
- geNomad idenitfy all plasmid sequences
- Extract high-confidence plasmid sequences
- MOB-cluster add plasmid sequences to reference plasmid database
- MOB-recon reconstiture plasmids from all genomes



## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/get_started/run-your-first-pipeline) with `-profile test` before running the workflow on actual data.



First, prepare a samplesheet with your input data that looks as follows:

`samplesheet.csv`:

```csv
accession,organism_name,full_species,genus,species,strain,level,full_path
GCA_000011685.1,Gluconobacter oxydans 621H,Gluconobacter oxydan,Gluconobacter,oxydans,621H, Complete Genome,./raw_data/genomes/NCBI_gluconobacter/ncbi_dataset/data/GCA_000011685.1/GCA_000011685.1_ASM1168v1_genomic.fna
```

Each row represents a genome, metadata about the genome, and finally a link to the file. The script ./R_code/create_sample_sheet.R is provided which takes the metadata provided by NCBI datasets, and produces a sample sheet in the correct format. 

Now, you can run the pipeline using:

<!-- TODO nf-core: update the following command to include all required parameters for a minimal example -->

```bash
nextflow run Jacob-G-Hudson/gluconobacterpangenomics \
   -profile <docker/singularity/.../institute> \
   --samplesheet sample_sheet.csv \
   --outdir <OUTDIR> \
   --bakta_db: "${projectDir}/raw_data/bakta_db_light/unpacked/db-light"
   --busco_download_path: "${projectDir}/raw_data/busco_downloads"
   --antismash_db: "${projectDir}/raw_data/antismash_db"
   --pfam_db: "${projectDir}/raw_data/antismash_db/pfam/35.0/Pfam-A.hmm"
   --db_zenodo_id: "14897628"
   --busco_completeness_threshold: 95
   --checkm2_completeness_threshold: 95
   --checkm2_contamination_threshold: 5
   --generate_biomarker_report: FALSE
   --generate_mge_report: FALSE
   --mobsuite_db: "${projectDir}/raw_data/mobsuite_db/databases"
   --genomad_db: "${projectDir}/raw_data/genomad_db/genomad_db"
```

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

## TODO 
- Include contamination checks
   - FCS-GX
- Improve phylogeny
   - Replace UF-Boot and sh-ALRT with concordacne factors
   - Use partition model
   - Use nucleotide sequences
   - Use HGtector to remove horizontally transferred sequences
- switch to docker
- Develop plasmid decection, clustering and distribution workflow
   - Develop methodology for clustering plasmids
- Further analysis of metabolites
   - Run KEGG to look at primary metabolism?
   - Map BGCs to plasmids
   - Map KEGG to plasmids?
   - Run prism4
   - search BGC genes agains Rhizopus genome to serch for self resistance genes
- Cluster prophages detected by geNomad
- Detection of AMR 
- Detection of virulence factors


## Credits

Jacob-G-Hudson/gluconobacter_pangenome was originally written by Jacob Hudson.

<!-- TODO nf-core: If applicable, make list of people who have also contributed -->
<!-- We thank the following people for their extensive assistance in the development of this  pipeline: --!>

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

## Citations

<!-- TODO nf-core: Add citation for pipeline after first release. Uncomment lines below and update Zenodo doi and badge at the top of this file. -->
<!-- If you use Jacob-G-Hudson/gluconobacterpangenomics for your analysis, please cite it using the following doi: [10.5281/zenodo.XXXXXX](https://doi.org/10.5281/zenodo.XXXXXX) -->

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
