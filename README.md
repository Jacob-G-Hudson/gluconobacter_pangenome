## Introduction

This is a bioinformatics pipeline for examining the distribution of biosynthetic gene clusters (BGCs) across bacterial species. Any number of .fna files can be given, which are then used to generate species clusters from average nucleotide identiy, and clusters of BGCs. These are both then compared to a core-genome phylogeny.

![Pipeline workflow schematic](docs/images/metro_map.svg)

<!-- TODO nf-core: Fill in short bullet-pointed list of the default steps in the pipeline -->

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/get_started/run-your-first-pipeline) with `-profile test` before running the workflow on actual data.

<!-- TODO nf-core: Describe the minimum required steps to execute the pipeline, e.g. how to prepare samplesheets.
     Explain what rows and columns represent. For instance (please edit as appropriate):

First, prepare a samplesheet with your input data that looks as follows:

`samplesheet.csv`:

```csv
sample,fastq_1,fastq_2
CONTROL_REP1,AEG588A1_S1_L002_R1_001.fastq.gz,AEG588A1_S1_L002_R2_001.fastq.gz
```

Each row represents a fastq file (single-end) or a pair of fastq files (paired end).

-->

Now, you can run the pipeline using:

<!-- TODO nf-core: update the following command to include all required parameters for a minimal example -->

```bash
nextflow run Jacob-G-Hudson/gluconobacterpangenomics \
   -profile <docker/singularity/.../institute> \
   --input samplesheet.csv \
   --outdir <OUTDIR>
```

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

## TODO 
- Include contamination checks
-- FCS-GX
- Finish documentation
-- add MiBIG input to diagram
- Improve phylogeny
-- shalrt and ufboot values are crap
-- could be due to mobile elements - might be improved with a phylogeny of genes which are on the chromosome only?
-- can also run a partition model
-- can run without the outgroup
-- use something like hgtector to exclude horizontally transferred genes 
- switch to docker
- Develop plasmid decection, clustering and distribution workflow
-- Extract plasmids from my refernce genomes
-- Add to mob-suite database
-- run mob-suite on all other genomes to cluster contigs into bins
- Further analysis of metabolites
-- Run KEGG to look at primary metabolism?
-- Map BGCs to plasmids
-- Map KEGG to plasmids?
-- Run prism4
-- search BGC genes agains Rhizopus genome to serch for self resistance genes
- Detection of prophages
- Detection of AMR 
- Detection of virulence factors


## Credits

Jacob-G-Hudson/gluconobacter_pangenome was originally written by Jacob Hudson.

We thank the following people for their extensive assistance in the development of this pipeline:

<!-- TODO nf-core: If applicable, make list of people who have also contributed -->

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
