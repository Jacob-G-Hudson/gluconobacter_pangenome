Code relating to the generation of a gluconobacter pangenome, and species assignment of a novel strain
Author: Jacob Hudson

Steps
- Setup github - done
- Download genomes from genbank - done
- Setup Nextflow  - done
- Check assembly quality
--  BUSCO  - done
--  CheckM/CheckM2
--  Contamination
- Re-annotate with bakta  - done
- Identify appropriate outgroup  - done
- Build pangenome with orthofinder  - done
- Calculate pairwise ANI values  - done
- Calculate pairwise dDDH values - can't do
- Make core genome phylogeny  - done
- Run antiSMASH  - done
- Run Bigslice (etc) to cluster secondary metabolite groups  - done

Some other potential ideas
- identify other DNA features
-- prophages
-- plasmids
-- antiphage systems
-- transposons
- identify virulence factors
- predict antibiotic resistance

TODO 
- replace my modules with nf-core versions
-- do last to make sure I have learned everything
- move BGC detection into its own workflow - done
- continue throuh nf-core tutorial - done
-- input validation etc - done
-- section on building an nf-core module would be great - done
- make profile for running full dataset instead of editing test.conf -done
- edit modules to use the process definitions in base.config.nf -done
- rebuild create_sample_sheet.R - done 
- Move to the markdown.md file




