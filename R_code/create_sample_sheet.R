# Generate sample sheet for nextflow pipeline  
# Dependencies -----------------------------------------------------------------
library(dplyr)

# Options ----------------------------------------------------------------------
sample_dir   <- "../raw_data/genomes/"
out_full     <- "../raw_data/sample_sheet_full.csv"
out_test     <- "../raw_data/sample_sheet_test.csv"
test_strains <- c("GCF_000021325.1", "GCA_050500265.1", "306680L_MB")

# Load existing metadata -------------------------------------------------------
metadata_files <- list.files(path       = sample_dir,
                             pattern    = "metadata",
                             full.names = TRUE,
                             recursive  = TRUE)

raw_metadata <- do.call(what = rbind,
                        lapply(X   = as.list(metadata_files),
                               FUN = read.delim))

# Get paths to each genome------------------------------------------------------
all_genome_files <- list.files(path       = sample_dir,
                               pattern    = ".fna",
                               full.names = TRUE,
                               recursive  = TRUE)

file_paths <- data.frame(full_path = all_genome_files) %>%
  mutate(file_name = basename(full_path),
         accession = case_when(file_name %in% "306680L_MB.fna" ~ "306680L_MB",
                               .default = sub("^([^_]*_[^_]*).*$", "\\1", file_name))) %>%
  select(full_path, accession)

# Create metadata with Add genus, species, strain, and path fields -------------
metadata_full <- raw_metadata %>%
  transmute(accession     = Assembly.Accession,
            organism_name = sub("uncultured ", "", Organism.Name),
            full_species  = sub("^(\\S+\\s+\\S+).*", "\\1", organism_name),
            genus         = sub("^(.*) .*$", "\\1", full_species),
            species       = sub("^.* (.*)$", "\\1", full_species),
            strain        = case_when(Organism.Infraspecific.Names.Strain == "" ~ as.character(row_number()),
                                      .default = Organism.Infraspecific.Names.Strain),
            level         = Assembly.Level) %>%
  left_join(file_paths,
            by = c("accession" = "accession"))


# Save out  sample sheets ------------------------------------------------------
write.csv(x         = metadata_full,
          file      = out_full,
          quote     = FALSE,
          row.names = FALSE)

write.csv(x         = metadata_full[metadata_full[, "accession"] %in% test_strains, ],
          file      = out_test,
          quote     = FALSE,
          row.names = FALSE)


