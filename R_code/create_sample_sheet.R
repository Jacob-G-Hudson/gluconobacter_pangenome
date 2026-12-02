args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)

project_root <- if (length(file_arg) > 0L) {
    dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]), winslash = "/", mustWork = TRUE))
} else {
    normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

genomes_dir <- file.path(project_root, "raw_data", "genomes")
output_file <- file.path(project_root, "raw_data", "sample_sheet_full.csv")

if (!dir.exists(genomes_dir)) {
    stop("Genome directory does not exist: ", genomes_dir)
}

genome_paths <- list.files(
    genomes_dir,
    pattern = "\\.(fna|fasta|fa)(\\.gz)?$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
)
genome_paths <- sort(normalizePath(genome_paths, winslash = "/", mustWork = TRUE))

if (length(genome_paths) == 0L) {
    stop("No FASTA genome files found under: ", genomes_dir)
}

filenames <- basename(genome_paths)
is_accession <- grepl("^(GCA|GCF)_[0-9]+\\.[0-9]+", filenames)
assembly_ids <- sub(
    "^((GCA|GCF)_[0-9]+\\.[0-9]+).*$",
    "\\1",
    filenames,
    perl = TRUE
)
assembly_ids[!is_accession] <- sub(
    "\\.(fna|fasta|fa)(\\.gz)?$",
    "",
    filenames[!is_accession],
    ignore.case = TRUE
)

duplicate_ids <- unique(assembly_ids[duplicated(assembly_ids)])
if (length(duplicate_ids) > 0L) {
    stop("Duplicate assembly IDs: ", paste(duplicate_ids, collapse = ", "))
}

relative_to_genomes <- substring(genome_paths, nchar(genomes_dir) + 2L)
source_dirs <- sub("/.*$", "", relative_to_genomes)
notes <- source_dirs
notes[notes == "unknown_genome"] <- "unknown_strain"

relative_to_project <- substring(genome_paths, nchar(project_root) + 2L)
sample_sheet <- data.frame(
    assembly_id = assembly_ids,
    path = paste0("./", relative_to_project),
    note = notes,
    stringsAsFactors = FALSE
)

write.csv(sample_sheet, output_file, row.names = FALSE, na = "")
message("Wrote ", nrow(sample_sheet), " genomes to ", output_file)
