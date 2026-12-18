# Analysis of gluconobacter genomes ----
# - Make ANI network graph
# - split into species groups
# - map groups to phylogenetic tree

# TODO
#- have a look at accessory genome size within gluconobacters, if it is large
#  then maybe that implies pariesiw ANI is not great, as we may have plasmids doign it.
#  Would be interested to run platon and remove all the plasmids, then run skani on just the chromosome
# - map secondary metabolite clusters to phylogeny

# Dependencies ----
library(tidyverse)
library(treedataverse)  # phylogenetic tree plotting
library(aplot)          # helpers for phylogenetic plotting
library(tidygraph)      # Network plot
library(ggraph)         # Network plotting, tidygraph companion
library(ggbreak)        # broken axis
library(colorspace)     # Color adjustment functions
library(cowplot)        # plot arrangements
library(patchwork)      # plot arrangements
library(jsonlite)       # Read busco outputs
library(seriation)      # Better heirarchal clustering


# Options ----
ani_file               <- "./results/full/skani/skani_ani_af_table.tsv"
treefile               <- "./results/full/iqtree/core_genome_tree.treefile"
bigscape_dir           <- "./results/full/bigscape/"
busco_dir              <- "./results/full/busco/"
checkm2_dir            <- "./results/full/checkm2/"
samplesheet_file       <- "./raw_data/sample_sheet_full.csv"
orthofinder_dir        <- "./results/full/orthofinder"
plasmid_ani_file       <- "./results/full/skani/all_plasmids_skani_ani_af_table.tsv"
mob_recon_dir          <- "./results/full/mobsuite/"

A4_width  <- 21 - 2.54 - 2.54
A4_height <- 29.7 - 2.54 - 2.54
 
figures_dir <- "./results/figures/"

# Functions ----
delim_read <- function(file, skip = 0, sep = ",", ...){
  
  # Extract information from the file name based on provided names in "..."
  extracted_info   <- list(...)
  extracted_values <- lapply(extracted_info, function(pattern){
    
    if(!is.null(pattern)){
      
      gsub(pattern, replacement = "\\1", x = file)
      
    }else{
      
      NULL
      
    }
  })
  
  # Read the CSV file
  temp_file <- read.delim(file = file,
                          skip = skip,
                          sep  = sep)
  
  # Add extracted values as new columns
  for(i in seq_along(extracted_info)){
    
    if(!is.null(extracted_values[[i]])){
      
      col_name              <- names(extracted_info)[i]
      temp_file[, col_name] <- extracted_values[[i]]
      
    }
  }
  
  return(temp_file)
}

busco_read <- function(file){
  
  accession <- sub("^.*/short_summary.specific.acetobacteraceae_odb12.2.(.*).json$", "\\1", file)
  
  raw_json <- jsonlite::fromJSON(txt = file)
  
  json_results <- raw_json$results %>%
    as.data.frame() %>%
    mutate(accession = accession)
  
  return(json_results)
  
}


# Load metadata ----
strain_metadata <- read.csv(file = samplesheet_file) %>%
  mutate(file_name = paste0("./", sub(".*/", "", full_path))) # Allows matching with skani output

metadata_summary <- strain_metadata %>%
  group_by(genus, species) %>%
  summarise(n = n())

## Get some statistics
strain_summary <- strain_metadata %>%
  group_by(full_species, level) %>%
  summarise(n = n()) %>%
  pivot_wider(names_from = level,
              values_from = n) 

write.csv(x = strain_summary,
          file = paste0(figures_dir, "strain_summarises.csv"),
          row.names = FALSE,
          quote = FALSE)

## Make colour pallette
species_palette <- c("#4477AA", "#EE6677", "#228833", "#CCBB44",
                     "#66CCEE", "#AA3377", "#EE8866", "#999933",
                     "#332288", "#44AA99", "#882255", "#88CCEE",
                     "#117733", "#DDCC77", "#CC6677", "#AA4499",
                     "#669933", "#661100", "#888888", "#252525")

names(species_palette) <- sub("Gluconobacter", "G.", unique(strain_metadata$full_species))

# Analyse BUSCO completeness ---------------------------------------------------
busco_files <- list.files(path       = busco_dir,
                          pattern    = "short_summary.*.json$",
                          recursive  = TRUE,
                          full.names = TRUE)

busco_results <- lapply(X   = as.list(busco_files[grepl("/short_summary.specific", busco_files)]),
                        FUN = busco_read) %>%
  bind_rows()


## Plot distribution -----------------------------------------------------------
busco_plot <- ggplot(data    = busco_results,
                     mapping = aes(x = Complete.percentage)) +
  geom_histogram(binwidth = 1) +
  geom_vline(xintercept = 95,
             linetype = "dashed") +
  scale_x_continuous(expand = c(0, 0),
                     breaks = seq(70, 100, 5),
                     name   = "BUSCOs Present (%)") +
  scale_y_continuous(expand = c(0, 0),
                     name   = "Number of Genomes") +
  coord_cartesian(ylim = c(0, 150),
                  xlim = c(70, 100)) +
  theme_bw()

busco_plot

input_genomes <- nrow(busco_results)
complete_genomes <- nrow(busco_results %>%
                           filter(Complete.percentage >= 95))

ggsave(filename = "busco_completeness.png",
       plot     = busco_plot,
       path     = "./results/figures/",
       width    = 15,
       height   = 7,
       units    = "cm")

# Analyse CheckM2 completeness and contamination -------------------------------
checkm2_files <- list.files(path = checkm2_dir,
                            pattern = "quality_report.tsv",
                            recursive = TRUE,
                            full.names = TRUE)

checkm2_results <- lapply(X = checkm2_files,
                          FUN = delim_read,
                          sep = "\t",
                          accession = "^.*2/(.*)/q.*.tsv$") %>%
  bind_rows()

## Plot  CheckM2 completeness v contamination-----------------------------------
checkm2_plot <- ggplot(data = checkm2_results,
                       mapping = aes(x = Completeness,
                                     y = Contamination)) +
  geom_point() +
  geom_hline(yintercept = 5,
             linetype = "dashed") +
  geom_vline(xintercept = 95,
             linetype = "dashed") +
  scale_x_continuous(name = "CheckM2 Completeness (%)",
                     expand = c(0, 0)) +
  scale_y_continuous(name = "CheckM2 Contamination (%)",
                     expand = c(0, 0)) +
  theme_bw()

checkm2_plot

ggsave(filename = "check2_completeness_and_contamination.png",
       plot     = checkm2_plot,
       path     = "./results/figures/",
       width    = 15,
       height   = 7,
       units    = "cm")

good_genomes <- strain_metadata %>%
  left_join(busco_results,
            by = "accession") %>%
  left_join(checkm2_results,
            by = "accession") %>%
  filter(Complete.percentage >= 95 &
         Completeness >= 95 &
         Contamination <= 5) %>%
  pull(accession)

# Produce pangenome statistics -------------------------------------------------
## Examine phylogeny ----
### TODO this does not correctly identify the outgroup as the root node. 
###      I need to refine the species phylogeny further!
orthofinder_tree_file <- list.files(path = orthofinder_dir,
                                    pattern = "SpeciesTree_rooted_node_labels.txt",
                                    recursive = TRUE,
                                    full.names = TRUE)

orthofinder_tree <- read.newick(file = orthofinder_tree_file) %>%
  as.tibble() %>%
  left_join(strain_metadata,
            by = c("label" = "accession")) %>%
  mutate(outgroup_label = case_when(full_species == "Gluconacetobacter diazotrophicus" ~ "Outgroup",
                                    full_species == "Unknown unknown" ~ "Unknown",
                                    .default = NULL)) %>%
  as.treedata()

orthofinder_phylogeny <- ggtree(tr = orthofinder_tree,
                                layout = "rect",
                                x      = "length") +
  geom_tiplab(mapping = aes(label = outgroup_label),
              align = FALSE,
              linetype = "dashed",
              show.legend = FALSE) +
  geom_tippoint(mapping = aes(color = species)) +
#  scale_x_continuous(breaks = seq(0, 1.4, 0.1),
#                     expand = c(0, 0)) +
  theme_tree2()

root_node <- ape::Ntip(orthofinder_tree) + 1

## Pangenome statistics ----
### TODO I'm not sure I'm calculating these stats right 
###      Orthofinde output >800 SCOs but I'm getting 365 in strict core?
orthogroups_file <- list.files(path = orthofinder_dir,
                               pattern = "Orthogroups.tsv",
                               recursive = TRUE,
                               full.names = TRUE)

orthogroups <- read.delim(file = orthogroups_file,
                          sep  = "\t")  %>%
  pivot_longer(cols = -Orthogroup,
               names_to = "bacteria",
               values_to = "Loci") %>%
  select(-bacteria) %>%
  mutate(Locus_Tag = strsplit(Loci, ", ")) %>%
  unnest(Locus_Tag) %>%
  select(-Loci) %>%
  mutate(accession = sub("(^.*_.*)_\\d+$", "\\1", Locus_Tag))

pangenome_stats <- orthogroups %>%
  #filter(accession != "GCF_000021325.1") %>%
  select(accession, Orthogroup) %>%
  distinct() %>%
  group_by(Orthogroup) %>%
  summarise(n_genomes_in = n(),
            percentage_in = n_genomes_in/188 * 100) %>%
  mutate(classification = case_when(percentage_in == 100 ~ "strict_core",
                                   percentage_in >= 99  ~ "core",
                                   percentage_in >= 95  ~ "soft_core",
                                   percentage_in >= 15  ~ "shell",
                                   percentage_in >= 1/188 ~ "cloud",
                                   percentage_in == 1/188 ~ "singleton")) %>%
  group_by(classification) %>%
  summarise(n = n())

# Plot phylogeny ----
## Load tree ----
raw_core_tree <- read.newick(file = treefile)

### Add metadata
core_treedata <- raw_core_tree %>%
  root(outgroup = "GCF_000021325.1",
       resolve.root = TRUE) %>%
  as_tibble() %>%
  left_join(strain_metadata,
            by = c("label" = "accession")) %>%
  mutate(sh_alrt = sub("(\\d+)/\\d+", "\\1", label),
         uf_boot = sub("\\d+/(\\d+)", "\\1", label),
         branch_support = case_when(sh_alrt >= 80 & uf_boot >= 95 ~ "High",
                                   sh_alrt >= 80 & uf_boot < 95  ~ "SH-aLRT only",
                                   sh_alrt < 80  & uf_boot >= 95 ~ "UFBoot only",
                                   sh_alrt < 80  & uf_boot < 95 ~ "Low",
                                   .default = NA)) %>%
  as.treedata() #%>%
 # drop.tip(tip = "GCF_000021325.1")

#View(as_tibble(core_treedata))

### Plot tree to get species order ----
### NB simplest solution to breaking axis is to crop manually afterwards
core_tree <- ggtree(tr = core_treedata,
                    layout = "rect",
                    x      = "length") +
  geom_tiplab(align = TRUE,
              linetype = "dashed",
              show.legend = FALSE) +
  scale_x_continuous(breaks = seq(0, 1.4, 0.1),
                     expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 0.38)) +
  theme_tree2()

### Get order of tips for other plots
phylogeny_order <- core_tree$data %>%
  filter(isTip) %>%
  arrange(y) %>%
  pull(label)

# Make heat map of species in metadata ----
species_heatmap_data <- strain_metadata %>%
  select(accession, full_species) %>%
  mutate(metric = "full_species",
         accession = factor(accession, levels = phylogeny_order)) %>%
  mutate(full_species = sub("Gluconobacter", "G.", full_species),
         full_species = case_when(full_species == "G. sp." ~ NA,
                                  .default = full_species))

species_heatmap <- ggplot(data = species_heatmap_data , 
                          mapping = aes(x = metric,
                                        y = accession,
                                        fill = full_species)) +
  geom_tile(show.legend = TRUE) +
  scale_y_discrete(position = "right") +
  scale_x_discrete(expand = c(0, 0)) +
  scale_fill_manual(values = species_palette,
                    na.value = "white",
                    name     = "Reported Species") +
  theme(axis.text.y = element_blank(),
        axis.title = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_text(angle = 90,
                                   vjust = 0.5),
        panel.background = element_blank(),
        text = element_text(size = 8)) +
  guides(fill = guide_legend(ncol = 1))

species_heatmap_legend <- get_legend(species_heatmap)
species_heatmap        <- species_heatmap +
  theme(legend.position = "none")

# Make heatmap of assembly status ----
assembly_palette <- c("Complete Genome" = "#252525",
                      "Chromosome"      = "#737373",
                      "Scaffold"        = "#BDBDBD",
                      "Contig"          = "#E5E5E5")

assembly_heatmap_data <- strain_metadata %>%
  select(accession, level) %>%
  mutate(metric = "level",
         accession = factor(accession, levels = phylogeny_order),
         level     = factor(level, levels = c("Complete Genome",
                                              "Chromosome",
                                              "Scaffold",
                                              "Contig")))

assembly_heatmap <- ggplot(data = assembly_heatmap_data, 
                           mapping = aes(x = metric,
                                         y = accession,
                                         fill = level)) +
  geom_tile(show.legend = TRUE) +
  scale_y_discrete(position = "right") +
  scale_fill_manual(values = assembly_palette,
                    na.value = "white",
                    name    = "Assembly Status") +
  theme(axis.text.y = element_blank(),
        axis.title = element_blank(),
        axis.ticks.y = element_blank(),
        panel.background = element_blank(),
        text = element_text(size = 8))

# ANI analysis ----
# TODO consider alignment fractions
## Load data ----
raw_ani <- read.delim(file = ani_file,
                      sep  = "\t",
                      header = TRUE) %>%
  left_join(strain_metadata %>%
              transmute(file_name = file_name,
                        ref_accession = accession), 
            by = c("Ref_file" = "file_name")) %>%
  left_join(strain_metadata %>%
              transmute(file_name = file_name,
                        query_accession = accession), 
            by = c("Query_file" = "file_name"))

## Plot alignment fractions ----
af_plot <- ggplot(data = raw_ani %>%
                    rowwise() %>%
                    mutate(max_AF = max(Align_fraction_ref, Align_fraction_query)),
                  mapping = aes(x = max_AF,
                                y = ANI,
                                color = ANI)) +
  geom_hline(yintercept = 92.05) +
  geom_vline(xintercept = 50) +
  geom_point()

species_af_threshold <- 50 # used by GTDB doi.org/10.1093/nar/gkaf1040

all_ani_values <- 

## Include all possible genome combinations, as genomes which do not align are 
## not reported ----
### Make all pairs
ani_complete <- combn(strain_metadata$accession, 2) %>%
  t() %>%
  as_tibble(.name_repair = "minimal") %>%
  setNames(c("genome_A", "genome_B")) %>%
  ### Sort pairs to ensure consistency
  transmute(A = pmax(genome_A, genome_B),
            B = pmin(genome_A, genome_B)) %>%
  rename(genome_A = A,
         genome_B = B) %>%
  ### Join in the ani values I have
  left_join(raw_ani %>%
              rowwise() %>%
              filter(max(Align_fraction_query, Align_fraction_ref) >= species_af_threshold) %>%
              transmute(genome_A = pmax(ref_accession, query_accession),
                        genome_B = pmin(ref_accession, query_accession),
                        ANI      = ANI),
            by = c("genome_A", "genome_B")) %>%
  filter(genome_A %in% good_genomes &
         genome_B %in% good_genomes)

## Plot ANI distribution ----
### Find species cutoff ----
species_cutoff <- ani_complete %>%
  filter(ANI <= 95 &
           ANI >= 90) %>%
  group_by(ANI) %>%
  summarise(n = n()) %>%
  arrange(desc(ANI))

species_cutoff <- 92.05

### Plot ----
ani_distribution <- ggplot(data    = ani_complete,
                           mapping = aes(x = ANI)) +
  geom_histogram(binwidth = 0.05) +
  geom_vline(xintercept = species_cutoff,
             linetype = "dashed") +
  scale_x_continuous(expand = c(0, 0),
                     breaks = c(seq(75, 100, 5), species_cutoff),
                     name   = "Average Nucleotide Identity (%)") +
  scale_y_continuous(expand = c(0, 0),
                     name = "Pais of Genomes") +
  coord_cartesian(xlim = c(75, 100.1),
                  ylim = c(0, 400)) +
  theme_bw() +
  theme(text = element_text(size = 8))

ani_distribution

ggsave(filename = "ani_distribution.png",
       plot     = ani_distribution,
       path     = figures_dir,
       width    = 15,
       height   = 15,
       units    = "cm")

## Make network ----
ani_network <-  as_tbl_graph(ani_complete %>%
                               mutate(ANI = case_when(ANI <= species_cutoff ~ NA,
                                                      .default = ANI)),
                             directed = FALSE) %>%
  activate(edges) %>%
  filter(!is.na(ANI))

## Derive clusters ----
ani_clusters <- ani_network %>%
  activate(nodes) %>%
  mutate(cluster = factor(group_components())) %>%
  as_tibble()

ani_cluster_identity <- ani_clusters %>%
  left_join(strain_metadata,
            by = c("name" = "accession")) %>%
  #  filter(!is.na(species)) %>%
  group_by(cluster, full_species) %>%
  summarise(n = n()) %>%
  group_by(cluster) %>%
  mutate(percent = n/sum(n) * 100) %>%
  filter(n == max(n))

## Plot network ----
ani_network_graph <- ani_network %>%
  activate(nodes) %>%
  left_join(strain_metadata,
            by = c("name" = "accession")) %>%
  mutate(label = case_when(full_species %in% "Unknown unknown" ~ "Novel Strain",
                           genus %in% "Gluconacetobacter" ~ "Outgroup",
                           .default = NA),
         full_species = sub("Gluconobacter", "G.", full_species)) %>%
  ggraph(layout = "stress",
         bbox   = 5) + 
  geom_edge_link(mapping = aes(alpha = ANI),
                 show.legend = FALSE) + 
  geom_node_point(mapping = aes(color = full_species)) +
  geom_node_text(mapping = aes(label  = label,
                               color = full_species,
                               filter = label %in% "Novel Strain"),
                 show.legend        = FALSE,
                 repel              = TRUE,
                 box.padding        = unit(0.5, "lines"),
                 point.padding      = unit(50, "lines"),
                 min.segment.length = 0,
                 nudge_y = -0.5,
                 segment.color = "black",
                 segment.size = 10,
                 force = 0,
                 force_pull = 0,
                 size = 8/.pt) +
  geom_node_text(mapping = aes(label  = label,
                               color = full_species,
                               filter = label %in% "Outgroup"),
                 show.legend        = FALSE,
                 repel              = TRUE,
                 box.padding        = unit(0.5, "lines"),
                 point.padding      = unit(10, "lines"),
                 min.segment.length = 0,
                 nudge_y = -0.5,
                 segment.color = "black",
                 segment.size = 10,
                 force = 0,
                 force_pull = 0,
                 size = 8/.pt) +
  scale_color_manual(values = species_palette,
                     name   = "Species") +
  coord_fixed() +
  theme_graph() +
  theme(text = element_text(size = 8)) +
  guides(color = guide_legend(ncol = 1))

ani_network_graph

ggsave(filename = "ani_network.png",
       plot = ani_network_graph,
       path = figures_dir,
       width = 15,
       height = 15,
       units  = "cm")


## Make heat map of ANI cluster allocations ----
ani_cluster_info <- ani_cluster_identity %>%
  mutate(full_species = sub("Gluconobacter", "G.", full_species),
         species_colour = species_palette[full_species],
         cluster_colour = lighten(species_colour, amount = 0.4))

ani_cluster_pallet <- setNames(ani_cluster_info$cluster_colour,
                               ani_cluster_info$cluster)

ani_cluster_label <-  setNames(ani_cluster_info$full_species,
                               ani_cluster_info$cluster)

ani_heatmap_data <- ani_clusters %>% 
  left_join(strain_metadata,
            by = c("name" = "accession")) %>%
  rename(accession = name) %>%
  transmute(accession   = factor(accession, levels = phylogeny_order),
            ani_cluster = factor(cluster, levels = order(as.numeric(cluster))),
            metric      = "ani_cluster")
  
ani_cluster_heatmap <- ggplot(data = ani_heatmap_data,
                              mapping = aes(x = metric,
                                            y = accession,
                                            fill = ani_cluster)) +
  geom_tile(show.legend = FALSE) +
  scale_y_discrete(position = "right") +
  scale_x_discrete(expand = c(0, 0)) +
  scale_fill_manual(values = ani_cluster_pallet,
                    labels = ani_cluster_label,
                    name   = "Species Cluster") +
  theme(axis.text.y = element_blank(),
        axis.title = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_text(angle = 90,
                                   vjust = 0.5),
        panel.background = element_blank(),
        text = element_text(size = 8)) +
  guides(fill = guide_legend(ncol = 1))

## Map ANI clusters to phylogeny -----------------------------------------------
### replot phylogeny with ANI cluster colours
ani_phylogeny <- ggtree(tr     = core_treedata %>%
                          as.tibble() %>%
                          left_join(ani_clusters,
                                    by = c("label" = "name")) %>%
                          as.treedata(),
                        layout = "rect",
                        x      = "length") +
  geom_nodepoint(mapping = aes(shape = branch_support)) +
  geom_tiplab(align = TRUE,
              linetype = "dashed",
              show.legend = FALSE,
              mapping = aes(color = cluster)) +
  scale_x_continuous(breaks = seq(0, 1.4, 0.1),
                     expand = c(0, 0)) +
  scale_color_manual(values = ani_cluster_pallet) +
  scale_shape_manual(values = c("High" = NULL,
                                "SH-aLRT only" = 1,
                                "UFBoot only" = 17,
                                "Low"         = 4),
                     name   = "Branch Support") +
  coord_cartesian(xlim = c(0, 0.38)) +
  theme_tree2() +
  theme(legend.position = "top")

###
phylogeny_with_ani <- ani_phylogeny + 
     theme(plot.margin = margin(t = 0, r = 0, b = 0, l = 0)) +
     species_heatmap + 
     theme(plot.margin = margin(t = 0, r = 0, b = 0, l = 0)) +
     ani_cluster_heatmap + 
     theme(plot.margin = margin(t = 0, r = 0, b = 0, l = 0)) +
     species_heatmap_legend +
     plot_layout(nrow   = 1,
                 widths = c(1, 0.025, 0.025, 0.3))

phylogeny_with_ani

ggsave(filename = "phylogeny_with_ani.png",
       path     = figures_dir,
       plot     = phylogeny_with_ani,
       width    = 18.37,
       height   = 19.05,
       units    = "cm")

# BGC analysis -----------------------------------------------------------------
## Load data -------------------------------------------------------------------
bigscape_files <- list.files(path = bigscape_dir,
                             pattern = "clustering.*.tsv",
                             recursive = TRUE,
                             full.names = TRUE)

antismash_annotations <- read.delim(file = "./results/full/bigscape/all_assemblies/output_files/2026-12-10_16-28-39_c0.3/record_annotations.tsv") %>%
  select(Record, Record_Number, Class)

bigscape_data <- lapply(X = bigscape_files,
                        FUN = delim_read,
                        sep = "\t") %>%
  bind_rows() %>%
  mutate(accession = sub("_[0-9]+\\.region.*$", "", Record)) %>%
  left_join(antismash_annotations,
            by = c("Record", "Record_Number"))

bgc_palette <- c(
  "arylpolyene"           = "#CC6677",
  "deazapurine"           = "#997744",
  "ectoine"               = "#CCBB44",
  "hydrogen-cyanide"      = "#EE7733",
  "methanobactin"         = "#117777",
  "NRPS"                 = "#228833",
  "redox-cofactor"       = "#66AADD",
  "RiPP-like"            = "#66CCAA",
  "T1PKS"                = "#4477AA",
  "T1PKS.hydrogen-cyanide" = "#8073AC",
  "terpene"              = "#AA3377",
  "terpene-precursor"     = "#DD99BB"
)

## Get some basic statistics ---------------------------------------------------
total_bgc = nrow(antismash_annotations)
mb_bgcs   = nrow(antismash_annotations[grepl("MB", antismash_annotations[, "Record"]), ])
n_bgc_classes = length(unique(antismash_annotations$Class))
n_bgc_families = length(unique(bigscape_data$Family))

antismash_summary <- bigscape_data %>%
  left_join(ani_clusters,
            by = c("accession" = "name")) %>%
  left_join(ani_cluster_identity,
            by = c("cluster" = "cluster")) %>%
  group_by(full_species, accession, Class) %>%
  summarise(n = n()) %>%
  group_by(full_species, Class) %>%
    summarise(mean_bgc_per_genome = mean(n))

bgc_order <- antismash_summary %>%
  group_by(Class) %>%
  summarise(n_genomes_in = n()) %>%
  arrange(n_genomes_in,
          desc = TRUE) %>%
  pull(Class)

antismash_average_plot <- ggplot(data = antismash_summary %>%
                                   mutate(Class = factor(Class, levels = bgc_order)),
                                 mapping = aes(x = full_species,
                                               y = mean_bgc_per_genome,
                                               color = Class,
                                               fill  = Class)) +
  geom_col() +
  scale_color_manual(values = bgc_palette) +
  scale_fill_manual(values = bgc_palette) +
  scale_y_continuous(expand = c(0, 0),
                     breaks = seq(0, 11, 1),
                     name = "Average Count per Genome") +
  coord_cartesian(ylim = c(0, 11)) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 360 - 45,
                                   hjust = 0),
        axis.title.x = element_blank())

antismash_average_plot

ggsave(filename = "antismash_results.png",
       path     = figures_dir,
       plot     = antismash_average_plot,
       width    = 17,
       height   = 17,
       units    = "cm")

## Annotage BGC families from antismash annotations ----------------------------
## Use the most prevalent class as the family annotation
bgc_family_annotation <- bigscape_data %>%
  group_by(Family, Class) %>%
  summarise(n = n()) %>%
  group_by(Family) %>%
  filter(n == max(n)) %>%
  transmute(Family = Family,
            Family_annotation = Class)

## Make heatmap
bigscape_heatmap_data <- bigscape_data %>%
  left_join(bgc_family_annotation,
            by = "Family") %>%
  group_by(accession, Class, Family, Family_annotation) %>%
  summarise(n = n(),
            .groups = "drop")

## Cluster heatmap
bgc_distance_matrix <- dist(x = bigscape_heatmap_data %>%
                              select(-c(Class, Family_annotation)) %>%
                              pivot_wider(values_from = n,
                                          names_from  = accession,
                                          values_fill = 0) %>%
                              column_to_rownames(var = "Family"),
                            method = "binary")

bgc_clustering <- hclust(d = bgc_distance_matrix,
                         method = "average")

bgc_order <- bgc_clustering$labels[bgc_clustering$order]

# try with seriation

bgc_seriation <- seriate(bgc_distance_matrix,
                         method = "OLO",
                         control = list(method = "average"))

bgc_order_seriate <- unique(bigscape_heatmap_data$Family)[get_order(bgc_seriation)]

ani_boundaries <- ani_clusters %>%
  ungroup() %>%
  mutate(position = match(name, phylogeny_order)) %>%
  arrange(position) %>%
  left_join(ani_cluster_identity,
            by = "cluster") %>%
  filter(cluster != lead(cluster)) %>%
  mutate(boundary = position + 0.5)


bigscape_heatmap <- ggplot(data = bigscape_heatmap_data %>%
                             mutate(Family = factor(Family, levels = bgc_order_seriate),
                                    accession    = factor(accession, levels = phylogeny_order)), 
                           mapping = aes(x = Family,
                                         y = accession ,
                                         fill = Family_annotation)) +
  geom_tile(show.legend = TRUE) +
  geom_hline(data = ani_boundaries,
             mapping = aes(yintercept = boundary),
             linetype = "dashed",
             linewidth = 0.25,
             colour = "grey40") +
  scale_y_discrete(position = "right") +
  scale_fill_manual(name     = "BGC Type",
                      values   = bgc_palette) +
  theme(axis.text.y = element_blank(),
        axis.text.x = element_text(angle = 90,
                                   vjust = 0.5),
        axis.title = element_blank(),
        axis.ticks.y = element_blank(),
        panel.background = element_blank(),
        text = element_text(size = 8),
        legend.position = "top") +
  guides(fill = guide_legend(ncol = 6))

bigscape_heatmap_legend <- get_legend(bigscape_heatmap)
bigscape_heatmap        <- bigscape_heatmap +
  theme(legend.position = "none")


# Analyse the plasmid clusters we have in our dataset from mob-recon -----
plasmid_contig_report_files <- list.files(path = mob_recon_dir,
                                          pattern = "*contig_report.txt",
                                          full.names = TRUE,
                                          recursive = TRUE)

plasmid_contig_report_files <- plasmid_contig_report_files[!grepl("^.*/contig_report.txt$", plasmid_contig_report_files)]


plasmid_contig_reports <- lapply(X = plasmid_contig_report_files,
                                 FUN = delim_read,
                                 sep = "\t") %>%
  bind_rows() %>%
  left_join(strain_metadata,
            by = c("sample_id" = "accession")) %>%
  rename(accession = sample_id) %>%
  filter(molecule_type == "plasmid") %>%
  mutate(plasmid_annotation = case_when(grepl("novel", primary_cluster_id) ~ "Novel",
                                        .default = primary_cluster_id))

plasmid_statistics <- plasmid_contig_reports %>%
  group_by(plasmid_annotation) %>%
  summarise(n = n())

plasmid_presence_absence <- plasmid_contig_reports %>%
  select(accession, plasmid_annotation) %>%
  distinct() %>%
  mutate(presence = 1)

plasmid_presence_absence_matrix <- expand_grid(accession          = strain_metadata$accession,
                                               plasmid_annotation = unique(plasmid_contig_reports$plasmid_annotation)) %>%
  left_join(plasmid_presence_absence,
            by = c("accession", "plasmid_annotation")) %>%
  mutate(presence = case_when(is.na(presence) ~ 0,
                              .default = presence)) %>%
  pivot_wider(values_from = presence,
              names_from  = accession,
              values_fill = 0) %>%
  column_to_rownames(var = "plasmid_annotation")

## Exploratory plotting -----
### cluster_plasmid presence ----
plasmid_distance_matrix <-dist(plasmid_presence_absence_matrix,
                               method = "binary")

plasmid_seriation <- seriate(plasmid_distance_matrix,
                             method = "OLO",
                             control = list(method = "average"))

plasmid_order_seriate <- unique(plasmid_presence_absence$plasmid_annotation)[get_order(plasmid_seriation)]

plasmid_heatmap_data <- plasmid_presence_absence_matrix %>%
  rownames_to_column(var = "plasmid_annotation") %>%
  pivot_longer(cols = -plasmid_annotation,
               names_to = "accession",
               values_to = "presence") %>%
  mutate(accession = factor(accession, levels = phylogeny_order),
         plasmid_annotation = factor(plasmid_annotation, levels = plasmid_order_seriate),
         presence = factor(presence)) %>%
  filter(!is.na())

plasmid_heatmap <- ggplot(data = plasmid_heatmap_data,
                          mapping = aes(x = plasmid_annotation,
                                        y = accession,
                                        fill = presence)) +
  geom_tile(show.legend = FALSE) +
  geom_hline(data = ani_boundaries,
             mapping = aes(yintercept = boundary),
             linetype = "dashed",
             linewidth = 0.25,
             colour = "grey40") +
  scale_x_discrete(name = NULL) +
  scale_y_discrete(name = NULL) +
  scale_fill_manual(values = c("0" = "white", "1" = "steelblue")) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90,
                                   vjust = 0.5,
                                   hjust = 1),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank())

plasmid_heatmap


# Cluster plasmids and make heatmap --------------------------------------------
## Get plasmid ANI values 
raw_plasmid_ani <- read.delim(file = plasmid_ani_file,
                      sep  = "\t",
                      header = TRUE) 

all_plasmids <- union(raw_plasmid_ani$Ref_file, raw_plasmid_ani$Query_file)

n_novel_plasmids <- length(all_plasmids[grepl("novel", all_plasmids)])

plasmid_statistics_files <- list.files(path = mob_recon_dir,
                                       pattern = "mobtyper_results.txt",
                                       full.names = TRUE,
                                       recursive = TRUE)

## Get plasmid statistics
plasmid_statistics_files <- plasmid_statistics_files[!grepl("/mobtyper_results.txt", plasmid_statistics_files)]

plasmid_statistics <- lapply(X   = plasmid_statistics_files,
                             FUN = delim_read,
                             sep = "\t") %>%
  bind_rows()

# Explore plotting some random parameters
plasmid_lengths <- ggplot(data = plasmid_statistics,
                          mapping = aes(x = size)) +
  geom_histogram(binwidth = 2000) +
  theme_bw()

plasmid_lengths
## Cluster on ANI ----
### Filter on AF of smaller to larger plasmid
plasmid_length <- plasmid_statistics %>%
  select(sample_id, size)

### NB some plasmids are lost here. Come back and fix!
plasmid_ani <- raw_plasmid_ani %>%
  mutate(ref_sample_id = sub(".plasmid_", ":", Ref_file),
         ref_sample_id = sub(".fasta", "", ref_sample_id),
         query_sample_id = sub(".plasmid_", ":", Query_file),
         query_sample_id = sub(".fasta", "", query_sample_id)) %>%
  left_join(plasmid_length,
            by = c("ref_sample_id" = "sample_id")) %>%
  rename(ref_length = size) %>%
  left_join(plasmid_length,
            by = c("query_sample_id" = "sample_id")) %>%
  rename(query_length = size) %>%
  mutate(AF = case_when(ref_length < query_length ~ Align_fraction_ref,
                        ref_length > query_length ~ Align_fraction_query))

all(union(plasmid_ani$query_sample_id, plasmid_ani$ref_sample_id) %in% plasmid_length$sample_id)
all(plasmid_length$sample_id %in% union(plasmid_ani$query_sample_id, plasmid_ani$ref_sample_id))

plasmid_length[!plasmid_length$sample_id %in% union(plasmid_ani$query_sample_id, plasmid_ani$ref_sample_id), ]

plasmid_AF_cutoff <- 60
  
### Make all pairs
plasmid_ani_complete <- combn(all_plasmids, 2) %>%
  t() %>%
  as_tibble(.name_repair = "minimal") %>%
  setNames(c("plasmid_A", "plasmid_B")) %>%
  ### Sort pairs to ensure consistency
  transmute(A = pmax(plasmid_A, plasmid_B),
            B = pmin(plasmid_A, plasmid_B)) %>%
  rename(plasmid_A = A,
         plasmid_B = B) %>%
  ### Join in the ani values I have
  left_join(plasmid_ani %>%
              filter(AF >= plasmid_AF_cutoff) %>%
              transmute(plasmid_A = pmax(Ref_file, Query_file),
                        plasmid_B = pmin(Ref_file, Query_file),
                        ANI      = ANI),
            by = c("plasmid_A", "plasmid_B"))

### Plot distribution
species_cutoff <- 95

plasmid_ani_distribution <- ggplot(data    = plasmid_ani_complete %>%
                                     filter(!grepl("novel", plasmid_A)) %>%
                                     filter(!grepl("novel", plasmid_B)),
                                     mapping = aes(x = ANI)) +
    geom_histogram(binwidth = 0.05) +
    geom_vline(xintercept = species_cutoff,
               linetype = "dashed") +
    scale_x_continuous(expand = c(0, 0),
                       breaks = c(seq(75, 100, 5), species_cutoff),
                       name   = "Average Nucleotide Identity (%)") +
    scale_y_continuous(expand = c(0, 0),
                       name = "Pais of Plasmids") +
    coord_cartesian(xlim = c(75, 100.1),
                    ylim = c(0, 100)) +
    theme_bw() +
    theme(text = element_text(size = 8))

plasmid_ani_distribution
  


ggsave(filename = "ani_distribution.png",
       plot     = ani_distribution,
       path     = figures_dir,
       width    = 15,
       height   = 15,
       units    = "cm")

### Try plotting AF
af_plot <- ggplot(data = raw_plasmid_ani,
                  mapping = aes(x = Align_fraction_ref,
                                y = Align_fraction_query,
                                color = ANI)) +
  geom_point() +
  theme_bw()

af_plot


# Exploratory plots 
plas_plot <- ggplot(data = plasmid_contig_reports,
                    mapping = aes(x = ))


## Make network ----
plasmid_ani_network <-  as_tbl_graph(plasmid_ani_complete %>%
                                       filter(!grepl("novel", plasmid_A)) %>%
                                       filter(!grepl("novel", plasmid_B)) %>%
                               mutate(ANI = case_when(ANI <= species_cutoff ~ NA,
                                                      .default = ANI)),
                             directed = FALSE) %>%
  activate(edges) %>%
  filter(!is.na(ANI)) %>%
  activate(nodes) %>%
  mutate(plasmid_annotation = case_when(grepl("novel", name) ~ "novel",
                                        .default = sub("^.*plasmid_(.*).fasta", "\\1", name)))

## Derive clustersplasmid_ani_network
plasmid_ani_clusters <- plasmid_ani_network %>%
  activate(nodes) %>%
  mutate(cluster = factor(group_components())) %>%
  as_tibble()

ani_cluster_identity <- ani_clusters %>%
  left_join(strain_metadata,
            by = c("name" = "accession")) %>%
  #  filter(!is.na(species)) %>%
  group_by(cluster, full_species) %>%
  summarise(n = n()) %>%
  group_by(cluster) %>%
  mutate(percent = n/sum(n) * 100) %>%
  filter(n == max(n))

## Plot network ----
plasmid_ani_network_graph <- plasmid_ani_network %>%
  activate(nodes) %>%
#  left_join(strain_metadata,
#            by = c("name" = "accession")) %>%
#  mutate(label = case_when(full_species %in% "Unknown unknown" ~ "Novel Strain",
#                           genus %in% "Gluconacetobacter" ~ "Outgroup",
#                           .default = NA),
#         full_species = sub("Gluconobacter", "G.", full_species)) %>%
  ggraph(layout = "stress",
         bbox   = 5) + 
  geom_edge_link(mapping = aes(alpha = ANI),
                 show.legend = FALSE) + 
  geom_node_point(mapping = aes(color = AF)) +
  coord_fixed() +
  theme_graph() +
  theme(text = element_text(size = 8)) +
  guides(color = guide_legend(ncol = 2)) 

plasmid_ani_network_graph

ggsave(filename = "ani_network.png",
       plot = ani_network_graph,
       path = figures_dir,
       width = 15,
       height = 15,
       units  = "cm")

# Combine heatmaps with phylogeny --------------------------------------------
tree_with_heatmap <- species_heatmap %>%
  insert_left(core_tree) %>%
  insert_right(assembly_heatmap)

phylogeny_with_heatmaps <- wrap_elements(full = bigscape_heatmap_legend) +
  (core_tree + 
  theme(plot.margin = margin(t = 0, r = 0, b = 0, l = 0)) +
  species_heatmap + 
  theme(plot.margin = margin(t = 0, r = 0, b = 0, l = 0)) +
  ani_cluster_heatmap + 
  theme(plot.margin = margin(t = 0, r = 0, b = 0, l = 0)) +
  bigscape_heatmap +
  theme(plot.margin = margin(t = 0, r = 0, b = 0, l = 0)) +
  species_heatmap_legend +
  plot_layout(nrow   = 1,
              widths = c(0.2, 0.025, 0.025, 1, 0.3))) +
  plot_layout(nrow = 2,
              heights = c(0.1, 1))

phylogeny_with_heatmaps

bigscape_heatmap + bigscape_heatmap_legend
  plot_layout(ncol = 1)

cluster_heatmap <- bigscape_heatmap %>%  
  insert_left(core_tree, width = 0.1) %>%
  insert_right(cluster_heatmap, width = 0.1)

plasmid_heatmap_with_phylogeny <- core_tree + theme(plot.margin = margin(t = 0, r = 0, b = 0, l = 0)) +
  ani_cluster_heatmap + theme(plot.margin = margin(t = 0, r = 0, b = 0, l = 0)) +
  plasmid_heatmap + theme(plot.margin = margin(t = 0, r = 0, b = 0, l = 0)) +
  plot_layout(nrow   = 1,
              widths = c(0.2, 0.025, 1 ))



tree_with_heatmap

ggsave(filename = "core_phylogeny_plasmids.png",
       plot     = plasmid_heatmap_with_phylogeny,
       path     = "./results/figures/",
       width    = 17,
       height   = 17,
       units    = "cm")






