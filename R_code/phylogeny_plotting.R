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


# Options ----
ani_file               <- "./results/full/skani/skani_ani_af_table.tsv"
treefile               <- "./results/full/iqtree_results/core_genome_tree.treefile"
bigscape_dir           <- "./results/full/bigscape/"
samplesheet_file       <- "./raw_data/sample_sheet_full.csv"

A4_width  <- 21 - 2.54 - 2.54
A4_height <- 29.7 - 2.54 - 2.54
 
figures_dir <- "./results/full/figures/"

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
  left_join(ani_clusters,
            by = c("label" = "name")) %>%
  as.treedata() #%>%
 # drop.tip(tip = "GCF_000021325.1")

#View(as_tibble(core_treedata))

### Plot 
### NB simplest solution to breaking axis is to crop manually afterwards
### TODO add branch support values etc
core_tree <- ggtree(tr = core_treedata,
                    layout = "rect",
                    x      = "length") +
  #  geom_tippoint(mapping = aes(color = full_species),
  #                show.legend = FALSE) +
  geom_tiplab(align = TRUE,
              linetype = "dashed",
              mapping = aes(color = cluster),
              show.legend = FALSE) +
  scale_color_manual(values = cluster_pallet) +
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
              transmute(genome_A = pmax(ref_accession, query_accession),
                        genome_B = pmin(ref_accession, query_accession),
                        ANI      = ANI),
            by = c("genome_A", "genome_B"))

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
                     breaks = c(seq(75, 100, 5), species_cutoff)) +
  scale_y_continuous(expand = c(0, 0)) +
  coord_cartesian(xlim = c(75, 100.1),
                  ylim = c(0, 400)) +
  theme_bw() +
  theme(text = element_text(size = 8))

ani_distribution

ggsave(filename = "ani_distribution.png",
       plot     = ani_distribution,
       path     = "./results/figures/",
       width    = A4_width,
       height   = A4_height/4,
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
       width = A4_width,
       height = A4_width,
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
  scale_fill_manual(values = cluster_pallet,
                    labels = cluster_label,
                    name   = "Species Cluster") +
  theme(axis.text.y = element_blank(),
        axis.title = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_text(angle = 90,
                                   vjust = 0.5),
        panel.background = element_blank(),
        text = element_text(size = 8)) +
  guides(fill = guide_legend(ncol = 1))

# BGC analysis -----------------------------------------------------------------
## Load data -------------------------------------------------------------------
bigscape_files <- list.files(path = bigscape_dir,
                             pattern = "clustering.*.tsv",
                             recursive = TRUE,
                             full.names = TRUE)

antismash_annotations <- read.delim(file = "./results/full/bigscape/output_files/2026-12-08_14-01-45_c0.3/record_annotations.tsv") %>%
  select(Record, Record_Number, Class)

bigscape_data <- lapply(X = bigscape_files,
                        FUN = delim_read,
                        sep = "\t") %>%
  bind_rows() %>%
  mutate(accession = sub("_[0-9]+\\.region.*$", "", Record)) %>%
  left_join(bigscape_annotations,
            by = c("Record", "Record_Number"))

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
  group_by(accession, Category, Family, Family_annotation) %>%
  summarise(n = n(),
            .groups = "drop")

## Cluster heatmap
bgc_distance_matrix <- dist(x = bigscape_heatmap_data %>%
                              select(-c(Category, Family_annotation)) %>%
                              pivot_wider(values_from = n,
                                          names_from  = accession,
                                          values_fill = 0) %>%
                              column_to_rownames(var = "Family"),
                            method = "binary")

bgc_clustering <- hclust(d = bgc_distance_matrix,
                         method = "average")

bgc_order <- bgc_clustering$labels[bgc_clustering$order]

# try with seriation
library(seriation)

bgc_seriation <- seriate(bgc_distance_matrix,
                         method = "OLO",
                         control = list(method = "average"))

bgc_order_seriate <- unique(bigscape_heatmap_data$Family)[get_order(bgc_seriation)]


bigscape_heatmap <- ggplot(data = bigscape_heatmap_data %>%
                             mutate(Family = factor(Family, levels = bgc_order_seriate),
                                    accession    = factor(accession, levels = phylogeny_order)), 
                           mapping = aes(x = Family,
                                         y = accession ,
                                         fill = Family_annotation)) +
  geom_tile(show.legend = TRUE) +
  scale_y_discrete(position = "right") +
  scale_fill_discrete(name     = "BGC Type") +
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


tree_with_heatmap

ggsave(filename = "core_phylogeny_clusters.png",
       plot     = tree_with_heatmap,
       path     = "./results/figures/",
       width    = 21 - 2.54 *2,
       height   = 29.74 - 2.54 *2,
       units    = "cm")






