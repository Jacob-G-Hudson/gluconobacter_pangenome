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


# Options ----
ani_file               <- "./results/full/skani/skani_ani_af_table.tsv"
treefile               <- "./results/full/iqtree_results/core_genome_tree.treefile"
bigscape_dir           <- "./results/full/bigscape/"
samplesheet_file       <- "./raw_data/sample_sheet_full.csv"

A4_width  <- 21 - 2.54 - 2.54
A4_height <- 29.7 - 2.54 - 2.54
 
figures_dir <- "./results/full/figures"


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
          file = "./results/figures/strain_summaries.csv",
          row.names = FALSE,
          quote = FALSE)

## Make colour pallette
species_palette <- c("#4477AA", "#EE6677", "#228833", "#CCBB44",
                     "#66CCEE", "#AA3377", "#EE8866", "#999933",
                     "#332288", "#44AA99", "#882255", "#88CCEE",
                     "#117733", "#DDCC77", "#CC6677", "#AA4499",
                     "#669933", "#661100", "#888888", "#252525")

names(species_palette) <- sub("Gluconobacter", "G.", unique(strain_metadata$full_species))


# ANI analysis ----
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

## Rename my data from skani
ani_values <- raw_ani %>%
  select(query_accession,
         ref_accession,
         ANI,
         Align_fraction_ref,
         Align_fraction_query) %>%
  rename(ref_align_query = Align_fraction_ref,
         query_align_ref = Align_fraction_query)

## Make values symetrical 
ani_symmetric <- bind_rows(ani_values,
                           ani_values %>%
                             rename(query_accession = ref_accession,
                                    ref_accession   = query_accession,
                                    query_align_ref = ref_align_query,
                                    ref_align_query = query_align_ref)) %>%
  distinct(query_accession,
           ref_accession,
           .keep_all = TRUE)

## Include all possible genome comparisons
ani_complete <- expand_grid(query_accession = unique(strain_metadata$accession),
                            ref_accession   = unique(strain_metadata$accession)) %>%
  filter(query_accession != ref_accession) %>%
  left_join(ani_symmetric,
            by = c("query_accession",
                   "ref_accession"))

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
ani_distribution <- ggplot(data = ani_complete,
                           mapping = aes(x = ANI)) +
  geom_histogram(binwidth = 0.05) +
  geom_vline(xintercept = species_cutoff,
             linetype = "dashed") +
  scale_x_continuous(expand = c(0, 0),
                     breaks = c(seq(75, 100, 5), species_cutoff)) +
  scale_y_continuous(expand = c(0, 0)) +
  coord_cartesian(xlim = c(75, 100.1),
                  ylim = c(0, 700)) +
  theme_bw() +
  theme(text = element_text(size = 8))

ani_distribution

ani_distribution_raw <- ggplot(data = raw_ani,
                               mapping = aes(x = ANI)) +
  geom_histogram(binwidth = 0.05) +
  geom_vline(xintercept = species_cutoff,
             linetype = "dashed") +
  scale_x_continuous(expand = c(0, 0),
                     breaks = c(seq(75, 100, 5), species_cutoff)) +
  scale_y_continuous(expand = c(0, 0)) +
  coord_cartesian(xlim = c(75, 100.1),
                  ylim = c(0, 700)) +
  theme_bw() +
  theme(text = element_text(size = 8))

ggsave(filename = "ani_distribution.png",
       plot     = ani_distribution,
       path     = "./results/figures/",
       width    = A4_width,
       height   = A4_height/4,
       units    = "cm")

## Make network ----
ani_network <-  as_tbl_graph(ani_long_format %>%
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

cluster_identity <- ani_clusters %>%
  left_join(strain_metadata,
            by = c("name" = "Assembly.Accession")) %>%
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
            by = c("name" = "Assembly.Accession")) %>%
  mutate(label = case_when(species %in% "MB" ~ "Novel Strain",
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

# Plot phylogeny ----
## Load tree ----
raw_core_tree <- read.newick(file = treefile)

### Add metadata
core_treedata <- raw_core_tree %>%
  root(outgroup = "GCF_000021325.1",
       resolve.root = TRUE) %>%
  as_tibble() %>%
  left_join(strain_metadata,
            by = c("label" = "Assembly.Accession")) %>%
  left_join(ani_clusters,
            by = c("label" = "name")) %>%
  as.treedata() %>%
  drop.tip(tip = "GCF_000021325.1")

View(as_tibble(core_treedata))

## Plot Tree ---
heatmap_data <- ani_clusters %>% 
  left_join(strain_metadata,
            by = c("name" = "Assembly.Accession")) %>%
  select(name, cluster, full_species, Assembly.Level) %>%
  pivot_longer(cols = -name,
               values_to = "value",
               names_to  = "metric")


### Make heat map of species in metadata 
species_heatmap <- ggplot(data = heatmap_data %>%
                            filter(metric == "full_species") %>%
                            mutate(value = sub("Gluconobacter", "G.", value),
                                   value = case_when(value == "G. sp." ~ NA,
                                                     .default = value)), 
                          mapping = aes(x = metric,
                                        y = name,
                                        fill = value)) +
  geom_tile(show.legend = TRUE) +
  scale_y_discrete(position = "right") +
  scale_fill_manual(values = species_palette,
                    na.value = "white",
                    name     = "Reported Species") +
  theme(axis.text.y = element_blank(),
        axis.title = element_blank(),
        axis.ticks.y = element_blank(),
        panel.background = element_blank(),
        text = element_text(size = 8)) +
  guides(fill = guide_legend(ncol = 1))

### Make heat map of cluster allocations
cluster_info <- cluster_identity %>%
  mutate(full_species = sub("Gluconobacter", "G.", full_species),
         species_colour = species_palette[full_species],
         cluster_colour = lighten(species_colour, amount = 0.4))

cluster_pallet <- setNames(cluster_info$cluster_colour,
                           cluster_info$cluster)

cluster_label <-  setNames(cluster_info$full_species,
                           cluster_info$cluster)

cluster_heatmap <- ggplot(data = heatmap_data %>%
                            filter(metric == "cluster") %>%
                            mutate(value = factor(value, levels = order(as.numeric(value)))), 
                          mapping = aes(x = metric,
                                        y = name,
                                        fill = value)) +
  geom_tile(show.legend = FALSE) +
  scale_y_discrete(position = "right") +
  scale_fill_manual(values = cluster_pallet,
                    labels = cluster_label,
                    name   = "Species Cluster") +
  theme(axis.text.y = element_blank(),
        axis.title = element_blank(),
        axis.ticks.y = element_blank(),
        panel.background = element_blank(),
        text = element_text(size = 8)) +
  guides(fill = guide_legend(ncol = 1))


### Make heatmap of assembly status
assembly_palette <- c("Complete Genome" = "#252525",
                      "Chromosome"      = "#737373",
                      "Scaffold"        = "#BDBDBD",
                      "Contig"          = "#E5E5E5")

assembly_heatmap <- ggplot(data = heatmap_data %>%
                            filter(metric == "Assembly.Level") %>%
                            mutate(value = sub("Gluconobacter", "G.", value),
                                   value = case_when(value == "G. sp." ~ NA,
                                                     .default = value),
                                   value = factor(value, levels = c("Complete Genome",
                                                                    "Chromosome",
                                                                    "Scaffold",
                                                                    "Contig"))), 
                          mapping = aes(x = metric,
                                        y = name,
                                        fill = value)) +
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


### Plot Tree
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
  theme_tree2()

tree_with_heatmap <- species_heatmap %>%
  insert_left(core_tree, width = 10) %>%
  insert_right(cluster_heatmap) %>%
  insert_right(assembly_heatmap)


tree_with_heatmap

ggsave(filename = "core_phylogeny_clusters.png",
       plot     = tree_with_heatmap,
       path     = "./results/figures/",
       width    = 21 - 2.54 *2,
       height   = 29.74 - 2.54 *2,
       units    = "cm")
