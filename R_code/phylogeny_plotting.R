# Analysis of gluconobacter genomes ----
# - Make ANI network graph
# - split into species groups
# - map groups to phylogenetic tree

# Dependencies ----
library(tidyverse)
library(treedataverse)  # phylogenetic tree plotting
library(aplot)          # helpers for phylogenetic plotting
library(tidygraph)      # Network plot
library(ggraph)         # Network plotting, tidygraph companion

# Options ----
ani_file               <- "./results/skani_results/skani_ani_matrix.tsv"
treefile               <- "./results/iqtree_results/core_genom_tree.treefile"
ncbi_metadata_file     <- "./raw_data/genomes/NCBI_gluconobacter/gluconobacter_metadata.tsv"
outgroup_metadata_file <- "./raw_data/genomes/outgroup/outgroup_metadata.tsv"
unknown_metadata_file  <- "./raw_data/genomes/unknown_genome/unknown_metadata.tsv"

# Compile metadata ----
## Load data
ncbi_metadata     <- read.delim(ncbi_metadata_file)
outgroup_metadata <- read.delim(outgroup_metadata_file)
unknown_metadata  <- read.delim(unknown_metadata_file)

## Compile together
strain_metadata <- bind_rows(ncbi_metadata, outgroup_metadata, unknown_metadata) %>%
  mutate(Organism.Name = sub("uncultured ", "", Organism.Name),
         full_species = sub("^(\\S+\\s+\\S+).*", "\\1", Organism.Name)) %>%
  separate_wider_delim(cols = full_species,
                       names = c("genus", "species"),
                       delim = " ",
                       too_few = "align_start",
                       cols_remove = FALSE) %>%
  mutate(species = case_when(is.na(species) ~ "MB",
                             species == "sp." ~ NA,
                             .default = species))

metadata_summary <- strain_metadata %>%
  group_by(genus, species) %>%
  summarise(n = n())

# ANI analysis ----
## Load data ----
raw_ani <- read.delim(file = ani_file,
                      sep  = "\t",
                      skip = 1,
                      header = FALSE) %>%
  mutate(V1 = sub(".fna$", "", V1),
         V1 = sub("^./", "", V1))

genomes <- raw_ani[, "V1"]

colnames(raw_ani) <- c("genome", genomes)

ani_long_format <- raw_ani %>%
  mutate(genome = sub("^([^_]*_[^_]*)_.*$", "\\1", genome)) %>%
  pivot_longer(cols = -genome,
               names_to = "genome_2",
               values_to = "ANI") %>%
  rename(genome_1 = genome) %>%
  mutate(ANI = case_when(ANI == 0.00 ~ NA,
                         .default = ANI)) %>%
  filter(genome_1 != genome_2)

## Plot ANI distribution ----
### Find species cutoff ----
species_cutoff <- ani_long_format %>%
  filter(ANI <= 95 &
         ANI >= 90) %>%
  group_by(ANI) %>%
  summarise(n = n()) %>%
  arrange(desc(ANI))

species_cutoff <- 92.05

### Plot ----
ani_distribution <- ggplot(data = ani_long_format,
                           mapping = aes(x = ANI)) +
  geom_histogram(binwidth = 0.05) +
  geom_vline(xintercept = species_cutoff) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  coord_cartesian(xlim = c(79, 100.1),
                  ylim = c(0, 300)) +
  theme_bw()

ani_distribution

## Derive clusters ----
ani_clusters <- ani_network %>%
  activate(nodes) %>%
  mutate(cluster = group_components()) %>%
  as_tibble()

## TODO finish this after I have mapped the cluster to the phylgoeny to see if they make any sense
cluster_identity <- ani_clusters %>%
  left_join(strain_metadata,
            by = c("name" = "Assembly.Accession")) %>%
  filter(!is.na(species)) %>%
  group_by(cluster, full_species) %>%
  summarise(n = n())

## Plot network ----
ani_network <-  as_tbl_graph(ani_long_format %>%
                               filter(ANI >= species_cutoff) %>%
                               filter(!is.na(ANI)),
                             directed = FALSE) 

ani_network_graph <- ani_network %>%
  activate(nodes) %>%
  left_join(strain_metadata,
            by = c("name" = "Assembly.Accession")) %>%
  mutate(label = case_when(species %in% "MB" ~ "Novel Strain",
                           genus %in% "Gluconacetobacter" ~ "Outgroup",
                           .default = NA)) %>%
  ggraph(layout = "stress",
         bbox   = 10) + 
  geom_edge_link(mapping = aes(alpha = ANI)) + 
  geom_node_point(mapping = aes(color = species)) +
  geom_node_text(mapping = aes(label  = label,
                               color = species,
                               filter = label %in% "Novel Strain"),
                 show.legend        = FALSE,
                 repel              = TRUE,
                 box.padding        = unit(0.5, "lines"),
                 point.padding      = unit(10, "lines"),
                 min.segment.length = 0,
                 nudge_y = 1,
                 segment.color = "black",
                 segment.size = 1,
                 force = 0,
                 force_pull = 0) +
  geom_node_text(mapping = aes(label  = label,
                               color = species,
                               filter = label %in% "Outgroup"),
                 show.legend        = FALSE,
                 repel              = TRUE,
                 box.padding        = unit(0.5, "lines"),
                 point.padding      = unit(10, "lines"),
                 min.segment.length = 0,
                 nudge_y = -0.5,
                 segment.color = "black",
                 segment.size = 1,
                 force = 0,
                 force_pull = 0) +
  coord_fixed() +
  theme_graph()

ani_network_graph

# Plot phylogeny ----











