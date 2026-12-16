#  dRep results – Sankey diagram and MAG tables
#  ---------------------------------------------------------------------------
#  Workflow:
#    0. Setup (packages, plot theme, helper functions)
#    1. File paths and loading dRep / CheckM2 tables
#    2. Load GTDB-Tk classifications (from BEFORE dereplication)
#    3. Novelty of each MAG (first unnamed taxonomic rank)
#    4. Build one row per bin (quality, dereplication, occurrence, novelty)
#    5. Sankey diagram
#    6. Table: novel MAGs (unassigned class, order or family)
#    7. Table: redundant bins and the representative that replaced them
#    8. Table: representatives of species shared between samples
#    9. Optional: redundant MAGs with data.table (same result as section 7)
#
#  Output: drep_ggsankey.png + four tables (.csv/.tsv)

# ---- 0. Setup ----------------------------------------------------------------

# Install ggsankey from GitHub (only needed the first time)
#install.packages("remotes")
#remotes::install_github("davidsjoberg/ggsankey")

library(tidyverse)  # data wrangling + ggplot2
library(ggsankey)   # Sankey/alluvial diagrams in ggplot2

# ---- 1. File paths and loading dRep / CheckM2 tables -------------------------

# Folder containing the dRep files (change if you run it locally)
d <- "/projects/students/bio-26-BT-7-6/main/dRep"

qual <- read_csv(file.path(d, "checkm2_for_drep.csv"),        show_col_types = FALSE)  # genome, completeness, contamination
cdb  <- read_csv(file.path(d, "results/data_tables/Cdb.csv"), show_col_types = FALSE)  # which species cluster (95% ANI) each genome belongs to
wdb  <- read_csv(file.path(d, "results/data_tables/Wdb.csv"), show_col_types = FALSE)  # the representative (winner) of each cluster


# ---- 2. Load GTDB-Tk classifications -----------------------------------------

# GTDB-Tk output from BEFORE dereplication, one folder per sample (folders containing gtdbtk.bac120.summary.tsv / gtdbtk.ar53.summary.tsv)
gtdb_dirs <- c(
  H1400 = "/projects/students/bio-26-BT-7-6/main/long_read_results/H1400/classify",
  S000  = "/projects/students/bio-26-BT-7-6/main/long_read_results/S000/classify"
)

# All combinations of sample and summary file, keeping only files that exist (e.g. no archaea file if no archaea were found)
gtdb_files <- tibble(sample = names(gtdb_dirs), dir = gtdb_dirs) %>%
  crossing(file = c("gtdbtk.bac120.summary.tsv", "gtdbtk.ar53.summary.tsv")) %>%
  mutate(path = file.path(dir, file)) %>%
  filter(file.exists(path))
print(gtdb_files$path)   # check that the expected files were found

# Read and combine all summary files: one row per bin with its GTDB classification
gtdb_raw <- gtdb_files %>%
  mutate(data = map(path, ~ read_tsv(.x, col_types = cols(.default = "c")))) %>%
  select(sample, data) %>%
  unnest(data) %>%
  transmute(sample, original = str_remove(user_genome, "\\.fa$"), classification)

# Match the GTDB-Tk results to the renamed dRep genomes using sample + original bin name
gtdb <- qual %>%
  transmute(genome,
            sample   = sample_of(genome),
            original = original_name(genome)) %>%
  inner_join(gtdb_raw, by = c("sample", "original")) %>%
  select(genome, classification)


# ---- 3. Novelty of each MAG --------------------------------------------------

# Novelty = the first taxonomic rank without a name, e.g. "d__Bacteria;p__X;c__Y;o__;f__;g__;s__" -> "Unassigned order"
rank_names <- c("domain", "phylum", "class", "order", "family", "genus", "species")

novelty_of <- function(cl) {
  if (is.na(cl) || str_starts(cl, "Unclassified")) return("Unclassified")
  parts <- str_split(cl, ";")[[1]]
  empty <- which(str_detect(parts, "^[a-z]__$"))   # ranks with only a prefix and no name
  if (length(empty) == 0) return("Known species")
  paste("Unassigned", rank_names[min(empty)])
}

gtdb$novelty <- map_chr(gtdb$classification, novelty_of)


# ---- 4. Build one row per bin ------------------------------------------------

# Which samples each species cluster (95% ANI) occurs in
occurrence <- cdb %>%
  mutate(sample = sample_of(genome)) %>%
  group_by(secondary_cluster) %>%
  summarise(occurrence = case_when(
    n_distinct(sample) == 2  ~ "Shared",
    first(sample) == "H1400" ~ "Only H1400",
    TRUE                     ~ "Only S000"
  ))

# One row per bin with each stage of the Sankey; NA = the flow stops before that stage
df <- qual %>%
  mutate(
    sample  = sample_of(genome),      # bins_1 and bins_2 pooled per sample
    # MIMAG quality: HQ = >90% complete and <5% contamination, MQ = >=50% complete and <10% contamination
    quality = case_when(
      completeness > 90  & contamination < 5  ~ "HQ",
      completeness >= 50 & contamination < 10 ~ "MQ",
      TRUE                                    ~ "LQ"
    ),
    is_rep = genome %in% wdb$genome   # TRUE if the bin was chosen as cluster representative
  ) %>%
  left_join(select(cdb, genome, secondary_cluster), by = "genome") %>%
  left_join(occurrence, by = "secondary_cluster") %>%
  left_join(select(gtdb, genome, novelty), by = "genome") %>%
  mutate(
    # After dRep: representatives keep their quality, other clustered bins are "Redundant", bins not passed to dRep (e.g. LQ) stop here
    after = case_when(
      is_rep                 ~ quality,
      genome %in% cdb$genome ~ "Redundant",
      TRUE                   ~ NA_character_
    ),
    # Occurrence and novelty are only shown for representatives
    occurrence = if_else(is_rep, occurrence, NA_character_),
    novelty    = case_when(
      !is_rep        ~ NA_character_,
      is.na(novelty) ~ "No GTDB-Tk result",
      TRUE           ~ novelty
    )
  )


# ---- 5. Sankey diagram -------------------------------------------------------

# Long format for ggsankey: one row per bin per stage (the new column names become the x-axis labels)
long <- df %>%
  select(`MAGs per sample`   = sample,
         `MAG quality`       = quality,
         `Dereplicated MAGs` = after,
         `Occurrence`        = occurrence,
         `Novelty (GTDB)`    = novelty) %>%
  make_long(everything()) %>%
  filter(!is.na(node))

# Stop the flow where the next stage is NA (otherwise ggsankey draws a flow to nowhere)
long$next_x[is.na(long$next_node)] <- NA

# Display names for the samples in the figure (file names keep S000/H1400)
sample_names <- c("S000"      = "M000",      "H1400"      = "M1400",
                  "Only S000" = "Only M000", "Only H1400" = "Only M1400")
long <- long %>%
  mutate(across(c(node, next_node), ~ recode(as.character(.x), !!!sample_names)))

# Number of bins in each node (also printed below as the numbers behind the plot)
node_counts <- long %>% count(x, node, name = "n")

# Order of the nodes from top to bottom in each column
novelty_levels <- c("Known species", "Unassigned species", "Unassigned genus",
                    "Unassigned family", "Unassigned order", "Unassigned class",
                    "Unassigned phylum", "Unclassified", "No GTDB-Tk result")

node_levels <- c("M000", "M1400",
                 "HQ", "MQ", "LQ", "Redundant",
                 "Only M000", "Shared", "Only M1400",
                 novelty_levels)

# Node labels with counts, e.g. "HQ (42)"; levels are reversed because ggsankey stacks from the bottom
long <- long %>%
  left_join(node_counts, by = c("x", "node")) %>%
  mutate(label     = paste0(node, " (", n, ")"),
         node      = factor(node,      levels = rev(node_levels)),
         next_node = factor(next_node, levels = rev(node_levels)))

# Novelty colours go from light (known species) to dark (most novel)
novelty_colours <- setNames(
  colorRampPalette(c("#EAE5DF", "#D5B981", "#8A7FAD", "#3F3A5E"))(8),
  novelty_levels[1:8]
)

# Node colours based on the peat palette
node_colours <- c(
  "M000"       = "#5081b7",     # slate blue
  "M1400"      = "#C47B8A",     # dusty rose
  "HQ"         = "#82b289",     # sage green
  "MQ"         = "#bcd4bf",     # soft teal
  "LQ"         = "#B5A08A",     # warm stone
  "Redundant"  = "#CFCFCF",
  "Only M000"  = "#5081b7",
  "Shared"     = "#a498c4",     # muted lavender
  "Only M1400" = "#C47B8A",
  novelty_colours,
  "No GTDB-Tk result" = "#FFFFFF"
)

p <- ggplot(long, aes(x = x, next_x = next_x,
                      node = node, next_node = next_node,
                      fill = node, label = label)) +
  geom_sankey(flow.alpha = 0.6, node.color = "grey30", width = 0.12) +
  geom_sankey_label(size = 4.5, colour = "black", fill = "white",
                    family = "Times New Roman") +
  scale_fill_manual(values = node_colours) +
  labs(x = NULL, y = NULL) +
  theme_all_you_can_peat() +
  theme(
    legend.position  = "none",            # nodes are labelled directly
    axis.text.y      = element_blank(),   # no y-axis in a Sankey
    axis.line        = element_blank(),
    axis.ticks       = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

print(p)

# Numbers behind the plot
print(node_counts, n = Inf)

ggsave("drep_ggsankey.png", plot = p, width = 14, height = 8, dpi = 300)


# ---- 6. Table: novel MAGs ----------------------------------------------------

# Dereplicated MAGs with an unassigned class, order or family, i.e. potentially novel lineages

# All bins in each species cluster (shows every bin the species was found in)
members <- cdb %>%
  group_by(secondary_cluster) %>%
  summarise(n_bins_in_cluster = n(),
            cluster_members   = paste(genome, collapse = "; "))

novel_tbl <- df %>%
  filter(is_rep, novelty %in% c("Unassigned class", "Unassigned order", "Unassigned family")) %>%
  left_join(select(gtdb, genome, classification), by = "genome") %>%
  left_join(members, by = "secondary_cluster") %>%
  mutate(
    sample       = display_sample(sample),
    occurrence   = recode(occurrence, "Only S000" = "Only D000", "Only H1400" = "Only D1400"),
    bin_set      = str_extract(genome, "bins_[12]"),
    original_bin = original_name(genome),
    # Lowest rank that does have a name, e.g. "c__Bryobacteria"
    lowest_assigned = map_chr(classification, function(cl) {
      parts <- str_split(cl, ";")[[1]]
      tail(parts[!str_detect(parts, "^[a-z]__$")], 1)
    }),
    novelty = factor(novelty, levels = c("Unassigned class", "Unassigned order", "Unassigned family"))
  ) %>%
  select(novelty, lowest_assigned, sample, bin_set, original_bin, quality,
         completeness, contamination, occurrence, n_bins_in_cluster,
         classification, cluster_members, drep_genome = genome) %>%
  arrange(novelty, lowest_assigned)

print(novel_tbl %>% select(novelty, lowest_assigned, sample, bin_set, original_bin,
                           quality, completeness, contamination, occurrence),
      n = Inf, width = Inf)

# Quick overview: how many per novelty level and sample
print(novel_tbl %>% count(novelty, sample))

write_csv(novel_tbl, "novel_class_order_family_MAGs.csv")


# ---- 7. Table: redundant bins and their representative -----------------------

# Ndb = pairwise ANI comparisons from dRep (fastANI)
ndb <- read_csv(file.path(d, "results/data_tables/Ndb.csv"), show_col_types = FALSE)
names(ndb)[names(ndb) == "querry"] <- "query"                  # dRep spells it "querry"
ndb <- ndb %>% select(reference, query, ani, any_of("alignment_coverage"))

# Representative of each cluster, with its quality
reps <- wdb %>%
  select(secondary_cluster = cluster, representative = genome) %>%
  left_join(select(df, genome, quality, completeness, contamination),
            by = c("representative" = "genome")) %>%
  rename(rep_quality       = quality,
         rep_completeness  = completeness,
         rep_contamination = contamination)

# Bins that were clustered but not chosen, with the representative that replaced them and the ANI between them
redundant_tbl <- df %>%
  filter(genome %in% cdb$genome, !is_rep) %>%
  select(genome, sample, quality, completeness, contamination, secondary_cluster) %>%
  left_join(reps, by = "secondary_cluster") %>%
  left_join(ndb, by = c("genome" = "query", "representative" = "reference")) %>%
  mutate(
    sample       = display_sample(sample),
    bin_set      = str_extract(genome, "bins_[12]"),
    original_bin = original_name(genome),
    rep_sample   = display_sample(sample_of(representative)),
    rep_bin_set  = str_extract(representative, "bins_[12]"),
    rep_original = original_name(representative),
    same_sample  = sample == rep_sample,           # replaced by a bin from the same sample?
    ani_to_rep   = round(ani * 100, 2)             # ANI in %
  ) %>%
  select(secondary_cluster, sample, bin_set, original_bin, quality, completeness, contamination,
         rep_sample, rep_bin_set, rep_original, rep_quality, rep_completeness, rep_contamination,
         ani_to_rep, any_of("alignment_coverage"), same_sample,
         redundant_genome = genome, representative) %>%
  arrange(secondary_cluster)

print(redundant_tbl %>% select(secondary_cluster, sample, bin_set, original_bin, quality,
                               rep_sample, rep_original, rep_quality, ani_to_rep),
      n = Inf, width = Inf)

# Overview: redundant bins per sample, and whether they were replaced by a bin from the same sample or from the other sample
print(redundant_tbl %>% count(sample, replaced_by = if_else(same_sample, "same sample", "other sample")))

# Number of bins replaced by a bin from the other sample, and how many clusters they belong to
redundant_tbl %>%
  filter(!same_sample) %>%
  summarise(other_sample_bins   = n(),
            shared_clusters_hit = n_distinct(secondary_cluster))

write_csv(redundant_tbl, "redundant_bins.csv")


# ---- 8. Table: representatives of shared species -----------------------------

# Representative MAGs of species clusters found in both samples
shared_genomes <- df %>%
  filter(is_rep, occurrence == "Shared") %>%
  mutate(
    sample       = display_sample(sample),
    original_bin = original_name(genome),
    bin_set      = str_extract(genome, "bins_[12]")
  ) %>%
  select(genome, sample, bin_set, original_bin,
         secondary_cluster, quality, completeness, contamination)

print(shared_genomes, n = Inf)
write_csv(shared_genomes, "shared_representative_genomes.csv")

