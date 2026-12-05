# ==============================================================================
# 09_figs1_rarefaction.R -- Figure S1: species accumulation / rarefaction curves
# ------------------------------------------------------------------------------
# Rarefaction curves per sample (no grouping), showing sequencing depth sufficiency.
# The manuscript reports that OTU counts increase by < 5.4% (median 2.8%) over the
# final 10% of sequencing depth -- reproduced here.
# Input : ../data/otu_table_annotated_by_taxonomy.xlsx  (OTU x sample counts + taxonomy)
# Output: ../output/FigS1_rarefaction.tiff, ../output/FigS1_rarefaction_data.csv
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(readxl)
  library(vegan)
  library(ggplot2)
  library(dplyr)
})

data_dir <- "data"
out_dir  <- "output"
dir.create(out_dir, showWarnings = FALSE)

# ---- 1. read OTU abundance table (first column = OTU ID, then samples, then taxonomy) ----
raw <- read_excel(file.path(data_dir, "otu_table_annotated_by_taxonomy.xlsx"), sheet = 1)

tax_cols <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
tax_idx  <- which(colnames(raw) %in% tax_cols)
abund    <- raw[, -tax_idx]

otu <- as.data.frame(abund)
rownames(otu) <- otu[[1]]            # first column = OTU ID
otu <- otu[, -1, drop = FALSE]
otu[] <- lapply(otu, as.numeric)
otu[is.na(otu)] <- 0

# filter contaminant sequences (chloroplast / mitochondria / non-bacterial)
tax <- as.data.frame(raw[, tax_idx])
rownames(tax) <- raw[[1]]
keep <- !is.na(tax$Kingdom) & tax$Kingdom == "Bacteria"
bad  <- "Chloroplast|Mitochondria|Streptophyta|Eukaryota|Rickettsiales|Mitochondrial"
for (col in intersect(tax_cols, colnames(tax))) {
  keep <- keep & !grepl(bad, tax[[col]], ignore.case = TRUE)
}
otu <- otu[keep, , drop = FALSE]
otu <- otu[rowSums(otu) > 0, , drop = FALSE]

cat("OTU table:", nrow(otu), "OTUs x", ncol(otu), "samples\n")

# ---- 2. transpose: rows = samples, cols = OTUs ----
otu_t <- t(otu)
otu_t[is.na(otu_t)] <- 0
sample_depth <- rowSums(otu_t)
cat("Sequencing depth range:", min(sample_depth), "-", max(sample_depth), "\n")

# ---- 3. rarefaction via analytical rarefaction (Hurlbert 1971) ----
set.seed(123)
min_depth <- min(sample_depth)
steps <- seq(0, min_depth, by = 500)
if (tail(steps, 1) < min_depth) steps <- c(steps, min_depth)

rare_df <- data.frame()
for (s in rownames(otu_t)) {
  vec   <- otu_t[s, ]
  vec   <- vec[vec > 0]
  total <- sum(vec)
  p     <- vec / total
  for (d in steps) {
    n_otu <- if (d == 0) 0 else sum(1 - (1 - p)^d)
    rare_df <- rbind(rare_df, data.frame(Sample = s, Reads = d, OTUs = n_otu))
  }
}

# ---- 4. plot ----
p <- ggplot(rare_df, aes(x = Reads, y = OTUs, group = Sample)) +
  geom_line(color = "grey40", linewidth = 0.4) +
  labs(x = "Number of reads", y = "Number of OTUs") +
  theme_bw(base_size = 14) +
  theme(
    axis.text  = element_text(color = "black"),
    axis.title = element_text(face = "bold"),
    panel.grid = element_blank(),
    legend.position = "none"
  )

ggsave(file.path(out_dir, "FigS1_rarefaction.tiff"), p,
       width = 7, height = 5, dpi = 300, compression = "lzw")

# ---- 5. saturation check: OTU increase over the final 10% of depth ----
tail_df <- rare_df %>%
  group_by(Sample) %>%
  filter(Reads >= 0.9 * max(Reads)) %>%
  summarise(
    otu_at_90  = min(OTUs),
    otu_at_100 = max(OTUs),
    increase_pct = (otu_at_100 - otu_at_90) / otu_at_100 * 100,
    .groups = "drop"
  )

cat("\nOTU increase in last 10% of sequencing depth:\n")
print(summary(tail_df$increase_pct))

write.csv(rare_df, file.path(out_dir, "FigS1_rarefaction_data.csv"), row.names = FALSE)
cat("Done: FigS1_rarefaction.tiff / FigS1_rarefaction_data.csv\n")
