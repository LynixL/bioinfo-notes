# ==============================================================================
# 13_tables_supplementary.R -- Tables S2, S3, S4, S5
# ------------------------------------------------------------------------------
# Table S2: per-sample sequencing statistics (reads, bases, average length).
# Table S3: alpha-diversity indices (from taxonomic_alpha_diversity.xlsx).
# Table S4: relative abundance (%) of dominant phyla per sample.
# Table S5: relative abundance (%) of dominant classes per sample.
# Input : ../data/otu_table_annotated_by_taxonomy.xlsx, ../data/otus.fa,
#         ../data/taxonomic_alpha_diversity.xlsx, ../data/metadata.csv
# Output: ../output/TableS2_sequencing.csv, ../output/TableS3_alpha.csv,
#         ../output/TableS4_phylum.csv, ../output/TableS5_class.csv
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Biostrings)
  library(readxl)
  library(dplyr)
})

data_dir <- "data"
out_dir  <- "output"
dir.create(out_dir, showWarnings = FALSE)

meta <- read.csv(file.path(data_dir, "metadata.csv"), stringsAsFactors = FALSE)

# ---- Table S1: geographical and habitat information ----
tabS1 <- data.frame(
  SAMPLE_ID = meta$SAMPLE_ID,
  Location = meta$Location,
  Latitude_N = meta$Latitude,
  Longitude_E = meta$Longitude,
  Dominant_species = meta$Species,
  Compartment = meta$Compartment,
  stringsAsFactors = FALSE)
write.csv(tabS1, file.path(out_dir, "TableS1_samples.csv"), row.names = FALSE)

# ---- read OTU table + filter contaminants ----
raw <- read_excel(file.path(data_dir, "otu_table_annotated_by_taxonomy.xlsx"), sheet = 1)
tax_cols <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
tax_idx  <- which(colnames(raw) %in% tax_cols)
abund <- raw[, -tax_idx]
otu <- as.data.frame(abund)
rownames(otu) <- otu[[1]]; otu <- otu[, -1, drop = FALSE]
otu[] <- lapply(otu, as.numeric); otu[is.na(otu)] <- 0
tax <- as.data.frame(raw[, tax_idx]); rownames(tax) <- raw[[1]]
keep <- !is.na(tax$Kingdom) & tax$Kingdom == "Bacteria"
bad  <- "Chloroplast|Mitochondria|Streptophyta|Eukaryota|Rickettsiales|Mitochondrial"
for (col in intersect(tax_cols, colnames(tax))) keep <- keep & !grepl(bad, tax[[col]], ignore.case = TRUE)
otu <- otu[keep, , drop = FALSE]; otu <- otu[rowSums(otu) > 0, , drop = FALSE]
tax <- tax[rownames(otu), , drop = FALSE]

# ---- Table S2: sequencing statistics ----
seqs <- readDNAStringSet(file.path(data_dir, "otus.fa"), format = "fasta")
asv_len <- data.frame(OTU_ID = names(seqs), Length = width(seqs))

sample_reads <- colSums(otu)
common_asv <- intersect(asv_len$OTU_ID, rownames(otu))
otu_mat <- as.matrix(otu[common_asv, , drop = FALSE])
asv_len2 <- asv_len[match(common_asv, asv_len$OTU_ID), ]
bases <- colSums(otu_mat * asv_len2$Length, na.rm = TRUE)

tabS2 <- data.frame(
  SAMPLE_ID = names(sample_reads),
  Sequences = as.numeric(sample_reads),
  Bases_bp = as.numeric(bases),
  Average_length_bp = round(bases / sample_reads, 2),
  stringsAsFactors = FALSE)
tabS2 <- tabS2[match(meta$SAMPLE_ID, tabS2$SAMPLE_ID), ]
write.csv(tabS2, file.path(out_dir, "TableS2_sequencing.csv"), row.names = FALSE)

total_reads <- sum(tabS2$Sequences); mean_reads <- mean(tabS2$Sequences); sd_reads <- sd(tabS2$Sequences)
cat(sprintf("Table S2: %d samples, %s total reads, %.0f +/- %.0f (mean +/- sd)\n",
            nrow(tabS2), format(total_reads, big.mark = ","), mean_reads, sd_reads))

# ---- Table S3: alpha diversity ----
alpha <- read_excel(file.path(data_dir, "taxonomic_alpha_diversity.xlsx"))
colnames(alpha)[1] <- "SAMPLE_ID"
keep_cols <- c("SAMPLE_ID", "shannon", "Hill_num", "SR", "richness",
               "pielou", "S.obs", "S.chao1")
keep_cols <- intersect(keep_cols, colnames(alpha))
tabS3 <- alpha[, keep_cols]
tabS3 <- tabS3[match(meta$SAMPLE_ID, tabS3$SAMPLE_ID), ]
write.csv(tabS3, file.path(out_dir, "TableS3_alpha.csv"), row.names = FALSE)

# ---- Tables S4 (phylum) / S5 (class): relative abundance (%) per sample ----
rel <- sweep(otu, 2, colSums(otu), "/") * 100

summarize_tax <- function(level) {
  labs <- tax[[level]]
  labs[is.na(labs) | labs == "" | labs == "unassigned"] <- "Unassigned"
  agg <- rowsum(as.matrix(rel), group = labs)
  agg <- agg[, meta$SAMPLE_ID, drop = FALSE]
  t(agg)  # sample x taxon
}

phy  <- summarize_tax("Phylum")
cls  <- summarize_tax("Class")

# order taxa by mean abundance (descending)
phy <- phy[, order(colMeans(phy), decreasing = TRUE), drop = FALSE]
cls <- cls[, order(colMeans(cls), decreasing = TRUE), drop = FALSE]

tabS4 <- data.frame(SAMPLE_ID = rownames(phy), round(phy, 3), check.names = FALSE)
tabS5 <- data.frame(SAMPLE_ID = rownames(cls), round(cls, 3), check.names = FALSE)
write.csv(tabS4, file.path(out_dir, "TableS4_phylum.csv"), row.names = FALSE)
write.csv(tabS5, file.path(out_dir, "TableS5_class.csv"), row.names = FALSE)

cat("Done: TableS2 / TableS3 / TableS4 / TableS5\n")
cat("\nTop phyla (mean %):\n")
print(round(sort(colMeans(phy), decreasing = TRUE)[1:10], 2))
