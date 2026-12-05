# ==============================================================================
# 11_table1_table2_multivariate.R -- Tables 1 & 2: ANOSIM / MRPP / adonis2
# ------------------------------------------------------------------------------
# Non-parametric multivariate tests of community dissimilarity across the three
# grouping factors (compartment, location, species).
#   Table 1 = taxonomic (ASV) Bray-Curtis distances
#   Table 2 = functional (MetaCyc pathway) Bray-Curtis distances
# For each factor, three statistics are reported: ANOSIM R, MRPP delta, adonis2 R2.
# Input : ../data/otu_table_annotated_by_taxonomy.xlsx (Table 1)
#         ../data/path_abun_unstrat.tsv                   (Table 2)
#         ../data/metadata.csv
# Output: ../output/Table1_taxonomic_multivariate.csv
#         ../output/Table2_functional_multivariate.csv
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({ library(vegan); library(readxl) })

data_dir <- "data"
out_dir  <- "output"
dir.create(out_dir, showWarnings = FALSE)

meta <- read.csv(file.path(data_dir, "metadata.csv"), stringsAsFactors = FALSE)
meta$Compartment <- factor(meta$Compartment)
meta$Species     <- factor(meta$Species)
meta$Location    <- factor(meta$Location)

factors <- c("Compartment", "Species", "Location")

run_multivariate <- function(rel_mat, meta, factors, seed = 20261126) {
  rel_mat <- rel_mat[, meta$SAMPLE_ID, drop = FALSE]
  dist_mat <- vegdist(t(rel_mat), method = "bray")
  set.seed(seed)
  res <- lapply(factors, function(f) {
    a <- anosim(dist_mat, meta[[f]], permutations = 9999)
    m <- mrpp(dist_mat, grouping = meta[[f]], permutations = 9999)
    ad <- adonis2(dist_mat ~ meta[[f]], permutations = 999)
    data.frame(
      Factor       = f,
      ANOSIM_R     = round(a$statistic, 4),
      ANOSIM_P     = a$signif,
      MRPP_Delta   = round(m$delta, 1),
      MRPP_P       = m$Pvalue,
      Adonis_R2    = round(ad[1, "R2"], 5),
      Adonis_P     = ad[1, "Pr(>F)"],
      stringsAsFactors = FALSE)
  })
  do.call(rbind, res)
}

# ---- Table 1: taxonomic (ASV) ----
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
# Taxonomic Table 1 uses raw ASV counts for Bray-Curtis (matching the manuscript;
# relative-abundance scaling would change the denominator and shift all statistics).
tab1 <- run_multivariate(otu, meta, factors)
write.csv(tab1, file.path(out_dir, "Table1_taxonomic_multivariate.csv"), row.names = FALSE)
cat("== Table 1 (taxonomic) ==\n"); print(tab1, row.names = FALSE)

# ---- Table 2: functional (MetaCyc pathways) ----
pw_raw <- as.matrix(read.delim(file.path(data_dir, "path_abun_unstrat.tsv"),
                               row.names = 1, check.names = FALSE))
pw_raw <- pw_raw[, meta$SAMPLE_ID, drop = FALSE]
rel_fun <- sweep(pw_raw, 2, colSums(pw_raw), "/")

tab2 <- run_multivariate(rel_fun, meta, factors)
write.csv(tab2, file.path(out_dir, "Table2_functional_multivariate.csv"), row.names = FALSE)
cat("\n== Table 2 (functional) ==\n"); print(tab2, row.names = FALSE)

cat("\nDone: Table1_taxonomic_multivariate.csv / Table2_functional_multivariate.csv\n")
