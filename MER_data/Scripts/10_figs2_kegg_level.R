# ==============================================================================
# 10_figs2_kegg_level.R -- Figure S2 + Tables S7/S8: KEGG level-1/level-2 profiles
# ------------------------------------------------------------------------------
# Stacked bars of predicted functional profiles by KEGG BRITE level 1 and level 2,
# per sample. Tables report the relative abundance (%) of each category.
# Input : ../data/KO_pred_metagenome_unstrat.tsv   (KO x sample prediction abundance)
#         ../data/KO_abundance_with_kegg_levels.csv (KO -> Level1/Level2/Level3 map)
#         ../data/metadata.csv
# Output: ../output/FigS2_kegg_level.pdf, ../output/TableS7_kegg_level1.csv,
#         ../output/TableS8_kegg_level2.csv
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

data_dir <- "data"
out_dir  <- "output"
dir.create(out_dir, showWarnings = FALSE)

meta <- read.csv(file.path(data_dir, "metadata.csv"), stringsAsFactors = FALSE)

# ---- KO -> Level1/Level2 map (first 5 columns of the annotated KO table) ----
lvl <- read.csv(file.path(data_dir, "KO_abundance_with_kegg_levels.csv"),
                stringsAsFactors = FALSE)[, c("KO", "Pathway", "Level1", "Level2", "Level3")]
lvl <- lvl[!duplicated(lvl$KO), ]

# ---- per-sample KO prediction abundance ----
ko <- read.delim(file.path(data_dir, "KO_pred_metagenome_unstrat.tsv"),
                 row.names = 1, check.names = FALSE)
ko <- ko[, meta$SAMPLE_ID, drop = FALSE]

# map KO -> level, aggregate by summing (a KO may map to one level here)
ko_use <- intersect(rownames(ko), lvl$KO)
lvl_m  <- lvl[match(ko_use, lvl$KO), ]
ko_sub <- ko[ko_use, , drop = FALSE]

agg_level <- function(level_col) {
  do.call(rbind, lapply(colnames(ko_sub), function(s) {
    d <- data.frame(KO = rownames(ko_sub), level = lvl_m[[level_col]],
                    abund = ko_sub[, s])
    a <- tapply(d$abund, d$level, sum, na.rm = TRUE)
    a[is.na(a)] <- 0
    a <- a / sum(a) * 100   # relative abundance (%)
    data.frame(SAMPLE_ID = s, Category = names(a), Abundance = as.numeric(a),
               stringsAsFactors = FALSE)
  }))
}

l1 <- agg_level("Level1")
l2 <- agg_level("Level2")

# ---- Fig S2: stacked bars (level 1 and level 2) ----
sample_levels <- c("XC1", "XC1S", "XC2", "XC2S", "SY1",
                   paste0("XS", 1:13), paste0("XS", 1:13, "S"))
l1$SAMPLE_ID <- factor(l1$SAMPLE_ID, levels = sample_levels)
l2$SAMPLE_ID <- factor(l2$SAMPLE_ID, levels = sample_levels)

p1 <- ggplot(l1, aes(SAMPLE_ID, Abundance, fill = Category)) +
  geom_col(width = 0.8) + ylab("Relative abundance (%)") +
  ggtitle("KEGG level 1") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7),
                          legend.position = "bottom", legend.text = element_text(size = 8),
                          axis.title.x = element_blank())
p2 <- ggplot(l2, aes(SAMPLE_ID, Abundance, fill = Category)) +
  geom_col(width = 0.8) + ylab("Relative abundance (%)") +
  ggtitle("KEGG level 2") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7),
                          legend.position = "bottom", legend.text = element_text(size = 6),
                          axis.title.x = element_blank())

pdf(file.path(out_dir, "FigS2_kegg_level.pdf"), width = 11, height = 14)
print(p1); print(p2)
dev.off()

# ---- Tables S7 (level 1) and S8 (level 2): wide format, % per sample ----
wide <- function(d) {
  d %>% pivot_wider(names_from = Category, values_from = Abundance,
                    values_fill = 0) %>%
    arrange(SAMPLE_ID)
}
t7 <- wide(l1); t8 <- wide(l2)
write.csv(t7, file.path(out_dir, "TableS7_kegg_level1.csv"), row.names = FALSE)
write.csv(t8, file.path(out_dir, "TableS8_kegg_level2.csv"), row.names = FALSE)

cat("Done: FigS2_kegg_level.pdf / TableS7_kegg_level1.csv / TableS8_kegg_level2.csv\n")
cat("\nLevel-1 mean abundance (%):\n")
print(round(colMeans(t7[, -1]), 2))
