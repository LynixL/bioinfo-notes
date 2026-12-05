# ==============================================================================
# 07_fig6_functional_cpcoa.R -- Figure 6: functional profile CPCoA
# ------------------------------------------------------------------------------
# Constrained PCoA (CAP) of TSS-normalized PICRUSt2 MetaCyc pathway profiles,
# using Bray-Curtis distances, across the three grouping factors
# (compartment, location, host species), with adonis2 statistics shown on each
# panel. The manuscript reports host species as the only significant factor
# (R2 = 27.9%, p = 0.003).
# Input : ../data/path_abun_unstrat.tsv, ../data/metadata.csv
# Output: ../output/Fig6_CPCoA_<factor>.pdf, ../output/Fig6_adonis2_results.csv
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({ library(vegan); library(ggplot2); library(dplyr) })

data_dir <- "data"
out_dir  <- "output"
dir.create(out_dir, showWarnings = FALSE)

meta <- read.csv(file.path(data_dir, "metadata.csv"), stringsAsFactors = FALSE)

# ---- read + TSS-normalize pathway abundance ----
pw_raw <- as.matrix(read.delim(file.path(data_dir, "path_abun_unstrat.tsv"),
                               row.names = 1, check.names = FALSE))
pw_raw <- pw_raw[, meta$SAMPLE_ID, drop = FALSE]
rel <- sweep(pw_raw, 2, colSums(pw_raw), "/")
rel[is.na(rel)] <- 0

# ---- Bray-Curtis distance ----
dist_bray <- vegdist(t(rel), method = "bray")

group_vars <- c("Compartment", "Species", "Location")
get_species_abbr <- function(s) {
  sapply(s, function(x) {
    if (is.na(x)) return(NA)
    toupper(substr(gsub("_", " ", x), 1, 1))
  })
}
science_colors <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B5")
adonis_out <- list()

for (gv in group_vars) {
  cur <- meta
  cur$Group <- cur[[gv]]
  if (gv == "Species") cur$Group <- get_species_abbr(cur$Group)
  cur$Group <- as.factor(cur$Group)

  cpcoa <- capscale(dist_bray ~ Group, data = cur)
  sm <- summary(cpcoa)
  ax1 <- round(sm$cont$importance[2, 1] * 100, 1)
  ax2 <- round(sm$cont$importance[2, 2] * 100, 2)

  set.seed(20261126)
  ad <- adonis2(dist_bray ~ cur$Group, permutations = 999)
  r2 <- round(ad[1, "R2"] * 100, 1); pv <- ad[1, "Pr(>F)"]
  ptxt <- ifelse(pv < 0.001, "p < 0.001", paste0("p = ", sprintf("%.3f", pv)))
  adonis_out[[gv]] <- data.frame(Factor = gv, R2 = ad[1, "R2"],
                                 P_value = pv, Permutations = 999)

  pd <- data.frame(SAMPLE_ID = rownames(cur), Group = cur$Group,
                   CAP1 = scores(cpcoa, display = "sites")[, 1],
                   CAP2 = scores(cpcoa, display = "sites")[, 2])

  p <- ggplot(pd, aes(x = CAP1, y = CAP2, color = Group)) +
    stat_ellipse(aes(fill = Group), geom = "polygon", level = 0.95,
                 alpha = 0.25, linetype = 0) +
    geom_point(size = 2.5, alpha = 0.9) +
    scale_color_manual(values = science_colors) +
    scale_fill_manual(values = science_colors) +
    labs(x = paste0("CPCoA1 (", ax1, "%)"), y = paste0("CPCoA2 (", ax2, "%)")) +
    annotate("text", x = Inf, y = Inf, label = paste0("R2 = ", r2, "%\n", ptxt),
             hjust = 1.1, vjust = 1.5, size = 4, fontface = "italic", color = "black") +
    theme_bw() +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          panel.grid = element_blank(),
          axis.text = element_text(color = "black", size = 12),
          axis.title = element_text(color = "black", size = 13, face = "bold"),
          axis.ticks = element_line(color = "black", linewidth = 0.6),
          legend.position = c(0.18, 0.82),
          legend.background = element_rect(fill = "white", color = "black",
                                           linetype = "dashed", linewidth = 0.5),
          legend.title = element_blank(), legend.key = element_blank(),
          legend.text = element_text(size = 10, face = "bold", color = "black"),
          plot.title = element_blank())

  ggsave(file.path(out_dir, sprintf("Fig6_CPCoA_%s.pdf", gv)),
         plot = p, width = 6, height = 5, device = cairo_pdf)
  write.csv(pd, file.path(out_dir, sprintf("Fig6_coords_%s.csv", gv)), row.names = FALSE)
}

adonis_df <- do.call(rbind, adonis_out)
rownames(adonis_df) <- NULL
write.csv(adonis_df, file.path(out_dir, "Fig6_adonis2_results.csv"), row.names = FALSE)

cat("Done: Fig6_CPCoA (3 panels) + Fig6_adonis2_results.csv\n")
print(adonis_df, row.names = FALSE)
