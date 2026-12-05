# ==============================================================================
# 02_fig2_alpha_beta.R -- Figure 2: alpha diversity + beta diversity (CPCoA)
# ------------------------------------------------------------------------------
# Panel A: alpha diversity (Shannon, Hill number, species richness) across
#          compartment / species / location, as violin plots.
# Panel B: constrained PCoA (CAP) on Bray-Curtis distances of the ASV table,
#          separated by compartment / species / location, with adonis2 stats.
# Input : ../data/metadata.csv, ../data/taxonomic_alpha_diversity.xlsx,
#         ../data/otu_table_annotated_by_taxonomy.xlsx
# Output: ../output/Fig2A_alpha_<var>_<index>.pdf (9 panels)
#         ../output/Fig2B_CPCoA_<var>.pdf, ../output/Fig2B_adonis2_results.csv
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

meta  <- read.csv(file.path(data_dir, "metadata.csv"), stringsAsFactors = FALSE)
alpha <- read_excel(file.path(data_dir, "taxonomic_alpha_diversity.xlsx"))
colnames(alpha)[1] <- "SAMPLE_ID"

data_merged <- inner_join(meta, alpha, by = "SAMPLE_ID")

group_vars <- c("Compartment", "Species", "Location")
alpha_vars <- c("shannon", "Hill_num", "SR")

get_species_abbr <- function(s) {
  sapply(s, function(x) {
    if (is.na(x)) return(NA)
    toupper(substr(gsub("_", " ", x), 1, 1))
  })
}

nature_palette <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B5")

# ---- Panel A: alpha diversity violin plots (9 panels) ----
counter <- 1
for (group in group_vars) {
  for (idx in alpha_vars) {
    plot_data <- data_merged %>%
      select(SAMPLE_ID, all_of(group), all_of(idx)) %>%
      rename(Group = !!sym(group), Value = !!sym(idx)) %>%
      filter(!is.na(Group) & !is.na(Value))

    if (group == "Species") plot_data$Group <- get_species_abbr(plot_data$Group)
    plot_data$Group <- as.factor(plot_data$Group)

    lv <- levels(plot_data$Group)
    cols <- setNames(nature_palette[seq_along(lv)], lv)

    p <- ggplot(plot_data, aes(x = Group, y = Value, fill = Group)) +
      geom_violin(trim = FALSE, alpha = 0.6, color = "black", linewidth = 0.6) +
      geom_boxplot(width = 0.12, fill = "white", color = "black",
                   outlier.shape = NA, linewidth = 0.6) +
      geom_jitter(width = 0.1, size = 1.8, alpha = 0.6, color = "black") +
      scale_fill_manual(values = cols, drop = FALSE) +
      theme_bw() +
      theme(
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
        panel.grid   = element_blank(),
        axis.text    = element_text(color = "black", size = 12),
        axis.title   = element_blank(),
        axis.ticks   = element_line(color = "black", linewidth = 0.6),
        legend.position = "none",
        plot.title   = element_blank()
      )

    ggsave(file.path(out_dir, sprintf("Fig2A_%s_%s.pdf", group, idx)),
           plot = p, width = 5, height = 5, device = cairo_pdf)
    counter <- counter + 1
  }
}

# ---- Panel B: CPCoA on Bray-Curtis distances (from the ASV table) ----
raw <- read_excel(file.path(data_dir, "otu_table_annotated_by_taxonomy.xlsx"), sheet = 1)
tax_cols <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
tax_idx  <- which(colnames(raw) %in% tax_cols)
abund    <- raw[, -tax_idx]
otu <- as.data.frame(abund)
rownames(otu) <- otu[[1]]
otu <- otu[, -1, drop = FALSE]
otu[] <- lapply(otu, as.numeric)
otu[is.na(otu)] <- 0

tax <- as.data.frame(raw[, tax_idx]); rownames(tax) <- raw[[1]]
keep <- !is.na(tax$Kingdom) & tax$Kingdom == "Bacteria"
bad  <- "Chloroplast|Mitochondria|Streptophyta|Eukaryota|Rickettsiales|Mitochondrial"
for (col in intersect(tax_cols, colnames(tax))) keep <- keep & !grepl(bad, tax[[col]], ignore.case = TRUE)
otu <- otu[keep, , drop = FALSE]
otu <- otu[rowSums(otu) > 0, , drop = FALSE]

# Raw ASV counts for Bray-Curtis (matches manuscript Table 1 / Fig 2 CPCoA)
otu <- otu[, meta$SAMPLE_ID, drop = FALSE]
bc_dist <- vegdist(t(otu), method = "bray")

science_colors <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B5")
adonis_out <- list()

for (gv in group_vars) {
  cur <- meta
  cur$Group <- cur[[gv]]
  if (gv == "Species") cur$Group <- get_species_abbr(cur$Group)
  cur$Group <- as.factor(cur$Group)

  cpcoa <- capscale(bc_dist ~ Group, data = cur)
  sm <- summary(cpcoa)
  ax1 <- round(sm$cont$importance[2, 1] * 100, 1)
  ax2 <- round(sm$cont$importance[2, 2] * 100, 2)

  set.seed(20261126)
  ad <- adonis2(bc_dist ~ cur$Group, permutations = 999)
  r2 <- round(ad[1, "R2"] * 100, 1)
  pv <- ad[1, "Pr(>F)"]
  ptxt <- ifelse(pv < 0.001, "p < 0.001", paste0("p = ", sprintf("%.3f", pv)))
  stats_label <- paste0("R2 = ", r2, "%\n", ptxt)
  adonis_out[[gv]] <- data.frame(Factor = gv, R2 = ad[1, "R2"],
                                 P_value = pv, Permutations = 999)

  pd <- data.frame(
    SAMPLE_ID = rownames(cur), Group = cur$Group,
    CAP1 = scores(cpcoa, display = "sites")[, 1],
    CAP2 = scores(cpcoa, display = "sites")[, 2]
  )

  p <- ggplot(pd, aes(x = CAP1, y = CAP2, color = Group)) +
    stat_ellipse(aes(fill = Group), geom = "polygon", level = 0.95,
                 alpha = 0.25, linetype = 0) +
    geom_point(size = 2.5, alpha = 0.9) +
    scale_color_manual(values = science_colors) +
    scale_fill_manual(values = science_colors) +
    labs(x = paste0("CPCoA1 (", ax1, "%)"), y = paste0("CPCoA2 (", ax2, "%)")) +
    annotate("text", x = Inf, y = Inf, label = stats_label,
             hjust = 1.1, vjust = 1.5, size = 4, fontface = "italic", color = "black") +
    theme_bw() +
    theme(
      panel.border   = element_rect(color = "black", fill = NA, linewidth = 1),
      panel.grid     = element_blank(),
      axis.text      = element_text(color = "black", size = 12),
      axis.title     = element_text(color = "black", size = 13, face = "bold"),
      axis.ticks     = element_line(color = "black", linewidth = 0.6),
      legend.position = c(0.18, 0.82),
      legend.background = element_rect(fill = "white", color = "black",
                                       linetype = "dashed", linewidth = 0.5),
      legend.title   = element_blank(),
      legend.key     = element_blank(),
      legend.text    = element_text(size = 10, face = "bold", color = "black"),
      plot.title     = element_blank()
    )

  ggsave(file.path(out_dir, sprintf("Fig2B_CPCoA_%s.pdf", gv)),
         plot = p, width = 6, height = 5, device = cairo_pdf)
  write.csv(pd, file.path(out_dir, sprintf("Fig2B_coords_%s.csv", gv)), row.names = FALSE)
}

adonis_df <- do.call(rbind, adonis_out)
rownames(adonis_df) <- NULL
write.csv(adonis_df, file.path(out_dir, "Fig2B_adonis2_results.csv"), row.names = FALSE)

cat("Done: Fig2A (9 panels) + Fig2B CPCoA (3 panels) + adonis2 results\n")
