# ==============================================================================
# 04_fig3_composition.R -- Figure 3: phylum- and class-level community composition
# ------------------------------------------------------------------------------
# Stacked relative-abundance bar plots of bacterial communities across samples.
# Panel A: phylum level (top 7 + "Others"); Panel B: class level (top 9 + "Others").
# Input : ../data/class_by_sample.xlsx  (sheets: Phylum_by_sample, Class_by_sample)
# Output: ../output/Fig3_composition.pdf, ../output/Fig3_composition.tiff
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(ragg)
})

data_dir <- "data"
out_dir  <- "output"
dir.create(out_dir, showWarnings = FALSE)

xlsx_in <- file.path(data_dir, "class_by_sample.xlsx")

# Sample order consistent with the manuscript (XC, SY, then XS rhizosphere/sediment)
sample_levels <- c("XC1", "XC1S", "XC2", "XC2S", "SY1",
                   paste0("XS", 1:13), paste0("XS", 1:13, "S"))

# ---- helper: keep top-N taxa by mean abundance, collapse the rest to "Others" ----
prep_df <- function(sheet, top_n) {
  df <- read_excel(xlsx_in, sheet = sheet)
  mat <- as.data.frame(df[, -1])
  rownames(mat) <- df$Sample
  mean_ab <- colMeans(mat)
  top <- names(sort(mean_ab, decreasing = TRUE))[seq_len(top_n)]
  out <- df %>%
    pivot_longer(-Sample, names_to = "Taxon", values_to = "Abund") %>%
    mutate(
      Taxon  = ifelse(Taxon %in% top, Taxon, "Others"),
      Sample = factor(Sample, levels = sample_levels)
    ) %>%
    group_by(Sample, Taxon) %>%
    summarise(Abund = sum(Abund), .groups = "drop")
  out$Taxon <- factor(out$Taxon, levels = rev(c(top, "Others")))  # legend top = biggest
  out
}

ph <- prep_df("Phylum_by_sample", 7)
cl <- prep_df("Class_by_sample",  9)

# ---- palettes ----
pal_phylum <- c(
  "Proteobacteria" = "#3B6BA5", "Bacteroidetes" = "#7FA8CE",
  "Planctomycetes" = "#BBD5EA", "Actinobacteria" = "#57AFA3",
  "Chloroflexi"    = "#A8D8D2", "Acidobacteria"  = "#E9B44C",
  "Firmicutes"     = "#D97B43", "Others"         = "#D6D6D6"
)
pal_class <- c(
  "Deltaproteobacteria" = "#2E5A87", "Alphaproteobacteria" = "#5C8DBC",
  "Gammaproteobacteria" = "#93B9DD", "unassigned"          = "#CBDDEC",
  "Planctomycetacia"    = "#4DA89A", "Flavobacteriia"      = "#93CCC1",
  "Acidimicrobiia"      = "#C2E0D6", "Anaerolineae"        = "#EAC95D",
  "Betaproteobacteria"  = "#E29B40", "Others"              = "#D6D6D6"
)

# ---- panel builder ----
draw_panel <- function(dat, pal, title, show_ytext = TRUE) {
  ggplot(dat, aes(Sample, Abund, fill = Taxon)) +
    geom_col(width = 0.78, colour = "white", linewidth = 0.15) +
    scale_y_continuous(expand = c(0, 0), breaks = seq(0, 100, 25),
                       labels = c("0", "25", "50", "75", "100")) +
    scale_fill_manual(values = pal, name = NULL) +
    labs(title = title) +
    theme_classic(base_size = 11, base_family = "sans") +
    theme(
      plot.title   = element_text(face = "bold", size = 13, hjust = 0, margin = margin(b = 4)),
      axis.text.x  = element_text(angle = 45, hjust = 1, size = 8.5, colour = "black"),
      axis.text.y  = element_text(size = 10, colour = "black"),
      axis.title.y = element_text(size = 11, face = "bold"),
      axis.title.x = element_blank(),
      axis.line    = element_line(linewidth = 0.4, colour = "black"),
      axis.ticks   = element_line(linewidth = 0.35),
      legend.text  = element_text(size = 9),
      legend.key.size = unit(3.2, "mm"),
      legend.title = element_blank(),
      plot.margin  = margin(6, 8, 4, 6)
    ) +
    if (!show_ytext) theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
}

p1 <- draw_panel(ph, pal_phylum, "A") + ylab("Relative abundance (%)")
p2 <- draw_panel(cl, pal_class, "B", show_ytext = FALSE) + ylab(NULL)

p_comb <- (p1 + theme(legend.position = "none")) /
          (p2 + theme(legend.position = "none"))
p_comb <- p_comb + plot_layout(guides = "collect") &
  theme(legend.position = "right")

# ---- export ----
ggsave(file.path(out_dir, "Fig3_composition.pdf"), p_comb,
       width = 11.5, height = 8.5, units = "in", device = cairo_pdf)
ggsave(file.path(out_dir, "Fig3_composition.tiff"), p_comb,
       width = 11.5, height = 8.5, units = "in", device = agg_tiff, dpi = 600)

cat("Done: Fig3_composition.pdf / Fig3_composition.tiff\n")
