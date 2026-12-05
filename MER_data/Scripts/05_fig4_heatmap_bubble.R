# ==============================================================================
# 05_fig4_heatmap_bubble.R -- Figure 4: relative-abundance heatmap + host-comparison bubble
# ------------------------------------------------------------------------------
# Panel A: heatmap of the relative abundance (%) of major taxa across samples.
# Panel B: bubble plot of host-comparison enrichment metrics (circle size = |Val|).
# Input : ../data/taxa_relative_abundance.xlsx (Sheet3 = proportions, taxa x sample)
#         ../data/host_comparison.xlsx          (Sheet2 = host comparison metrics)
#         ../data/metadata.csv
# Output: ../output/Fig4_heatmap_bubble.pdf, ../output/Fig4_heatmap_bubble.tiff
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ComplexHeatmap)
  library(circlize)
  library(stringr)
  library(grid)
})

data_dir <- "data"
out_dir  <- "output"
dir.create(out_dir, showWarnings = FALSE)

meta <- read.csv(file.path(data_dir, "metadata.csv"), stringsAsFactors = FALSE)

# ---- 1. read and align ----
df_abund <- read_excel(file.path(data_dir, "taxa_relative_abundance.xlsx"), sheet = "Sheet3")
df_total <- read_excel(file.path(data_dir, "host_comparison.xlsx"), sheet = "Sheet2")

mat_abund <- df_abund %>%
  filter(!is.na(site)) %>% column_to_rownames("site") %>% as.matrix()
mat_abund <- sweep(mat_abund, 2, colSums(mat_abund), "/") * 100

mat_total <- df_total %>%
  filter(!is.na(site)) %>% column_to_rownames("site") %>% as.matrix()

common_species <- intersect(rownames(mat_abund), rownames(mat_total))
mat_abund <- mat_abund[common_species, , drop = FALSE]
mat_total <- mat_total[common_species, , drop = FALSE]

# ---- sample -> host species, reorder samples by host ----
sample2host <- setNames(meta$Species, meta$SAMPLE_ID)
sample_names <- colnames(mat_abund)
host_of <- sample2host[sample_names]
host_of[is.na(host_of)] <- "Unknown"

host_order <- c("Halophila_beccarii", "Thalassia_hemprichii",
                "Cymodocea_rotundata", "Enhalus_acoroides")
host_col <- c("Halophila_beccarii" = "#3B6BA5", "Thalassia_hemprichii" = "#B0473F",
              "Cymodocea_rotundata" = "#4DA89A", "Enhalus_acoroides" = "#E8B04B")

new_order <- order(match(host_of, host_order))
mat_abund <- mat_abund[, new_order, drop = FALSE]
host_of <- host_of[new_order]

top_ann <- HeatmapAnnotation(
  Host = factor(host_of, levels = host_order),
  col = list(Host = setNames(host_col[host_order], host_order)),
  show_legend = TRUE,
  annotation_legend_param = list(
    title = "Host species", title_gp = gpar(fontsize = 10, fontface = "bold"),
    labels_gp = gpar(fontsize = 9)),
  annotation_name_gp = gpar(fontsize = 9, fontface = "bold"),
  show_annotation_name = FALSE)

# drop the two non-host comparisons (kept in original figure for completeness)
drop_cols <- c("Root_Sediment", "SY&XC_XS")
mat_total <- mat_total[, setdiff(colnames(mat_total), drop_cols), drop = FALSE]

# ---- 2. middle species names (highlight + italic) ----
highlight_species <- c("Deltaproteobacteria", "Alphaproteobacteria",
                       "Gammaproteobacteria", "Bacteroidetes",
                       "Latescibacteria", "Planctomycetes")
species_colors <- ifelse(common_species %in% highlight_species, "#2E5A87", "#5A6572")
species_fonts  <- ifelse(common_species %in% highlight_species, "bold.italic", "italic")

# ---- 3. left heatmap (diverging low-saturation scale) ----
col_abund <- colorRamp2(c(0, 0.5, 2, 10, 25),
                        c("#2E5A87", "#7FA8CE", "#F7F3E8", "#E8B4A0", "#B0473F"))
ht_left <- Heatmap(
  mat_abund, name = "Relative Abundance (%)", col = col_abund,
  cluster_rows = FALSE, cluster_columns = FALSE,
  show_row_names = FALSE, show_heatmap_legend = FALSE,
  top_annotation = top_ann,
  column_names_gp = gpar(fontsize = 10.5, fontface = "bold"),
  column_names_rot = 90,
  column_title = "Taxa relative abundance across samples",
  column_title_gp = gpar(fontsize = 12, fontface = "bold", col = "#1A252C"),
  border = TRUE, rect_gp = gpar(col = "white", lwd = 0.4))

ht_middle <- rowAnnotation(
  Species = anno_text(common_species, location = 0.5, just = "center",
                      gp = gpar(col = species_colors, fontface = species_fonts, fontsize = 10.5)),
  width = unit(5.2, "cm"))

# ---- 4. right bubble plot ----
colnames(mat_total) <- str_replace_all(colnames(mat_total), "_", " vs ")
df_bubble <- as.data.frame(mat_total) %>%
  rownames_to_column("site") %>%
  pivot_longer(-site, names_to = "Comparison", values_to = "Value") %>%
  mutate(
    AbsValue = abs(Value),
    IsHighlight = case_when(
      site == "Alphaproteobacteria" & Comparison %in% c("C vs All", "C vs E", "C vs H", "C vs T") ~ "Highlighted Taxa",
      site == "Deltaproteobacteria" & Comparison %in% c("E vs All", "H vs All", "E vs H", "E vs T") ~ "Highlighted Taxa",
      site == "Gammaproteobacteria" & Comparison %in% c("T vs All", "E vs T", "H vs T") ~ "Highlighted Taxa",
      site == "Latescibacteria" & Comparison %in% c("E vs All", "E vs H") ~ "Highlighted Taxa",
      TRUE ~ "Background"))

mat_bubble_size <- as.data.frame(mat_total) %>% mutate(across(everything(), abs)) %>% as.matrix()
mat_bubble_hl <- df_bubble %>%
  pivot_wider(id_cols = site, names_from = Comparison, values_from = IsHighlight) %>%
  column_to_rownames("site") %>% as.matrix()

pt_col_hl <- "#B0473F"; pt_fill_hl <- "#D9806B"
pt_col_bg <- "#7FA8CE"; pt_fill_bg <- "#D7E3EF"

ht_right <- Heatmap(
  mat_bubble_size, name = "Effect Size / Difference",
  cluster_rows = FALSE, cluster_columns = FALSE,
  show_row_names = FALSE, show_heatmap_legend = FALSE,
  column_names_gp = gpar(fontsize = 10.5, fontface = "bold"),
  column_names_rot = 45,
  column_title = "Host comparison",
  column_title_gp = gpar(fontsize = 12, fontface = "bold", col = "#1A252C"),
  rect_gp = gpar(type = "none"),
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.rect(x, y, width, height, gp = gpar(col = "#E2E8F0", fill = NA, lty = "dotted"))
    val <- mat_bubble_size[i, j]; hl <- mat_bubble_hl[i, j]
    r_unit <- unit(pmin(val / max(mat_bubble_size) * 4.8, 4.5), "mm")
    pt_col  <- ifelse(hl == "Highlighted Taxa", pt_col_hl, pt_col_bg)
    pt_fill <- ifelse(hl == "Highlighted Taxa", pt_fill_hl, pt_fill_bg)
    grid.circle(x = x, y = y, r = r_unit, gp = gpar(col = pt_col, fill = pt_fill, lwd = 1.0))
  }, border = TRUE)

# ---- 5. legends ----
lgd_abund <- Legend(col_fun = col_abund, title = "Relative abundance (%)",
                    title_gp = gpar(fontsize = 11.5, fontface = "bold"),
                    labels_gp = gpar(fontsize = 10),
                    grid_width = unit(7, "mm"), legend_height = unit(4, "cm"))
lgd_highlight <- Legend(labels = c("Highlighted taxa", "Background"), title = "Enrichment status",
                        legend_gp = gpar(fill = c(pt_fill_hl, pt_fill_bg)),
                        title_gp = gpar(fontsize = 11.5, fontface = "bold"),
                        labels_gp = gpar(fontsize = 10),
                        grid_width = unit(7, "mm"), grid_height = unit(7, "mm"))
size_breaks <- c(2, 10, 20)
size_radii  <- unit(pmin(size_breaks / max(mat_bubble_size) * 4.8, 4.5), "mm")
lgd_size <- Legend(labels = as.character(size_breaks), title = "Effect size |Val|",
                   type = "points", pch = 21, size = size_radii * 2,
                   legend_gp = gpar(col = pt_col_bg, fill = pt_fill_bg),
                   title_gp = gpar(fontsize = 11.5, fontface = "bold"),
                   labels_gp = gpar(fontsize = 10),
                   grid_width = unit(9, "mm"), grid_height = unit(9, "mm"))
single_column_legends <- packLegend(lgd_abund, lgd_highlight, lgd_size,
                                    direction = "vertical", gap = unit(6, "mm"))

# ---- 6. draw + export ----
ht_list <- ht_left + ht_middle + ht_right
draw_fig <- function() {
  draw(ht_list, ht_gap = unit(c(2, 2), "mm"),
       annotation_legend_list = single_column_legends,
       annotation_legend_side = "right",
       padding = unit(c(14, 10, 10, 10), "mm"))
  decorate_heatmap_body("Relative Abundance (%)", {
    grid.text("A", x = unit(-5, "mm"), y = unit(1, "npc") + unit(4, "mm"),
              just = c("right", "bottom"), gp = gpar(fontsize = 20, fontface = "bold"))
  })
  decorate_heatmap_body("Effect Size / Difference", {
    grid.text("B", x = unit(-5, "mm"), y = unit(1, "npc") + unit(4, "mm"),
              just = c("right", "bottom"), gp = gpar(fontsize = 20, fontface = "bold"))
  })
}

pdf(file.path(out_dir, "Fig4_heatmap_bubble.pdf"), width = 16, height = 11)
draw_fig(); dev.off()
tiff(file.path(out_dir, "Fig4_heatmap_bubble.tiff"), width = 16, height = 11,
     units = "in", res = 600, compression = "lzw")
draw_fig(); dev.off()

cat("Done: Fig4_heatmap_bubble.pdf / Fig4_heatmap_bubble.tiff\n")
