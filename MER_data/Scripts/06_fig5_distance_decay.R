# ==============================================================================
# 06_fig5_distance_decay.R -- Figure 5: distance-decay relationships (DDR)
# ------------------------------------------------------------------------------
# Bray-Curtis similarity (%) versus log-transformed geographic distance (km),
# fitted with OLS per panel. Panels:
#   A/B: all rhizosphere / sediment samples
#   C/D: Halophila beccarii / Thalassia hemprichii in rhizosphere / sediment
# Input : ../data/metadata.csv, ../data/otu_table_annotated_by_taxonomy.xlsx
# Output: ../output/Fig5_DDR.pdf, ../output/Fig5_DDR_data.csv
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(vegan)
  library(geosphere)
})

data_dir <- "data"
out_dir  <- "output"
dir.create(out_dir, showWarnings = FALSE)

meta <- read.csv(file.path(data_dir, "metadata.csv"), stringsAsFactors = FALSE)

# ---- read + filter ASV table ----
raw <- read_excel(file.path(data_dir, "otu_table_annotated_by_taxonomy.xlsx"), sheet = 1)
tax_cols <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
tax_idx  <- which(colnames(raw) %in% tax_cols)
abund    <- raw[, -tax_idx]
otu <- as.data.frame(abund)
rownames(otu) <- otu[[1]]; otu <- otu[, -1, drop = FALSE]
otu[] <- lapply(otu, as.numeric); otu[is.na(otu)] <- 0
tax <- as.data.frame(raw[, tax_idx]); rownames(tax) <- raw[[1]]
keep <- !is.na(tax$Kingdom) & tax$Kingdom == "Bacteria"
bad  <- "Chloroplast|Mitochondria|Streptophyta|Eukaryota|Rickettsiales|Mitochondrial"
for (col in intersect(tax_cols, colnames(tax))) keep <- keep & !grepl(bad, tax[[col]], ignore.case = TRUE)
otu <- otu[keep, , drop = FALSE]
otu <- otu[rowSums(otu) > 0, , drop = FALSE]

common <- intersect(meta$SAMPLE_ID, colnames(otu))
otu  <- otu[, common]
meta <- meta %>% filter(SAMPLE_ID %in% common) %>% arrange(match(SAMPLE_ID, common))

# ---- relative abundance + Bray-Curtis similarity (%) ----
rel <- sweep(otu, 2, colSums(otu), "/")
bc_dist <- as.matrix(vegdist(t(rel), method = "bray"))
bc_sim  <- (1 - bc_dist) * 100

# ---- geographic distance matrix (Haversine, km) ----
coords <- as.matrix(meta[, c("Longitude", "Latitude")])
spatial_dist <- distm(coords, fun = distHaversine) / 1000
rownames(spatial_dist) <- meta$SAMPLE_ID
colnames(spatial_dist) <- meta$SAMPLE_ID

# ---- build pairwise distance-decay frame ----
ddr_df <- data.frame(
  Sample1    = rep(rownames(bc_sim), times = ncol(bc_sim)),
  Sample2    = rep(colnames(bc_sim), each  = nrow(bc_sim)),
  Similarity = as.vector(bc_sim),
  GeoDist    = as.vector(spatial_dist)
)
ddr_df <- ddr_df %>%
  filter(Sample1 != Sample2, GeoDist > 0) %>%
  mutate(key = paste(pmin(Sample1, Sample2), pmax(Sample1, Sample2))) %>%
  distinct(key, .keep_all = TRUE) %>% select(-key)
ddr_df$GeoLog <- log(ddr_df$GeoDist + 1)

meta_info <- meta %>% select(SAMPLE_ID, Compartment, Species)
ddr_df <- ddr_df %>%
  left_join(meta_info, by = c("Sample1" = "SAMPLE_ID")) %>%
  rename(Compartment1 = Compartment, Species1 = Species) %>%
  left_join(meta_info, by = c("Sample2" = "SAMPLE_ID")) %>%
  rename(Compartment2 = Compartment, Species2 = Species)

# ---- two data sets: all samples (by compartment) + two target species ----
ddr_all <- ddr_df %>%
  filter(Compartment1 == Compartment2) %>%
  mutate(Panel = "All samples", Group = Compartment1, Species = NA_character_)

target_species <- c("Thalassia_hemprichii", "Halophila_beccarii")
ddr_sp <- ddr_df %>%
  filter(Compartment1 == Compartment2, Species1 == Species2,
         Species1 %in% target_species) %>%
  mutate(Panel = "Two seagrass species", Group = Compartment1, Species = Species1)

ddr_plot <- bind_rows(ddr_all, ddr_sp)
ddr_plot$Panel <- factor(ddr_plot$Panel, levels = c("All samples", "Two seagrass species"))
ddr_plot <- ddr_plot %>% mutate(GrpKey = ifelse(Panel == "All samples", "All", Species))
ddr_plot <- ddr_plot %>% mutate(LegendKey = case_when(
  GrpKey == "Halophila_beccarii"   ~ "H. beccarii",
  GrpKey == "Thalassia_hemprichii" ~ "T. hemprichii",
  TRUE ~ GrpKey))

# ---- OLS fits per Panel x Group x GrpKey ----
star_fun <- function(p) {
  if (is.na(p)) return("ns")
  if (p < 0.001) return("***")
  if (p < 0.01) return("**")
  if (p < 0.05) return("*")
  "ns"
}
grp_keys <- ddr_plot %>% distinct(Panel, Group, GrpKey) %>% arrange(Panel, Group, GrpKey)
fit_list <- list()
for (i in seq_len(nrow(grp_keys))) {
  pk <- grp_keys[i, ]
  d  <- ddr_plot %>% filter(Panel == pk$Panel, Group == pk$Group, GrpKey == pk$GrpKey)
  if (nrow(d) < 3 || length(unique(d$GeoLog)) < 2) next
  fit <- lm(Similarity ~ GeoLog, data = d)
  co  <- summary(fit)$coefficients
  r2  <- summary(fit)$r.squared; p <- co[2, 4]
  fit_list[[length(fit_list) + 1]] <- data.frame(
    Panel = pk$Panel, Group = pk$Group, GrpKey = pk$GrpKey,
    slope = co[2, 1], intercept = co[1, 1], R2 = r2, P = p,
    label = sprintf("y = %.2f %+.2f x\nR\u00B2 = %.3f, P = %.3g %s",
                    co[1, 1], co[2, 1], r2, p, star_fun(p)),
    stringsAsFactors = FALSE)
}
fit_raw <- bind_rows(fit_list)

# ---- plot ----
pal <- c("All" = "grey30", "T. hemprichii" = "#D55E00", "H. beccarii" = "#0072B2")
p <- ggplot(ddr_plot, aes(x = GeoLog, y = Similarity, color = LegendKey, fill = LegendKey)) +
  geom_point(size = 1.6, alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE, linetype = "dashed", linewidth = 0.85) +
  facet_grid(Panel ~ Group, scales = "free") +
  scale_y_continuous(expand = expansion(mult = c(0.22, 0.08))) +
  scale_color_manual(values = pal, name = "Group") +
  scale_fill_manual(values = pal, name = "Group") +
  labs(x = "Geographic distance (log(x+1), km)",
       y = "Bray-Curtis similarity (%)") +
  theme_bw() +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 14, face = "bold", color = "black"),
    axis.title = element_text(size = 13, face = "bold", color = "black"),
    axis.text  = element_text(size = 11, color = "black"),
    legend.position = "bottom",
    legend.title = element_text(size = 13, face = "bold"),
    legend.text  = element_text(size = 12, face = "italic"),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )

ggsave(file.path(out_dir, "Fig5_DDR.pdf"), p, width = 10.5, height = 8.5, device = cairo_pdf)

write.csv(fit_raw, file.path(out_dir, "Fig5_DDR_fit.csv"), row.names = FALSE)
write.csv(ddr_plot, file.path(out_dir, "Fig5_DDR_data.csv"), row.names = FALSE)

cat("Done: Fig5_DDR.pdf / Fig5_DDR_data.csv\n")
print(fit_raw[, c("Panel", "Group", "GrpKey", "slope", "R2", "P")], row.names = FALSE)
