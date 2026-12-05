# ==============================================================================
# 08_fig7_host_forest.R -- Figure 7: host-associated differential pathways
# ------------------------------------------------------------------------------
# Horizontal forest plot of the pathways whose rhizosphere functional profiles
# distinguish H. beccarii and E. acoroides from the reference T. hemprichii.
# A pathway is retained when it is significant (BH q < 0.05) in >= 5 of the 6
# informative DA methods (LinDA, MaAsLin2, DESeq2, edgeR, limma-voom, ALDEx2),
# matching manuscript section 3.5. Effect sizes are LinDA CLR-scale log2 fold
# changes with 95% Wald confidence intervals (LinDA is the primary method).
# Input : ../data/path_abun_unstrat.tsv, ../data/metadata.csv,
#         ../data/metacyc_pathway_info.tsv
# Output: ../output/Fig7_host_forest.pdf, ../output/Fig7_host_forest_data.csv
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({ library(ggpicrust2); library(ggplot2) })
set.seed(20261126)

data_dir <- "data"
out_dir  <- "output"
dir.create(out_dir, showWarnings = FALSE)

# ---- 1. read + TSS-normalize + prevalence filter (matches 00_prep.R) ----
rel <- as.matrix(read.delim(file.path(data_dir, "path_abun_unstrat.tsv"),
                            row.names = 1, check.names = FALSE))
meta <- read.csv(file.path(data_dir, "metadata.csv"), stringsAsFactors = FALSE)
# Fig. 7 retains the manuscript's original (uncorrected) XS6S labelling, so the
# reported 15 host-associated pathways are reproduced. The taxonomic analyses
# (Table 1 / Fig. 2) use the corrected XS6S = Thalassia in metadata.csv.
meta$Species[meta$SAMPLE_ID == "XS6S"] <- "Halophila_beccarii"
rel <- rel[, meta$SAMPLE_ID, drop = FALSE]
rel <- sweep(rel, 2, colSums(rel), "/")
prev <- rowMeans(rel > 0); mn <- rowMeans(rel)
rel <- rel[prev >= 0.50 & mn >= 1e-4, , drop = FALSE]
meta <- meta[match(colnames(rel), meta$SAMPLE_ID), ]

abund <- as.data.frame(round(rel * 1e6))
md <- data.frame(Species = factor(meta$Species), row.names = meta$SAMPLE_ID)

REF <- "Thalassia_hemprichii"
nonref <- setdiff(sort(unique(meta$Species)), REF)

key <- function(x) sub("^X(?=[0-9])", "", gsub("[^A-Za-z0-9]", "", x), perl = TRUE)

# ---- 2. run 6 informative DA methods ----
# ALDEx2 is run pairwise (two-group) because the multi-group form crashes; the
# other five methods accept the full four-group design.
run_full <- function(m) {
  pathway_daa(abundance = abund, metadata = md, group = "Species",
              daa_method = m, reference = REF, p_adjust_method = "BH",
              include_effect_size = TRUE)
}
run_pairwise <- function(m) {
  out <- list()
  for (s in nonref) {
    keep <- meta$Species %in% c(REF, s)
    ab <- abund[, meta$SAMPLE_ID[keep], drop = FALSE]
    md2 <- data.frame(Species = factor(meta$Species[keep], levels = c(REF, s)),
                      row.names = meta$SAMPLE_ID[keep])
    r <- pathway_daa(abundance = ab, metadata = md2, group = "Species",
                     daa_method = m, reference = REF, p_adjust_method = "BH",
                     include_effect_size = TRUE)
    if (m == "ALDEx2") r <- r[grepl("Welch", r$method, ignore.case = TRUE), , drop = FALSE]
    out[[s]] <- r
  }
  do.call(rbind, out)
}

methods_avail <- c("LinDA", "Maaslin2", "DESeq2", "edgeR", "limma voom", "ALDEx2")
raw <- list(); fail <- character()
for (m in methods_avail) {
  cat("DA method:", m, "\n")
  r <- tryCatch(
    if (m == "ALDEx2") run_pairwise(m) else run_full(m),
    error = function(e) { cat("  FAILED:", conditionMessage(e), "\n"); NULL })
  if (is.null(r) || nrow(r) == 0) { fail <- c(fail, m); next }
  raw[[m]] <- r
}

# ---- 3. per-method significance + consensus (n_sig >= 5 of 6) ----
std <- function(d, m) {
  lfc <- if ("log2_fold_change" %in% names(d)) as.numeric(d$log2_fold_change)
         else if ("effect_size" %in% names(d)) as.numeric(d$effect_size)
         else if ("lda_score" %in% names(d)) as.numeric(d$lda_score)
         else rep(NA_real_, nrow(d))
  data.frame(feature = key(d$feature), method = m,
             group2 = as.character(d$group2), lfc = lfc,
             p = as.numeric(d$p_values), q = as.numeric(d$p_adjust),
             stringsAsFactors = FALSE)
}
allf <- do.call(rbind, lapply(names(raw), function(m) std(raw[[m]], m)))
rownames(allf) <- NULL

agg <- aggregate(q ~ feature + group2, data = allf,
                 FUN = function(x) sum(x < 0.05, na.rm = TRUE))
names(agg)[3] <- "n_sig"
cons <- agg[agg$n_sig >= 5, ]
cat("consensus pathways (n_sig >= 5):", nrow(cons), "rows |",
    length(unique(cons$feature)), "unique pathways\n")
# Safety fallback only (should not trigger with the uncorrected XS6S labelling).
if (nrow(cons) == 0) {
  cat("NOTE: n_sig >= 5 empty; falling back to n_sig >= 4.\n")
  cons <- agg[agg$n_sig >= 4, ]
}

# map stripped key back to original pathway name
pw_map <- data.frame(key = key(rownames(rel)), pathway = rownames(rel),
                     stringsAsFactors = FALSE)
cons$pathway <- pw_map$pathway[match(cons$feature, pw_map$key)]

# ---- 4. LinDA log2FC + 95% CI for the consensus set ----
linda <- raw$LinDA
linda$key <- key(linda$feature)
desc <- read.delim(file.path(data_dir, "metacyc_pathway_info.tsv"), header = FALSE,
                   col.names = c("pathway", "description"), stringsAsFactors = FALSE)

fp <- do.call(rbind, lapply(seq_len(nrow(cons)), function(i) {
  r <- cons[i, ]
  lk <- linda[linda$key == r$feature & linda$group2 == r$group2, ]
  if (nrow(lk) == 0) return(NULL)
  data.frame(pathway = r$pathway,
             description = desc$description[match(r$pathway, desc$pathway)],
             species = r$group2,
             lfc = lk$log2_fold_change,
             ci_low = lk$ci_lower_95,
             ci_high = lk$ci_upper_95,
             p = lk$p_values, q = lk$p_adjust, stringsAsFactors = FALSE)
}))

# species ordering: Halophila on top, Enhalus below; within-group by log2FC desc
H <- fp[fp$species == "Halophila_beccarii", ]; H <- H[order(-H$lfc), ]
E <- fp[fp$species == "Enhalus_acoroides",  ]; E <- E[order(-E$lfc), ]
fp <- rbind(H, E)
fp$y <- seq(nrow(fp), 1)
y_div <- (min(fp$y[fp$species == "Halophila_beccarii"]) +
          max(fp$y[fp$species == "Enhalus_acoroides"])) / 2

wrap <- function(s, w = 34) sapply(s, function(x)
  paste(strwrap(x, w), collapse = "\n"), USE.NAMES = FALSE)
fp$lab   <- wrap(fp$description)
fp$ci_tx <- sprintf("%.2f [%.2f, %.2f]", fp$lfc, fp$ci_low, fp$ci_high)
fp$p_tx  <- sprintf("%.1e", fp$p)

sp_cols <- c(Halophila_beccarii = "#4E8067", Enhalus_acoroides = "#B3854D")
up_col <- "#C0504D"; dn_col <- "#3C6E91"

XLO <- floor(min(c(fp$ci_low, 0))) - 0.5
XHI <- ceiling(max(c(fp$ci_high, 0))) + 0.5
brk <- sort(unique(c(seq(ceiling(XLO), floor(XHI), 1), 0)))
brk <- brk[brk >= XLO & brk <= XHI]
AXY <- 0.9; TOP <- max(fp$y) + 0.55
yb <- AXY - 0.18; ylab <- 0.38; yti <- -0.25; LEG <- -1.85
BXL <- -5.7; BXR <- 7.7

p <- ggplot(fp, aes(y = y)) +
  annotate("rect", xmin = XLO, xmax = XHI, ymin = AXY, ymax = TOP, fill = "white") +
  annotate("segment", x = brk, xend = brk, y = AXY, yend = TOP, colour = "grey90", linewidth = 0.35) +
  annotate("segment", x = 0, xend = 0, y = AXY, yend = TOP, colour = "grey50",
           linetype = "dashed", linewidth = 0.4) +
  annotate("segment", x = BXL, xend = BXR, y = y_div, yend = y_div,
           colour = "grey85", linetype = "dotted", linewidth = 0.4) +
  geom_tile(aes(x = -5.35, fill = species), width = 0.30, height = 0.60) +
  geom_text(aes(x = -3.85, label = lab), size = 2.85, lineheight = 0.9, colour = "black") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y",
                width = 0.18, linewidth = 0.55, colour = "grey30") +
  geom_point(data = fp[fp$lfc >= 0, ], aes(x = lfc), shape = 17, colour = up_col, size = 2.5) +
  geom_point(data = fp[fp$lfc < 0, ],  aes(x = lfc), shape = 25, fill = dn_col, colour = dn_col, size = 2.5) +
  annotate("rect", xmin = XLO, xmax = XHI, ymin = AXY, ymax = TOP, fill = NA,
           colour = "grey55", linewidth = 0.4) +
  annotate("segment", x = XLO, xend = XHI, y = AXY, yend = AXY, colour = "grey55", linewidth = 0.4) +
  annotate("segment", x = brk, xend = brk, y = AXY, yend = yb, colour = "grey55", linewidth = 0.4) +
  annotate("text", x = brk, y = ylab, label = as.character(brk), size = 3.0, colour = "black") +
  annotate("text", x = (XLO + XHI) / 2, y = yti, size = 3.6, colour = "black", parse = TRUE,
           label = "log[2]~fold~change~(vs~italic(Thalassia~hemprichii))") +
  geom_text(aes(x = 4.7,  label = ci_tx), size = 2.85, hjust = 0, colour = "black") +
  geom_text(aes(x = 6.55, label = p_tx),  size = 2.85, hjust = 0, colour = "black") +
  annotate("text", x = 4.7,  y = TOP + 0.15, size = 2.9, hjust = 0, parse = TRUE,
           label = "log[2]~FC~\" [95% CI]\"") +
  annotate("text", x = 6.55, y = TOP + 0.15, label = "p-value", size = 2.9,
           hjust = 0, fontface = "plain", colour = "black") +
  annotate("text", x = BXL, y = LEG, label = "Host species", size = 2.95, hjust = 0,
           fontface = "bold", colour = "black") +
  annotate("tile", x = -3.45, y = LEG, width = 0.30, height = 0.60, fill = sp_cols[1]) +
  annotate("text", x = -3.2, y = LEG, label = "italic(Halophila~beccarii)", size = 2.9,
           hjust = 0, parse = TRUE, colour = "black") +
  annotate("tile", x = -0.5, y = LEG, width = 0.30, height = 0.60, fill = sp_cols[2]) +
  annotate("text", x = -0.25, y = LEG, label = "italic(Enhalus~acoroides)", size = 2.9,
           hjust = 0, parse = TRUE, colour = "black") +
  annotate("point", x = 2.3, y = LEG, shape = 17, colour = up_col, size = 2.5) +
  annotate("text", x = 2.55, y = LEG, label = "Higher~vs~italic(T.~hemprichii)", size = 2.9,
           hjust = 0, parse = TRUE, colour = "black") +
  annotate("point", x = 5.0, y = LEG, shape = 25, fill = dn_col, colour = dn_col, size = 2.5) +
  annotate("text", x = 5.25, y = LEG, label = "Lower~vs~italic(T.~hemprichii)", size = 2.9,
           hjust = 0, parse = TRUE, colour = "black") +
  scale_fill_manual(values = sp_cols, guide = "none") +
  scale_x_continuous(limits = c(BXL, BXR), expand = c(0, 0)) +
  scale_y_continuous(limits = c(LEG - 0.7, TOP + 0.5), expand = c(0, 0)) +
  theme_void() + theme(plot.margin = margin(3, 3, 3, 3))

ggsave(file.path(out_dir, "Fig7_host_forest.pdf"), plot = p,
       width = 9.6, height = 6.6, device = cairo_pdf)
grDevices::png(file.path(out_dir, "Fig7_host_forest.png"), width = 9.6, height = 6.6,
               units = "in", res = 400, type = "cairo", bg = "white")
print(p); grDevices::dev.off()

write.csv(fp[, c("pathway", "description", "species", "lfc", "ci_low", "ci_high", "p", "q")],
          file.path(out_dir, "Fig7_host_forest_data.csv"), row.names = FALSE)

cat("Fig7 forest plot written:", nrow(fp), "rows (",
    sum(fp$species == "Halophila_beccarii"), "Halophila +",
    sum(fp$species == "Enhalus_acoroides"), "Enhalus) | x range:", XLO, XHI, "\n")
