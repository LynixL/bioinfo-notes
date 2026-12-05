# ==============================================================================
# 12_table6_differential_taxa.R -- Table S6: differential taxa between groups
# ------------------------------------------------------------------------------
# ALDEx2 differential-abundance analysis at the genus level for the comparison
# groups reported in the manuscript (compartment, and host H vs T), producing
# the differential taxa table (Table S6).
# Input : ../data/taxa_relative_abundance.xlsx (Sheet1 = counts, Sheet3 = proportions),
#         ../data/metadata.csv
# Output: ../output/TableS6_differential_taxa.csv
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({ library(readxl); library(vegan); library(ALDEx2) })

data_dir <- "data"
out_dir  <- "output"
dir.create(out_dir, showWarnings = FALSE)

meta <- read.csv(file.path(data_dir, "metadata.csv"), stringsAsFactors = FALSE)

mk <- function(df) {
  m <- as.matrix(df[, -1]); mode(m) <- "numeric"
  rownames(m) <- df[[1]]
  if (anyNA(m)) stop("Non-numeric values found in abundance table")
  m
}
raw1 <- read_excel(file.path(data_dir, "taxa_relative_abundance.xlsx"), sheet = "Sheet1")
raw3 <- read_excel(file.path(data_dir, "taxa_relative_abundance.xlsx"), sheet = "Sheet3")
CNT  <- mk(raw1)
PROP <- mk(raw3)

stopifnot(identical(rownames(CNT), rownames(PROP)))
meta <- meta[match(colnames(CNT), meta$SAMPLE_ID), ]

# ---- ALDEx2 helper (version-adaptive named arguments) ----
aldex_fit <- function(x, g) {
  x <- round(x); storage.mode(x) <- "integer"
  clr <- aldex.clr(reads = x, conds = as.character(g), mc.samples = 128,
                   denom = "all", verbose = FALSE)
  ft <- names(formals(aldex.ttest))
  tt <- if ("conds" %in% ft) aldex.ttest(clr = clr, conds = as.character(g), paired.test = FALSE)
        else aldex.ttest(clr = clr, paired.test = FALSE)
  ef <- aldex.effect(clr = clr, verbose = FALSE)
  list(tt = tt, ef = ef)
}

run_da <- function(cnt, prop, meta, var, lv, tag) {
  keep <- meta[[var]] %in% lv
  x <- cnt[, keep, drop = FALSE]; x <- x[rowSums(x) > 0, , drop = FALSE]
  g <- factor(meta[[var]][keep], levels = lv)
  fit <- aldex_fit(x, g)
  tt <- fit$tt; ef <- fit$ef
  res <- data.frame(taxon = rownames(x), tt, ef, check.names = FALSE)
  res$mean_lv1 <- rowMeans(prop[rownames(x), meta[[var]][keep] == lv[1], drop = FALSE])
  res$mean_lv2 <- rowMeans(prop[rownames(x), meta[[var]][keep] == lv[2], drop = FALSE])
  res$log2FC <- log2((res$mean_lv2 + 1e-6) / (res$mean_lv1 + 1e-6))
  res$direction <- ifelse(res$log2FC > 0, paste0("higher_in_", lv[2]),
                          paste0("higher_in_", lv[1]))
  res$sig <- res$we.eBH < 0.05 & abs(res$effect) >= 1
  res$sig[is.na(res$sig)] <- FALSE
  res$comparison <- tag
  res[, c("comparison", "taxon", "mean_lv1", "mean_lv2", "log2FC",
          "effect", "we.ep", "we.eBH", "direction", "sig")]
}

res_comp <- run_da(CNT, PROP, meta, "Compartment", c("Rhizosphere", "Sediment"), "Rhizosphere_vs_Sediment")
res_host <- run_da(CNT, PROP, meta, "Species",
                   c("Halophila_beccarii", "Thalassia_hemprichii"), "Halophila_vs_Thalassia")

tabS6 <- rbind(res_comp, res_host)
write.csv(tabS6, file.path(out_dir, "TableS6_differential_taxa.csv"), row.names = FALSE)

cat("Done: TableS6_differential_taxa.csv\n")
cat("Compartment sig taxa:", sum(res_comp$sig), "| Host sig taxa:", sum(res_host$sig), "\n")
