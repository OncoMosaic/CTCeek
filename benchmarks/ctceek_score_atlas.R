# ctceek_score_atlas.R - scores every cell of the atherosclerosis atlas with the CTCeek marker
# scores (ctceek_marker_score.R), as a control with known endothelial, stromal and immune cells.
# Usage: Rscript ctceek_score_atlas.R      (ctceek_marker_score.R read from the benchmarks folder)
if (!exists("CTCEEK_REPO_DIR")) source(Sys.getenv("CTCEEK_CONFIG", file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "config.R")))   # config.R of the repository (or CTCEEK_CONFIG)
EVAL <- FALSE
source(file.path(CTCEEK_REPO_DIR, "benchmarks", "ctceek_marker_score.R"))

ATLAS <- ATLAS_FILE
OUT   <- file.path(CTCEEK_OUT_DIR, "marker_score_atlas")

obj <- ctceek_read_input(ATLAS)
m <- LayerData(obj, assay = "RNA", layer = "counts")
x <- m@x[seq_len(min(1e5, length(m@x)))]
cat("Atlas:", ncol(m), "cells,", nrow(m), "genes; counts layer integer:", all(x == round(x)),
    "; median counts per cell:", median(Matrix::colSums(m)), "\n")
stopifnot(all(x == round(x)))                       # scores are defined on raw counts

d <- ctceek_marker_score(m)
md <- obj@meta.data[d$cell, ]
d$cell_type <- as.character(md$cell_type); d$cell_type_level2 <- as.character(md$cell_type_level2)
d$dataset <- as.character(md$dataset)
d$EPCAM <- as.vector(m["EPCAM", d$cell]); d$KRT8_18_19 <- Matrix::colSums(m[c("KRT8", "KRT18", "KRT19"), d$cell])
write.csv(d, paste0(OUT, "_cells.csv"), row.names = FALSE)

auc <- function(pos, neg) { r <- rank(c(pos, neg)); n1 <- length(pos); (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * length(neg)) }
sig <- sub("_score$", "", grep("_score$", names(d), value = TRUE))
summ <- function(by) {
  for (s in sig) {
    cat("\n==", s, "score by", by, "\n")
    t <- do.call(rbind, lapply(split(d, d[[by]]), function(z) data.frame(
      group = z[[by]][1], n = nrow(z), q25 = quantile(z[[paste0(s, "_score")]], .25),
      median = median(z[[paste0(s, "_score")]]), q75 = quantile(z[[paste0(s, "_score")]], .75),
      max = max(z[[paste0(s, "_score")]]), detected_median = median(z[[paste0(s, "_detected")]]))))
    print(t[order(-t$median), ], row.names = FALSE)
  }
}

sink(paste0(OUT, "_summary.txt"), split = TRUE)
cat("Atlas:", ATLAS, "\n")
for (nm in names(SIGNATURES)) cat(nm, ":", SIGNATURES[[nm]], "\n")
cat("Endothelial flag: >=", ENDO_MIN, "of", ENDO_GENES, "\n")

cat("\n== Endothelial genes by cell type (flag sensitivity = endothelial cell row)\n")
e <- function(by) do.call(rbind, lapply(split(d, d[[by]]), function(z) data.frame(
  group = z[[by]][1], n = nrow(z), CDH5_pct = round(100 * mean(z$CDH5_detected), 1),
  any_pct = round(100 * mean(z$endothelial_genes_detected >= 1), 1),
  ge2_pct = round(100 * mean(z$endothelial_genes_detected >= 2), 1),
  ge3_pct = round(100 * mean(z$endothelial_genes_detected >= 3), 1),
  genes_median = median(z$endothelial_genes_detected))))
print(e("cell_type"), row.names = FALSE)
cat("\nEndothelial subtypes (cell_type_level2)\n")
ec <- d$cell_type == "endothelial cell"
print(do.call(rbind, lapply(split(d[ec, ], d$cell_type_level2[ec]), function(z) data.frame(
  group = z$cell_type_level2[1], n = nrow(z), CDH5_pct = round(100 * mean(z$CDH5_detected), 1),
  ge2_pct = round(100 * mean(z$endothelial_genes_detected >= 2), 1)))), row.names = FALSE)
cat("\nEndothelial cells flagged, by dataset\n")
print(do.call(rbind, lapply(split(d[ec, ], d$dataset[ec]), function(z) data.frame(
  dataset = z$dataset[1], n = nrow(z), ge2_pct = round(100 * mean(z$endothelial_genes_detected >= 2), 1)))), row.names = FALSE)

summ("cell_type")

cat("\n== Epithelial-like cells: EPCAM and a keratin (KRT8/18/19) detected\n")
ep <- d$EPCAM > 0 & d$KRT8_18_19 > 0
print(table(cell_type = d$cell_type, EPCAM_and_keratin = ep))
if (any(ep)) { cat("Scores of these cells (median):\n"); print(round(sapply(d[ep, paste0(sig, "_score")], median), 3)) }

# Comparison with the CTC groups of the main evaluation, if available
f <- file.path(CTCEEK_OUT_DIR, "marker_score_cells.csv")
if (file.exists(f)) {
  r <- read.csv(f)
  pos <- list(`reference high-confidence CTC` = r$set == "reference" & r$group == "high-confidence CTC",
              `reference stable co-clustered CTC` = r$set == "reference" & r$group == "stable co-clustered CTC",
              `90 external CTCs` = r$group == "90 sorted CTCs")
  for (s in intersect(sig, sub("_score$", "", grep("_score$", names(r), value = TRUE)))) {
    cat("\n==", s, "score: AUC of each CTC group (rows) against each atlas cell type (columns)\n")
    print(round(sapply(split(d[[paste0(s, "_score")]], d$cell_type), function(neg)
      sapply(pos, function(p) auc(r[p, paste0(s, "_score")], neg))), 3))
  }
} else cat("\n(marker_score_cells.csv not found: comparison with CTC groups skipped)\n")
cat("\n"); print(sessionInfo())
sink()
