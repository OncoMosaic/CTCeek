# ctceek_on_candidates.R - CTCeek call (SingleR label, marker scores, support rule; the app's functions, benchmarks/ctceek_app_env.R) on the
# candidate profiles of the paper's final integration, by ctc_class (high-confidence CTC, stable co-clustered CTC, borderline, platelet-rich,
# grouped with PBMCs). Counts: the realigned all-gene matrix (COUNTS_ALL_FILE, md5-checked; profile names as the paper reads them).
# The CTCs (high-confidence and stable co-clustered) are members of the SingleR reference (their rows are a self-check); the others are not.
# Usage (in a working folder): CTCEEK_THREADS=8 Rscript ctceek_on_candidates.R
if (!exists("CTCEEK_REPO_DIR")) source(Sys.getenv("CTCEEK_CONFIG", file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "config.R")))   # config.R of the repository (or CTCEEK_CONFIG)
suppressMessages({ library(Seurat); library(UCell) })
source(file.path(CTCEEK_REPO_DIR, "benchmarks", "ctceek_app_env.R")); ctceek_load_app(CTCEEK_APP)
THREADS <- as.integer(Sys.getenv("CTCEEK_THREADS", "8"))

md <- readRDS(INTEGRATED_FILE)@meta.data
md <- md[!as.character(md$ctc_class) %in% "PBMC", , drop = FALSE]; grp <- as.character(md$ctc_class)
cat("Candidates by ctc_class:\n"); print(table(grp)); stopifnot(!anyNA(grp))
if (!identical(unname(tools::md5sum(COUNTS_ALL_FILE)), COUNTS_ALL_MD5)) stop("COUNTS_ALL_FILE md5 differs from COUNTS_ALL_MD5")
ca <- utils::read.table(COUNTS_ALL_FILE, header = TRUE, row.names = 1, stringsAsFactors = FALSE, check.names = TRUE, sep = "\t")
stopifnot(all(rownames(md) %in% colnames(ca)))
o <- CreateSeuratObject(counts = Matrix::Matrix(as.matrix(ca[, rownames(md)]), sparse = TRUE), min.cells = 0, min.features = 0); rm(ca); gc()
sr <- ctceek_singler_label(o, readRDS(SINGLER_REF_FILE), threads = THREADS)
o <- AddMetaData(o, sr); o$CTCeek_final_prediction <- sr$SingleR_label
o <- AddMetaData(o, compute_marker_scores(o))
m <- o@meta.data
m$CTC_supported <- add_ctc_support(m); m$CTC_support_reason <- ctc_support_reason(m)
m$call <- ctceek_final_call(m$CTCeek_final_prediction, m$CTC_supported)
m$group <- grp[match(rownames(m), rownames(md))]; m$supported <- m$CTC_supported %in% TRUE

sink("ctceek_on_candidates_summary.txt", split = TRUE)
cat("== CTCeek call by ctc_class of the integration\n"); print(table(call = m$call, group = m$group))
cat("\n== Supported CTC calls (", CTC_LABEL, " or ", PLATELET_COATED_LABEL, ") by ctc_class\n", sep = ""); print(table(supported = m$supported, group = m$group))
for (g in setdiff(unique(m$group), c("high-confidence CTC", "stable co-clustered CTC"))) {
  cc <- m[m$group == g, ]
  cat("\n==", g, "(n =", nrow(cc), ")\nQC pass:", sum(cc$n_counts > QC_MIN_COUNTS & cc$n_genes > QC_MIN_GENES), "\n")
  cat("SingleR label:\n"); print(sort(table(cc$SingleR_label), decreasing = TRUE))
  cat("Support reasons:\n"); print(sort(table(cc$CTC_support_reason, useNA = "ifany"), decreasing = TRUE))
  cat("Score quantiles:\n"); print(sapply(cc[, c("CTC_score", "epithelial_score", "TM4SF1_TNFRSF12A_score")], quantile, c(.5, .75, .9, .95, .99, 1), na.rm = TRUE))
  for (k in intersect(c("copykat.pred", "class", "GSEaccession"), colnames(md))) { cat("\nsupported x", k, "\n"); print(table(md[rownames(cc), k], supported = cc$supported, useNA = "ifany")) }
}
sink()
write.csv(data.frame(Cell_Barcode = rownames(m), group = m$group, call = m$call, m[, intersect(c(SCORE_COLS, LABEL_COLS), colnames(m))]),
          "ctceek_on_candidates_predictions.csv", row.names = FALSE)
