# ctceek_singler.R - benchmark of the CTCeek label (v1.2; SingleR, as in app.R), compared with the anchor
# mapping. SingleR scores each cell on its own (rank correlation with the reference), so a call does
# not depend on the other cells of the query. Marker scores and the CTC support rule are evaluated
# from app.R itself, so they are identical to the app.
# Usage: Rscript ctceek_singler.R      (app.R read from CTCEEK_APP; anchor labels of the 90 and the 46 from the v1.2 benchmark predictions in bench/)
# SingleR is called as SingleR::SingleR and NOT attached: library(SingleR) attaches
# SummarizedExperiment, whose Assays() masks Seurat's and breaks compute_marker_scores().
if (!exists("CTCEEK_REPO_DIR")) source(Sys.getenv("CTCEEK_CONFIG", file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "config.R")))   # config.R of the repository (or CTCEEK_CONFIG)
suppressMessages({ library(Seurat); library(UCell) })
stopifnot(requireNamespace("SingleR", quietly = TRUE), requireNamespace("scran", quietly = TRUE))
set.seed(42)

# ---- the app's definitions (benchmarks/ctceek_app_env.R) -----------------------
source(file.path(CTCEEK_REPO_DIR, "benchmarks", "ctceek_app_env.R")); ctceek_load_app(CTCEEK_APP)
stopifnot(exists("compute_marker_scores"), exists("add_ctc_support"), exists("ctceek_singler_label"))
TARGET <- CTC_LABEL
THREADS <- as.integer(Sys.getenv("CTCEEK_THREADS", "1"))   # SingleR threads, e.g. CTCEEK_THREADS=16 Rscript ...
cat("SingleR threads:", THREADS, "\n")

# ---- reference: the app's SingleR reference file (build_singler_reference.R) ----------
SREF <- Sys.getenv("CTCEEK_SREF", SINGLER_REF_FILE)   # alternative reference for tests
TAG  <- Sys.getenv("CTCEEK_TAG", "")                                                                    # suffix for output names
cat("SingleR reference:", SREF, "\n")
sref <- readRDS(SREF)
cat("Reference:", ncol(sref$logcounts), "cells,", nrow(sref$logcounts), "genes\n"); print(table(sref$labels))

# ---- queries -----------------------------------------------------------------
ext <- readRDS(EXT_CTC136_FILE)
stopifnot(is.character(Assays(ext)))                 # Seurat's Assays() is the one in use
p90 <- read.csv(BENCH_90_FILE)$Cell_Barcode
queries <- list(
  ext90        = list(obj = ext[, p90], bench = BENCH_90_FILE),
  ext136_other = list(obj = ext[, setdiff(colnames(ext), p90)], bench = BENCH_46_FILE),
  healthy_QC   = list(obj = HEALTHY_PBMC_QC_FILE, bench = NA),
  preecl_QC    = list(obj = PREECLAMPSIA_PBMC_QC_FILE, bench = NA),
  pbmc3k       = list(obj = "SeuratData:pbmc3k", bench = NA),
  atlas        = list(obj = ATLAS_FILE, bench = NA),
  gse171555    = list(obj = GSE171555_FILE, bench = NA),
  gse171555_all = list(obj = GSE171555_ALL_FILE, bench = NA),
  gse171555_QC  = list(obj = GSE171555_QC_FILE, bench = NA))
# ONLY: optional command-line subset of queries, e.g.  Rscript ctceek_singler.R atlas
ONLY <- commandArgs(trailingOnly = TRUE); if (length(ONLY)) queries <- queries[intersect(names(queries), ONLY)]
.qf <- unlist(lapply(queries, function(q) if (is.character(q$obj) && !startsWith(q$obj, "SeuratData:")) q$obj))
ctceek_check_inputs(.qf)   # every input file present and listed before the first query runs

res <- list()
PARTS <- paste0("singler_parts", if (nzchar(TAG)) paste0("_", TAG) else ""); dir.create(PARTS, showWarnings = FALSE)
RESUME <- Sys.getenv("CTCEEK_RESUME", "0") == "1"   # CTCEEK_RESUME=1 reuses finished queries from singler_parts/
for (q in names(queries)) {
  part <- file.path(PARTS, paste0(q, ".rds"))
  if (RESUME && file.exists(part)) { res[[q]] <- readRDS(part); cat(q, ": reused", part, "\n"); next }
  o <- queries[[q]]$obj
  if (is.character(o)) o <- if (startsWith(o, "SeuratData:")) {
    suppressMessages(library(SeuratData)); UpdateSeuratObject(LoadData(sub("^SeuratData:", "", o))) } else ctceek_read_input(o)   # md5-checked (Stage C4)
  n_expected <- c(healthy_QC = 1147, preecl_QC = 1309)   # QC-filtered GSE192693 PBMC files
  if (q %in% names(n_expected) && ncol(o) != n_expected[[q]]) stop(q, ": expected ", n_expected[[q]], " cells, found ", ncol(o))
  sr <- ctceek_singler_label(o, sref, threads = THREADS)    # identical to the app (threads do not change labels)
  stopifnot(nrow(sr) == ncol(o))
  d <- data.frame(set = q, Cell_Barcode = rownames(sr), SingleR = sr$SingleR_label,
                  SingleR_pruned = ifelse(sr$SingleR_low_confidence, NA, sr$SingleR_label), SingleR_delta = sr$SingleR_delta)
  sc <- compute_marker_scores(o); d <- cbind(d, sc[d$Cell_Barcode, ])
  sup_cols <- c("n_counts", "n_genes", "CTC_score", "epithelial_score", "TM4SF1_TNFRSF12A_score", "endothelial_flag", "stromal_flag")
  d$SingleR_CTC_supported <- add_ctc_support(cbind(lab = d$SingleR, d[, sup_cols]), label_col = "lab")
  d$SingleR_support_reason <- ctc_support_reason(cbind(lab = d$SingleR, d[, sup_cols]), label_col = "lab")
  b <- queries[[q]]$bench
  if (!is.na(b) && file.exists(b)) {
    a <- read.csv(b)[, c("Cell_Barcode", "Anchor_label")]; names(a)[2] <- "Anchor"   # anchor (display) label of the headless benchmark run
    stopifnot(setequal(a$Cell_Barcode, d$Cell_Barcode))          # same cells as the anchor run
    d <- merge(d, a, by = "Cell_Barcode")
    # anchor support recomputed here with the same function and score (no dependence on the bench file version)
    d$Anchor_CTC_supported <- add_ctc_support(cbind(lab = d$Anchor, d[, sup_cols]), label_col = "lab")
  } else { if (!is.na(b)) cat("  anchor file not found:", b, "\n"); d$Anchor <- NA; d$Anchor_CTC_supported <- NA }
  if ("cell_type" %in% colnames(o@meta.data)) d$cell_type <- as.character(o@meta.data[d$Cell_Barcode, "cell_type"])
  res[[q]] <- d; saveRDS(d, part); cat(q, ":", nrow(d), "cells\n"); rm(o, sr); gc()
}
d <- do.call(rbind, lapply(res, function(x) { for (k in setdiff(unique(unlist(lapply(res, names))), names(x))) x[[k]] <- NA; x }))
OUTP <- paste0(if (length(ONLY)) paste0("singler_comparison_", paste(ONLY, collapse = "_")) else "singler_comparison", if (nzchar(TAG)) paste0("_", TAG) else "")
write.csv(d, paste0(OUTP, "_cells.csv"), row.names = FALSE)

# ---- summary -----------------------------------------------------------------
ci <- function(k, n) { x <- binom.test(k, n)$conf.int; sprintf("%d of %d = %.2f%% (95%% CI %.2f-%.2f%%)", k, n, 100 * k / n, 100 * x[1], 100 * x[2]) }
sink(paste0(OUTP, "_summary.txt"), split = TRUE)
cat("SingleR as in app.R (ctceek_singler_label: de.method = wilcox, fine.tune = TRUE, trained per query on the shared genes)\n",
    "on", basename(SREF), "(raw counts of the reference cells, log-normalised); queries log-normalised per cell. Support rule as app.R (CTC_SCORE_MIN =",
    CTC_SCORE_MIN, "; EPI_SCORE_MIN =", EPI_SCORE_MIN, "; QC: >", QC_MIN_COUNTS, "counts and >", QC_MIN_GENES, "genes). SingleR threads:", THREADS, "\n")
for (q in names(res)) {
  x <- res[[q]]; n <- nrow(x); cat("\n==", q, "\n")
  print(sort(table(x$SingleR), decreasing = TRUE))
  cat("pruned (low-confidence) labels:", sum(is.na(x$SingleR_pruned)), "\n")
  cat("SingleR CTC calls:   ", ci(sum(x$SingleR %in% TARGET), n), "\n")
  cat("SingleR supported:   ", ci(sum(x$SingleR_CTC_supported %in% TRUE), n), "\n")
  cat("  of them", PLATELET_COATED_LABEL, "(", PLATELET_LABEL, "label):", sum(x$SingleR %in% PLATELET_LABEL & x$SingleR_CTC_supported %in% TRUE), "\n")
  if (any(!is.na(x$SingleR_support_reason))) { cat("SingleR CTC calls by support reason:\n"); print(sort(table(x$SingleR_support_reason), decreasing = TRUE)) }
  if (any(!is.na(x$Anchor))) {
    cat("Anchor CTC calls:    ", ci(sum(x$Anchor %in% TARGET), n), "\n")
    cat("Anchor supported:    ", ci(sum(x$Anchor_CTC_supported %in% TRUE), n), "\n")
    cat("Label agreement SingleR vs anchors:", sum(x$SingleR == x$Anchor, na.rm = TRUE), "of", sum(!is.na(x$Anchor)), "\n")
    print(table(SingleR = ifelse(x$SingleR %in% TARGET, x$SingleR, "other"),
                Anchor = ifelse(x$Anchor %in% TARGET, x$Anchor, "other")))
  }
}
if (!is.null(res$atlas)) {
  a <- res$atlas; cls <- function(v) ifelse(v %in% TARGET, v, "other")
  cat("\n== Atlas (tissue cells; every CTC call is a false positive), by cell type\n")
  for (k in c("SingleR", "Anchor")) if (any(!is.na(a[[k]]))) {
    cat("\n", k, "label\n"); print(table(cell_type = a$cell_type, call = cls(a[[k]])))
    cat(k, "supported CTC calls by cell type\n"); print(table(cell_type = a$cell_type, supported = a[[paste0(k, "_CTC_supported")]] %in% TRUE))
  }
}
if (is.null(res$ext90)) { cat("\n"); print(sessionInfo()); sink(); quit(save = "no") }
cat("\n== 90 external profiles: calls against copy number (CopyKAT aneuploid and SCEVAN tumour, as Supplementary Table 19)\n")
x <- res$ext90; cn <- ext@meta.data[x$Cell_Barcode, ]
x$both_aneuploid <- as.character(cn$copykat.pred) == "aneuploid" & grepl("^tum", as.character(cn$class), ignore.case = TRUE)
for (k in intersect(c("SingleR", "Anchor"), names(x)[colSums(!is.na(x)) > 0])) {
  cat("\n", k, "\n"); print(table(call = x[[k]], aneuploid_by_both = x$both_aneuploid))
  s <- x[[paste0(k, "_CTC_supported")]] %in% TRUE
  cat("supported CTC calls:", sum(s), "; of them aneuploid by both:", sum(s & x$both_aneuploid), "of", sum(x$both_aneuploid), "\n")
}
cat("\n== 46 other profiles of the 136, by group\n")
y <- res$ext136_other
grp <- ifelse(grepl("^GSE295441", y$Cell_Barcode), "GSE295441", ifelse(grepl("DN$", y$Cell_Barcode), "GSE255889 DN",
       ifelse(grepl("BRx68", y$Cell_Barcode), "GSE255889 BRx68", ifelse(grepl("WBC", y$Cell_Barcode), "GSE255889 donor WBC", "other"))))
print(table(group = grp, SingleR = ifelse(y$SingleR %in% TARGET, y$SingleR, "other")))
cat("supported:\n"); print(table(group = grp, supported = y$SingleR_CTC_supported %in% TRUE))
cat("\n"); print(sessionInfo())
sink()
