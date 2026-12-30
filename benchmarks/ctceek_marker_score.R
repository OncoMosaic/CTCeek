# ctceek_marker_score.R - descriptive marker scores of CTCeek (v1.2), and their evaluation.
# The app's UCell scores (per-cell, rank-based; independent of the other uploaded cells), on raw RNA counts, with the app's gene lists
# (GENE_LISTS of app.R, read from data/ctceek_gene_lists_v1.2.tsv): CTC (the replicated pan-CTC markers of the paper), TM4SF1/TNFRSF12A
# (state-independent markers) and epithelial; the endothelial genes give a separate flag (possible circulating endothelial cell).
# Descriptive only: it does not change the CTCeek label.
#
# Usage: Rscript ctceek_marker_score.R            (runs the evaluation below)
#        source("ctceek_marker_score.R") with EVAL <- FALSE set beforehand to load the function only
if (!exists("CTCEEK_REPO_DIR")) source(Sys.getenv("CTCEEK_CONFIG", file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "config.R")))   # config.R of the repository (or CTCEEK_CONFIG)
suppressMessages({ library(Seurat); library(UCell) })
source(file.path(CTCEEK_REPO_DIR, "benchmarks", "ctceek_app_env.R")); ctceek_load_app(CTCEEK_APP)
SIGNATURES <- list(CTC = GENE_LISTS$CTC, pan_state = GENE_LISTS$PAN_STATE, epithelial = GENE_LISTS$EPI)
ENDO_GENES <- GENE_LISTS$FLAG_ENDO
ENDO_MIN <- local({ b <- as.list(body(compute_marker_scores))           # FLAG_MIN of compute_marker_scores() in app.R
  e <- b[vapply(b, function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("FLAG_MIN")), TRUE)]
  stopifnot(length(e) == 1); eval(e[[1]][[3]]) })

rna_counts <- function(obj) {                       # all RNA count layers, joined by column
  ls <- Layers(obj, assay = "RNA", search = "counts")
  if (length(ls) == 1) return(LayerData(obj, assay = "RNA", layer = ls))
  do.call(cbind, lapply(ls, function(l) LayerData(obj, assay = "RNA", layer = l)))
}

ctceek_marker_score <- function(counts) {
  allg <- c(sub("-$", "", unlist(SIGNATURES)), ENDO_GENES)
  miss <- setdiff(allg, rownames(counts))
  if (length(miss)) warning("Genes absent from the matrix: ", paste(unique(miss), collapse = ", "))
  sig <- lapply(SIGNATURES, function(g) g[sub("-$", "", g) %in% rownames(counts)])
  sc <- ScoreSignatures_UCell(counts, features = sig, ncores = 1)
  out <- data.frame(cell = colnames(counts), row.names = NULL)
  for (nm in names(sig)) {
    out[[paste0(nm, "_score")]] <- round(sc[colnames(counts), paste0(nm, "_UCell")], 4)
    up <- sig[[nm]][!grepl("-$", sig[[nm]])]                 # detection count: up genes only
    out[[paste0(nm, "_detected")]] <- Matrix::colSums(counts[up, , drop = FALSE] > 0)
  }
  eg <- intersect(ENDO_GENES, rownames(counts))
  out$endothelial_genes_detected <- Matrix::colSums(counts[eg, , drop = FALSE] > 0)
  out$CDH5_detected <- if ("CDH5" %in% eg) as.vector(counts["CDH5", ] > 0) else NA
  out$endothelial_flag <- out$endothelial_genes_detected >= ENDO_MIN
  out
}

if (!exists("EVAL") || isTRUE(EVAL)) {
  auc <- function(pos, neg) {                      # Mann-Whitney AUC
    r <- rank(c(pos, neg)); n1 <- length(pos); n0 <- length(neg)
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }
  res <- list()
  add <- function(set, group, counts, use) {
    d <- ctceek_marker_score(counts); d$set <- set; d$group <- group; d$use <- use
    res[[length(res) + 1]] <<- d; cat(set, "/", group, ":", nrow(d), "\n")
  }

  # 1. Reference: the candidates of the final integration by ctc_class (all-gene counts, COUNTS_ALL_FILE) and the PBMCs (pbmcsca)
  md <- readRDS(INTEGRATED_FILE)@meta.data; md <- md[!as.character(md$ctc_class) %in% "PBMC", , drop = FALSE]
  if (!identical(unname(tools::md5sum(COUNTS_ALL_FILE)), COUNTS_ALL_MD5)) stop("COUNTS_ALL_FILE md5 differs from COUNTS_ALL_MD5")
  ca <- utils::read.table(COUNTS_ALL_FILE, header = TRUE, row.names = 1, stringsAsFactors = FALSE, check.names = TRUE, sep = "\t")
  m <- Matrix::Matrix(as.matrix(ca[, rownames(md)]), sparse = TRUE); rm(ca); gc(); grp <- as.character(md$ctc_class)
  for (gname in unique(grp)) add("reference", gname, m[, grp == gname, drop = FALSE], "discovery")
  pb <- readRDS(PBMCSCA_FILE)
  add("reference", "PBMC", rna_counts(pb), "discovery"); rm(pb, m); gc()

  # 2. External cohort: the 90 sorted CTCs (marker replication; the profiles of the v1.2 benchmark predictions) and the other 46 (independent)
  ext <- readRDS(EXT_CTC136_FILE)
  m <- rna_counts(ext)
  p90 <- read.csv(BENCH_90_FILE)$Cell_Barcode
  stopifnot(length(p90) == 90, all(p90 %in% colnames(m)))
  add("GSE255889", "90 sorted CTCs", m[, p90], "marker replication")
  rest <- setdiff(colnames(m), p90)
  g46 <- ifelse(grepl("^GSE295441", rest), "GSE295441", ifelse(grepl("DN$", rest), "GSE255889 DN",
         ifelse(grepl("BRx68", rest), "GSE255889 BRx68", ifelse(grepl("WBC", rest), "GSE255889 donor WBC", "other"))))
  for (gname in unique(g46)) add("136 superset, other", gname, m[, rest[g46 == gname], drop = FALSE], "independent")
  rm(ext, m); gc()

  # 3. PBMC sets
  ctceek_check_inputs(c(HEALTHY_PBMC_FILE, PREECLAMPSIA_PBMC_FILE))
  hp <- ctceek_read_input(HEALTHY_PBMC_FILE); if (ncol(hp) != 43623) stop("HEALTHY_PBMC_FILE must have 43,623 cells (Healthy_PBMC_original.rds); found ", ncol(hp))
  add("Healthy PBMC", "PBMC", rna_counts(hp), "marker selection"); rm(hp); gc()
  pp <- ctceek_read_input(PREECLAMPSIA_PBMC_FILE); if (ncol(pp) != 55662) stop("PREECLAMPSIA_PBMC_FILE must have 55,662 cells (Preeclampsia_PBMC_original.rds); found ", ncol(pp))
  add("Preeclampsia PBMC", "PBMC", rna_counts(pp), "independent"); rm(pp); gc()
  suppressMessages(library(SeuratData))
  add("pbmc3k", "PBMC", rna_counts(UpdateSeuratObject(LoadData("pbmc3k"))), "independent")

  d <- do.call(rbind, res)
  write.csv(d, file.path(CTCEEK_OUT_DIR, "marker_score_cells.csv"), row.names = FALSE)

  sink(file.path(CTCEEK_OUT_DIR, "marker_score_summary.txt"), split = TRUE)
  for (nm in names(SIGNATURES)) cat(nm, "(", length(SIGNATURES[[nm]]), "):", SIGNATURES[[nm]], "\n")
  cat("Endothelial flag: >=", ENDO_MIN, "of", ENDO_GENES, "\n")
  for (nm in names(SIGNATURES)) {
    v <- paste0(nm, "_score"); k <- paste0(nm, "_detected")
    cat("\n==", nm, "score\n")
    s <- do.call(rbind, lapply(split(d, list(d$set, d$group), drop = TRUE), function(x) data.frame(
      set = x$set[1], group = x$group[1], use = x$use[1], n = nrow(x),
      q25 = quantile(x[[v]], .25), median = median(x[[v]]), q75 = quantile(x[[v]], .75), max = max(x[[v]]),
      detected_median = median(x[[k]]))))
    print(s[order(-s$median), ], row.names = FALSE)
  }
  cat("\n== Endothelial genes\n")
  e <- do.call(rbind, lapply(split(d, list(d$set, d$group), drop = TRUE), function(x) data.frame(
    set = x$set[1], group = x$group[1], n = nrow(x), CDH5_pct = round(100 * mean(x$CDH5_detected), 1),
    any_pct = round(100 * mean(x$endothelial_genes_detected >= 1), 1),
    flag_pct = round(100 * mean(x$endothelial_flag), 2), flag_n = sum(x$endothelial_flag))))
  print(e, row.names = FALSE)
  sc <- function(set, group, nm) d[[paste0(nm, "_score")]][d$set == set & d$group == group]
  pb <- list(c("reference", "PBMC"), c("Healthy PBMC", "PBMC"), c("Preeclampsia PBMC", "PBMC"), c("pbmc3k", "PBMC"))
  pos <- list(c("reference", "high-confidence CTC"), c("reference", "stable co-clustered CTC"), c("GSE255889", "90 sorted CTCs"))
  cat("\n== AUC against each PBMC set and against the reference platelet-rich profiles\n")
  tab <- expand.grid(signature = names(SIGNATURES), positives = sapply(pos, paste, collapse = ": "), stringsAsFactors = FALSE)
  for (j in seq_along(pb)) tab[[pb[[j]][1]]] <- NA
  tab$platelet_rich <- NA
  for (i in seq_len(nrow(tab))) {
    pp <- pos[[match(tab$positives[i], sapply(pos, paste, collapse = ": "))]]
    x <- sc(pp[1], pp[2], tab$signature[i])
    for (j in seq_along(pb)) tab[i, pb[[j]][1]] <- round(auc(x, sc(pb[[j]][1], pb[[j]][2], tab$signature[i])), 3)
    tab$platelet_rich[i] <- round(auc(x, sc("reference", "platelet-rich", tab$signature[i])), 3)
  }
  print(tab, row.names = FALSE)

  cat("\n== 90 external CTCs: scores by CTCeek call (v1.2 benchmark predictions) (median)\n")
  p <- read.csv(BENCH_90_FILE)
  x <- merge(d[d$group == "90 sorted CTCs", ], p[, c("Cell_Barcode", "Predicted_Cell_Type", "CTC_supported")], by.x = "cell", by.y = "Cell_Barcode")
  print(aggregate(x[paste0(names(SIGNATURES), "_score")], x[c("Predicted_Cell_Type", "CTC_supported")], function(v) round(median(v), 3)))
  cat("\n"); print(sessionInfo())
  sink()
}
