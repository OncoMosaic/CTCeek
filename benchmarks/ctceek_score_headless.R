# ctceek_score_headless.R - CTCeek outside the app, with the app's own code: every top-level assignment of app.R before the UI (constants,
# gene lists, thresholds and the functions qc_pass_cells, ctceek_singler_label, compute_marker_scores, add_ctc_support, ctc_support_reason,
# safe_npcs, pick_ref_label_col) is evaluated from the app file, not copied. The steps the app runs inside its server (QC filter, query
# preprocessing, anchor mapping for the display label, SingleR label, scores, support, platelet-coated CTCs) are repeated here in the same
# order with the same arguments (app.R, server: analyze_trigger and umap_trigger observers); the output has the columns of the app's
# download (Cell_Barcode, Predicted_Cell_Type, then SCORE_COLS and LABEL_COLS present, in that order).
# Usage: Rscript ctceek_score_headless.R <app.R> <SingleR reference .rds> <anchor reference .rds or "none"> <query .rds> <output .csv> [qc_filter TRUE|FALSE]
#   qc_filter: the app's checkbox (default TRUE, as in the app). Anchor reference "none": no Anchor_label (the label is SingleR's in any case).
suppressMessages({ library(Seurat); library(UCell) })
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 5)
APP <- normalizePath(args[1]); SREF <- args[2]; AREF <- args[3]; QUERY <- args[4]; OUT <- args[5]
QC_FILTER <- if (length(args) >= 6) as.logical(args[6]) else TRUE
stopifnot(file.exists(APP), file.exists(SREF), file.exists(QUERY), !is.na(QC_FILTER))

# ---- the app's definitions (benchmarks/ctceek_app_env.R) ------------------------------------------------------------------------------
.this <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(.this)), "ctceek_app_env.R"))
app_defs <- ctceek_load_app(APP)
need <- c("MAX_QUERY_CELLS", "QC_MIN_COUNTS", "QC_MIN_GENES", "CTC_SCORE_MIN", "qc_pass_cells", "ctceek_singler_label", "compute_marker_scores",
          "add_ctc_support", "ctc_support_reason", "SCORE_COLS", "LABEL_COLS", "safe_npcs", "pick_ref_label_col", "SINGLER_THREADS")
if (length(setdiff(need, app_defs))) stop("not defined in ", APP, ": ", paste(setdiff(need, app_defs), collapse = ", "))
cat("App definitions from", APP, ":", length(app_defs), "objects\n")

# ---- reference files, as at the app's start-up ----------------------------------------------------------------------------------------
sref <- readRDS(SREF); stopifnot(is.list(sref), ncol(sref$logcounts) == length(sref$labels))
use_anchor <- !identical(AREF, "none")
if (use_anchor) {
  ref_obj <- UpdateSeuratObject(readRDS(AREF)); DefaultAssay(ref_obj) <- "SCT"
  ref_col <- if ("CTCeek_label" %in% colnames(ref_obj@meta.data)) "CTCeek_label" else pick_ref_label_col(ref_obj)
  ref_obj <- RunPCA(ref_obj, assay = "SCT", verbose = FALSE, npcs = safe_npcs(ref_obj, assay = "SCT", requested = 50))
  if (!"umap.scanorama" %in% names(ref_obj@reductions)) stop("'umap.scanorama' reduction not found in reference object.")
}

# ---- query: upload checks and QC filter (app: observeEvent(input$file), analyze_trigger) ------------------------------------------
q <- readRDS(QUERY)
if (ncol(q) > MAX_QUERY_CELLS) stop("the object has ", ncol(q), " cells; the limit is ", MAX_QUERY_CELLS)
n_up <- ncol(q)
if (QC_FILTER) {
  keep <- qc_pass_cells(q)
  if (length(keep) < 3) stop("only ", length(keep), " profiles pass the QC thresholds; at least 3 are needed")
  if (length(keep) < ncol(q)) q <- subset(q, cells = keep)
}
cat("Query:", n_up, "profiles uploaded,", ncol(q), "analysed (QC filter", QC_FILTER, ")\n")
if (!"SCT" %in% Assays(q)) q <- SCTransform(q, assay = "RNA", verbose = FALSE)
DefaultAssay(q) <- "SCT"
n_pcs <- min(50, min(ncol(q), nrow(q)) - 1); if (n_pcs < 2) stop("Too few cells/features to compute PCA.")
q <- RunPCA(q, assay = "SCT", verbose = FALSE, npcs = n_pcs)
q <- PrepSCTFindMarkers(q, verbose = FALSE)

# ---- anchor mapping (display label; app: umap_trigger observer) --------------------------------------------------------------------
if (use_anchor) {
  common <- intersect(VariableFeatures(ref_obj), VariableFeatures(q))
  if (length(common) < 200) stop("Low feature overlap between reference and query: ", length(common))
  k_score <- min(30, ncol(q) - 1, ncol(ref_obj) - 1); k_weight <- min(20, ncol(q) - 1)
  pcs_ref <- if ("pca" %in% Reductions(ref_obj)) ncol(Embeddings(ref_obj[["pca"]])) else 30
  pcs_q <- if ("pca" %in% Reductions(q)) ncol(Embeddings(q[["pca"]])) else 30
  max_dims <- min(50, pcs_ref, pcs_q); if (max_dims < 5) stop("Too few shared PCs for projection.")
  anchors <- FindTransferAnchors(reference = ref_obj, query = q, normalization.method = "SCT", recompute.residuals = TRUE,
                                 features = common, reference.reduction = "pca", dims = 1:max_dims, k.score = k_score)
  umap_model_name <- if ("umap.scanorama" %in% Reductions(ref_obj)) "umap.scanorama" else "umap"
  refdata_vec <- as.vector(ref_obj@meta.data[[ref_col]]); names(refdata_vec) <- colnames(ref_obj)
  q <- MapQuery(anchorset = anchors, reference = ref_obj, query = q, refdata = setNames(list(refdata_vec), ref_col),
                reference.reduction = "pca", reduction.model = umap_model_name, transferdata.args = list(k.weight = k_weight))
  pc <- intersect(c(ref_col, paste0("predicted.", ref_col)), colnames(q@meta.data))
  q$Anchor_label <- q[[pc[1]]]
}

# ---- label, scores, support (app: the same calls, in the same order) ----------------------------------------------------------------
sr <- tryCatch(ctceek_singler_label(q, sref, threads = SINGLER_THREADS), error = function(e) { message("SingleR label not computed: ", conditionMessage(e)); NULL })
if (!is.null(sr)) {
  q <- AddMetaData(q, sr); q$CTCeek_final_prediction <- sr[colnames(q), "SingleR_label"]; q$label_method <- "SingleR"
} else if (use_anchor) {
  q$CTCeek_final_prediction <- q$Anchor_label; q$label_method <- "anchors (SingleR failed)"
} else stop("SingleR failed and no anchor reference was given")
sc <- tryCatch(compute_marker_scores(q), error = function(e) { message("Marker scores not computed: ", conditionMessage(e)); NULL })
if (!is.null(sc)) q <- AddMetaData(q, sc)
if (all(c("n_counts", "n_genes") %in% colnames(q@meta.data))) q$QC_pass <- q$n_counts > QC_MIN_COUNTS & q$n_genes > QC_MIN_GENES
q$CTC_supported <- add_ctc_support(q@meta.data, min_score = CTC_SCORE_MIN)
q$CTC_support_reason <- ctc_support_reason(q@meta.data)
q$CTCeek_final_prediction <- ctceek_final_call(q$CTCeek_final_prediction, q$CTC_supported)

# ---- output: the app's download ---------------------------------------------------------------------------------------------------
md <- q@meta.data
df <- data.frame(Cell_Barcode = rownames(md), Predicted_Cell_Type = md$CTCeek_final_prediction)
sc_cols <- intersect(c(SCORE_COLS, LABEL_COLS), colnames(md))
if (length(sc_cols)) df <- cbind(df, md[, sc_cols, drop = FALSE])
write.csv(df, OUT, row.names = FALSE)
cat("Written:", OUT, "(", nrow(df), "profiles )\n"); print(table(df$Predicted_Cell_Type, df$CTC_supported, useNA = "ifany"))
