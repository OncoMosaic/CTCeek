# ctceek_size_test.R - wall time of the CTCeek app pipeline for one query size (v1.2: reference files ANCHOR_REF_FILE, SINGLER_REF_FILE of config.R).
# Same steps and arguments as app.R (QC subset, SCTransform, PCA, PrepSCTFindMarkers, FindTransferAnchors,
# MapQuery, SingleR, marker scores, support rule); functions and constants are evaluated from app.R (benchmarks/ctceek_app_env.R).
# The query keeps only its RNA counts, so SCTransform always runs (as for a counts-only upload).
# Usage (app.R read from CTCEEK_APP):
#   Rscript ctceek_size_test.R <query.rds> <n_cells> [threads=8] [qc=1]
# Appends one line to size_test_timings.csv.
if (!exists("CTCEEK_REPO_DIR")) source(Sys.getenv("CTCEEK_CONFIG", file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "config.R")))   # config.R of the repository (or CTCEEK_CONFIG)
suppressMessages({ library(Seurat); library(UCell) })
args <- commandArgs(trailingOnly = TRUE)
IN <- args[1]; N <- as.integer(args[2])
THREADS <- if (length(args) >= 3) as.integer(args[3]) else 8L
QC <- if (length(args) >= 4) args[4] == "1" else TRUE
source(file.path(CTCEEK_REPO_DIR, "benchmarks", "ctceek_app_env.R")); ctceek_load_app(CTCEEK_APP)
stopifnot(N <= MAX_QUERY_CELLS)
tm <- list(); tic <- function(k, expr) { t0 <- proc.time()[["elapsed"]]; v <- force(expr)
  tm[[k]] <<- round(proc.time()[["elapsed"]] - t0, 1); cat(k, tm[[k]], "s\n"); v }

ref  <- tic("load_anchor_ref",  readRDS(ANCHOR_REF_FILE))
ref  <- tic("prepare_anchor_ref", {                     # as at app start: SCT default assay, reference PCA
  r <- UpdateSeuratObject(ref); DefaultAssay(r) <- "SCT"
  RunPCA(r, assay = "SCT", verbose = FALSE, npcs = safe_npcs(r, assay = "SCT", requested = 50)) })
sref <- tic("load_singler_ref", readRDS(SINGLER_REF_FILE))

q <- readRDS(IN); DefaultAssay(q) <- "RNA"
q <- DietSeurat(q, assays = "RNA", layers = grep("^counts", Layers(q, assay = "RNA"), value = TRUE))
set.seed(42); if (ncol(q) > N) q <- q[, sample(colnames(q), N)]
n_in <- ncol(q)
if (QC) { keep <- qc_pass_cells(q); if (length(keep) < ncol(q)) q <- subset(q, cells = keep) }
n_run <- ncol(q); cat("cells uploaded:", n_in, "; after QC:", n_run, "; SingleR threads:", THREADS, "\n")

q <- tic("sctransform", SCTransform(q, assay = "RNA", verbose = FALSE))
DefaultAssay(q) <- "SCT"
q <- tic("pca", RunPCA(q, assay = "SCT", verbose = FALSE, npcs = min(50, min(ncol(q), nrow(q)) - 2)))
q <- tic("prep_sct_markers", PrepSCTFindMarkers(q, verbose = FALSE))

feat <- intersect(VariableFeatures(ref), VariableFeatures(q))
max_dims <- min(50, if ("pca" %in% Reductions(ref)) ncol(Embeddings(ref[["pca"]])) else 30, ncol(Embeddings(q[["pca"]])))
anchors <- tic("find_anchors", FindTransferAnchors(reference = ref, query = q, normalization.method = "SCT",
  recompute.residuals = TRUE, features = feat, reference.reduction = "pca", dims = 1:max_dims,
  k.score = min(30, ncol(q) - 1, ncol(ref) - 1)))
rd <- setNames(as.vector(ref$CTCeek_label), colnames(ref))
umap_model <- if ("umap.scanorama" %in% Reductions(ref)) "umap.scanorama" else "umap"
mq <- tic("map_query", MapQuery(anchorset = anchors, reference = ref, query = q, refdata = list(CTCeek_label = rd),
  reference.reduction = "pca", reduction.model = umap_model, transferdata.args = list(k.weight = min(20, ncol(q) - 1))))

sr <- tic("singler", ctceek_singler_label(mq, sref, threads = THREADS))
mq <- AddMetaData(mq, sr); mq$CTCeek_final_prediction <- sr[colnames(mq), "SingleR_label"]
sc <- tic("marker_scores", compute_marker_scores(mq)); mq <- AddMetaData(mq, sc)
mq$CTC_supported <- tic("support_rule", add_ctc_support(mq@meta.data))

tot <- sum(unlist(tm[!names(tm) %in% c("load_anchor_ref", "prepare_anchor_ref", "load_singler_ref")]))
cat("analysis total (excluding reference loading and PCA, done once at app start):", round(tot, 1), "s\n")
row <- data.frame(file = basename(IN), n_uploaded = n_in, n_after_qc = n_run, threads = THREADS, qc = QC,
                  as.data.frame(tm), analysis_total_s = round(tot, 1), supported = sum(mq$CTC_supported %in% TRUE))
out <- "size_test_timings.csv"
write.table(row, out, sep = ",", row.names = FALSE, append = file.exists(out), col.names = !file.exists(out))
