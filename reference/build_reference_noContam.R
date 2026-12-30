# build_reference_noContam.R - CTCeek v1.2 anchor reference (UMAP display only; it gives no label): the CTCs and the reference PBMCs of the
# paper's final integration (INTEGRATED_FILE, rerun_v3l). Labels from ctc_class: "CTC" = high-confidence CTC + stable co-clustered CTC;
# PBMCs (ctc_class "PBMC"): Azimuth level-2 cell type (predicted.celltype.l2). Borderline, platelet-rich and grouped-with-PBMCs profiles are
# not in the reference. No class count is typed in: the counts are computed and checked against the object's own ctc_class table.
# Usage: Rscript build_reference_noContam.R [input.rds] [output.rds]     Stops if any check fails; nothing is written in that case.
if (!exists("CTCEEK_REPO_DIR")) source(Sys.getenv("CTCEEK_CONFIG", file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "config.R")))   # config.R of the repository (or CTCEEK_CONFIG)
suppressMessages(library(Seurat))

args <- commandArgs(trailingOnly = TRUE)
IN  <- if (length(args) >= 1) args[1] else INTEGRATED_FILE
OUT <- if (length(args) >= 2) args[2] else file.path(CTCEEK_OUT_DIR, "CTCeek_reference_v1.2.rds")
dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)
CTC_CLASSES  <- c("high-confidence CTC", "stable co-clustered CTC")     # ctc_class values labelled "CTC" (decision 1 of Stage C2)
PBMC_CLASS   <- "PBMC"

o <- readRDS(IN)
stopifnot("ctc_class" %in% colnames(o@meta.data), "predicted.celltype.l2" %in% colnames(o@meta.data),
          "SCT" %in% Assays(o), length(o[["SCT"]]@SCTModel.list) == 1, length(VariableFeatures(o, assay = "SCT")) == 3000)
cls <- as.character(o$ctc_class); tab <- table(cls, useNA = "ifany"); print(tab)
if (anyNA(cls)) stop("ctc_class has NA values")

# ---- 1. Labels -------------------------------------------------------------
lab <- ifelse(cls %in% CTC_CLASSES, "CTC", ifelse(cls %in% PBMC_CLASS, as.character(o$predicted.celltype.l2), NA))
n_ctc <- sum(lab %in% "CTC"); n_pbmc <- sum(cls %in% PBMC_CLASS)
stopifnot(n_ctc == sum(tab[CTC_CLASSES]), n_pbmc == tab[[PBMC_CLASS]], !anyNA(lab[cls %in% PBMC_CLASS]),
          !any(lab[cls %in% PBMC_CLASS] %in% "CTC"))
cat("CTC:", n_ctc, "(", paste(paste(CTC_CLASSES, tab[CTC_CLASSES], sep = " "), collapse = " + "), ");", "PBMCs:", n_pbmc,
    "; not in the reference:", sum(is.na(lab)), "(", paste(names(tab)[!names(tab) %in% c(CTC_CLASSES, PBMC_CLASS)], tab[!names(tab) %in% c(CTC_CLASSES, PBMC_CLASS)], collapse = ", "), ")\n")
o$CTCeek_label <- lab
cmds <- o@commands   # read before subsetting
o <- subset(o, cells = colnames(o)[!is.na(lab)])
lab <- as.character(o$CTCeek_label)
stopifnot(ncol(o) == n_ctc + n_pbmc)
print(table(o$CTCeek_label))

# ---- 2. UMAP model ----------------------------------------------------------
# A UMAP model is tied to its training cells, so it is retrained on the kept cells
# with the call logged for the published umap.scanorama (Scanorama PCA, dims 1:30).
keep <- c("reduction", "dims", "n.neighbors", "n.components", "metric", "n.epochs", "learning.rate",
          "min.dist", "spread", "set.op.mix.ratio", "local.connectivity", "repulsion.strength",
          "negative.sample.rate", "a", "b", "seed.use", "umap.method")
uargs <- NULL
for (n in names(cmds)) {
  p <- cmds[[n]]@params
  if (identical(p$reduction.name, "umap.scanorama")) { uargs <- p[intersect(keep, names(p))]; cat("UMAP call from log:", n, "\n") }
}
stopifnot(!is.null(uargs), identical(uargs$reduction, "pca"))
uargs <- uargs[!vapply(uargs, is.null, logical(1))]
str(uargs)
o <- do.call(RunUMAP, c(list(object = o, reduction.name = "umap.scanorama", reduction.key = "umapscanorama_",
                             return.model = TRUE, verbose = FALSE), uargs))
emb0 <- Embeddings(o, "umap.scanorama")

# ---- 3. Slim object ---------------------------------------------------------
DefaultAssay(o) <- "SCT"
DefaultAssay(o[["umap.scanorama"]]) <- "SCT"   # so the reduction survives removal of the other assays
o@meta.data <- o@meta.data[, c("orig.ident", "nCount_SCT", "nFeature_SCT", "ctc_class",
                               "predicted.celltype.l2", "CTCeek_label")]
o <- DietSeurat(o, assays = "SCT", dimreducs = "umap.scanorama")
o@commands <- list()

stopifnot(identical(Assays(o), "SCT"), length(o[["SCT"]]@SCTModel.list) == 1,
          length(VariableFeatures(o)) == 3000,
          all(dim(GetAssayData(o, assay = "SCT", layer = "scale.data")) == c(3000, ncol(o))),
          "umap.scanorama" %in% Reductions(o), !is.null(o[["umap.scanorama"]]@misc$model),
          max(abs(Embeddings(o, "umap.scanorama") - emb0)) == 0,
          identical(as.character(o$CTCeek_label), lab), sum(o$CTCeek_label == "CTC") == n_ctc)

saveRDS(o, OUT)
cat("Written:", OUT, " size (MB):", round(file.size(OUT) / 1024^2), "\n")
print(sessionInfo())
