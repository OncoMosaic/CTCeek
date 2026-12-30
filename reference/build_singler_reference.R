# build_singler_reference.R - SingleR reference for CTCeek v1.2: raw counts, log-normalised (LogNormalize, scale 1e4), of
#   CTC       the CTCs of the v1.2 anchor reference (CTCeek_label "CTC"), counts of the realigned all-gene matrix COUNTS_ALL_FILE
#             (GENCODE 47 gene_name; md5 COUNTS_ALL_MD5; profile names as the paper reads them, check.names = TRUE)
#   PBMCs     the PBMCs of the anchor reference, with their Azimuth labels; counts of pbmcsca (PBMCSCA_FILE), as in v1.1
#   Platelet  the GSE68086 healthy-donor bulk samples (CTCEEK_PLT_BULK), one "Platelet" profile per sample, as in v1.1
# Gene universe (decision 4 of Stage C2): symbols with at least one read in the CTCs and at least one read in the PBMCs, minus the
# protein-coding PAR genes (PAR_GENES_FILE); then, as in v1.1, restricted to the genes matched in the bulk platelet matrix (no zero-filling).
# Every condition is counted and written to <output>_genes.tsv. No class count is typed in: counts are read from the anchor reference.
# Usage: CTCEEK_PLT_BULK=<GSE68086 counts .rds> Rscript build_singler_reference.R [anchor_reference.rds] [output.rds]
# Stops without writing if any check fails.
if (!exists("CTCEEK_REPO_DIR")) source(Sys.getenv("CTCEEK_CONFIG", file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "config.R")))   # config.R of the repository (or CTCEEK_CONFIG)
suppressMessages(library(Seurat))

args <- commandArgs(trailingOnly = TRUE)
REF <- if (length(args) >= 1) args[1] else ANCHOR_REF_FILE
OUT <- if (length(args) >= 2) args[2] else file.path(CTCEEK_OUT_DIR, "CTCeek_singler_reference_v1.2.rds")
PBMC <- PBMCSCA_FILE
TARGET <- "CTC"
BULK <- Sys.getenv("CTCEEK_PLT_BULK", if (exists("GSE68086_PLATELET_FILE")) GSE68086_PLATELET_FILE else "")
if (!nzchar(BULK) || !file.exists(BULK)) stop("CTCEEK_PLT_BULK (or GSE68086_PLATELET_FILE) must name the GSE68086 bulk platelet counts (decision 5): ", BULK)
if (!exists("GSE68086_PLATELET_MD5") || !identical(unname(tools::md5sum(BULK)), GSE68086_PLATELET_MD5))
  stop("GSE68086 platelet counts: md5 differs from GSE68086_PLATELET_MD5 (config.R): ", BULK)

rna_counts <- function(o) { ls <- Layers(o, assay = "RNA", search = "counts")
  if (length(ls) == 1) LayerData(o, assay = "RNA", layer = ls) else
    do.call(cbind, lapply(ls, function(l) LayerData(o, assay = "RNA", layer = l))) }
match_names <- function(want, have) {                # exact match, else a "_"-suffix of the wanted name
  i <- match(want, have); miss <- which(is.na(i))
  for (k in miss) { p <- gregexpr("_", want[k], fixed = TRUE)[[1]]
    if (p[1] > 0) { j <- match(substring(want[k], p + 1), have); j <- j[!is.na(j)]; if (length(j)) i[k] <- j[1] } }
  i }

ref <- readRDS(REF)
lab <- setNames(as.character(ref$CTCeek_label), colnames(ref)); rm(ref); gc()
ctc_cells <- names(lab)[lab %in% TARGET]; pbmc_cells <- names(lab)[!lab %in% TARGET]
cat("Anchor reference:", length(lab), "profiles;", length(ctc_cells), "CTC;", length(pbmc_cells), "PBMCs in", length(unique(lab[pbmc_cells])), "cell types\n")
stopifnot(length(ctc_cells) > 0, length(pbmc_cells) > 0, !anyNA(lab))

# CTC side: the realigned all-gene matrix, read as the paper reads it
if (!identical(unname(tools::md5sum(COUNTS_ALL_FILE)), COUNTS_ALL_MD5)) stop("COUNTS_ALL_FILE md5 differs from COUNTS_ALL_MD5: ", COUNTS_ALL_FILE)
ca <- utils::read.table(COUNTS_ALL_FILE, header = TRUE, row.names = 1, stringsAsFactors = FALSE, check.names = TRUE, sep = "\t")
ic <- match(ctc_cells, colnames(ca))
cat("CTC profiles matched in COUNTS_ALL_FILE:", sum(!is.na(ic)), "of", length(ctc_cells), "(matrix", nrow(ca), "genes x", ncol(ca), "profiles)\n")
stopifnot(!anyNA(ic), !anyDuplicated(ic))
mc <- Matrix::Matrix(as.matrix(ca[, ic, drop = FALSE]), sparse = TRUE); colnames(mc) <- ctc_cells; rm(ca); gc()
# PBMC side: pbmcsca, as in v1.1
mp <- rna_counts(readRDS(PBMC)); ip <- match_names(pbmc_cells, colnames(mp))
cat("PBMCs matched in pbmcsca:", sum(!is.na(ip)), "of", length(pbmc_cells), "\n")
stopifnot(!anyNA(ip), !anyDuplicated(ip))
mp <- mp[, ip, drop = FALSE]; colnames(mp) <- pbmc_cells

# Gene universe (decision 4)
par <- utils::read.delim(PAR_GENES_FILE, colClasses = "character")$gene_name
g_ctc <- rownames(mc)[Matrix::rowSums(mc) > 0]; g_pbmc <- rownames(mp)[Matrix::rowSums(mp) > 0]
both <- intersect(g_ctc, g_pbmc); genes <- setdiff(both, par)
gacc <- data.frame(condition = c("CTC side: genes of COUNTS_ALL_FILE", "CTC side: with at least one read in the CTCs",
                                 "PBMC side: genes of pbmcsca", "PBMC side: with at least one read in the PBMCs",
                                 "read on both sides", "dropped: no read in the CTCs (among genes with a PBMC read)",
                                 "dropped: no read in the PBMCs (among genes with a CTC read)", "dropped: PAR genes", "after PAR removal"),
                   n = c(nrow(mc), length(g_ctc), nrow(mp), length(g_pbmc), length(both), length(setdiff(g_pbmc, g_ctc)),
                         length(setdiff(g_ctc, g_pbmc)), length(intersect(both, par)), length(genes)))
counts <- cbind(mc[genes, , drop = FALSE], mp[genes, , drop = FALSE]); rm(mc, mp); gc()
nb <- 0; genes_before_bulk <- genes
if (nzchar(BULK)) {
  se <- readRDS(BULK)                                          # SummarizedExperiment ("counts" assay) or a plain matrix
  bc <- if (inherits(se, "SummarizedExperiment")) as.matrix(SummarizedExperiment::assay(se, "counts")) else as.matrix(se); rm(se)
  cat("Bulk platelet samples:", ncol(bc), "; genes:", nrow(bc), "\n")
  # Map the bulk rows onto the reference symbols, in three passes; an Ensembl ID is used for one gene only,
  # rows of the same gene are summed: (1) gene names of Ensembl 75 (GRCh37; the annotation of GSE68086),
  # (2) current symbols (org.Hs.eg.db), (3) reference symbols that are aliases (org.Hs.eg.db ALIAS -> ENSEMBL).
  if (all(grepl("^ENSG", rownames(bc)))) {
    r <- sub("\\..*$", "", rownames(bc))
    n75 <- if (requireNamespace("EnsDb.Hsapiens.v75", quietly = TRUE)) {
      g <- ensembldb::genes(EnsDb.Hsapiens.v75::EnsDb.Hsapiens.v75, columns = c("gene_id", "gene_name"), return.type = "data.frame")
      unname(setNames(g$gene_name, g$gene_id)[r]) } else { cat("EnsDb.Hsapiens.v75 not installed: pass 1 skipped\n"); rep(NA_character_, length(r)) }
    ncur <- unname(suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, r, keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")))
    rows <- list(); used <- logical(length(r))
    assign_pass <- function(names_vec, label) {
      todo <- setdiff(genes, names(rows)); k <- 0
      idx <- split(seq_along(r), names_vec)
      for (g in intersect(todo, names(idx))) { i <- idx[[g]][!used[idx[[g]]]]; if (length(i)) { rows[[g]] <<- i; used[i] <<- TRUE; k <- k + 1 } }
      cat("Pass", label, ": reference genes matched", k, "\n") }
    assign_pass(n75, "1 (Ensembl 75 names)")
    assign_pass(ncur, "2 (current symbols)")
    todo <- setdiff(genes, names(rows))
    if (length(todo)) {
      ens <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, todo, keytype = "ALIAS", column = "ENSEMBL", multiVals = "first"))
      al <- rep(NA_character_, length(r)); hit <- !is.na(ens) & ens %in% r
      al[match(ens[hit], r)] <- names(ens)[hit]
      assign_pass(al, "3 (aliases)")
    }
    bc <- do.call(rbind, lapply(names(rows), function(g) colSums(bc[rows[[g]], , drop = FALSE])))
    rownames(bc) <- names(rows)
  }
  inref <- intersect(rownames(bc), genes)
  miss <- setdiff(genes, inref)
  cat("Bulk platelet genes present in the reference gene set:", length(inref), "of", nrow(bc),
      "; reference genes without a match in the bulk matrix:", length(miss), "\n")
  key <- c(utils::read.delim(GENE_LISTS_FILE, colClasses = "character")$gene, "PPBP", "PF4", "GP9", "ITGA2B", "PTPRC", "HBB")   # app genes (v1.2) and lineage genes
  cat("Marker or lineage genes among them:", if (length(intersect(key, miss))) intersect(key, miss) else "none", "\n")
  if (Sys.getenv("CTCEEK_PLT_ZEROFILL", "0") != "1") {   # default: drop unmatched genes from every profile
    genes <- inref; counts <- counts[genes, , drop = FALSE]
    cat("Reference restricted to the", length(genes), "genes measured in all sources (no zero-filling)\n")
  }
  bm <- Matrix::Matrix(0, nrow = length(genes), ncol = ncol(bc), sparse = TRUE, dimnames = list(genes, paste0("PLTBULK_", colnames(bc))))
  bm[inref, ] <- Matrix::Matrix(bc[inref, , drop = FALSE], sparse = TRUE)
  counts <- cbind(counts, bm); lab <- c(lab, setNames(rep("Platelet", ncol(bm)), colnames(bm))); nb <- ncol(bm)
  for (g in c("PPBP","PF4","GP9","ITGA2B","EPCAM","KRT8","KRT18","PTPRC"))
    cat(g, if (g %in% inref) "present" else "absent (set to 0)", "\n")
}
logcounts <- NormalizeData(counts, normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)
labels <- unname(lab[colnames(logcounts)])
stopifnot(ncol(logcounts) == length(lab), nb > 0, !anyNA(labels), sum(labels == TARGET) == length(ctc_cells), sum(labels == "Platelet") >= nb)
gacc <- rbind(gacc, data.frame(condition = c("dropped: not matched in the bulk platelet matrix (v1.1 restriction)", "final gene universe"),
                               n = c(length(genes_before_bulk) - nrow(logcounts), nrow(logcounts))))
utils::write.table(gacc, sub("\\.rds$", "_genes.tsv", OUT), sep = "\t", quote = FALSE, row.names = FALSE); print(gacc, row.names = FALSE)

sref <- list(logcounts = logcounts, labels = labels,
             info = list(version = "1.2", built = format(Sys.time()), anchor_reference = REF, ctc_counts = COUNTS_ALL_FILE, ctc_counts_md5 = COUNTS_ALL_MD5,
                         pbmc = PBMC, par_genes = PAR_GENES_FILE, normalisation = "LogNormalize, scale.factor 1e4", n_genes = nrow(logcounts),
                         gene_universe = gacc, platelets = NULL,
                         platelets_bulk = list(file = BULK, md5 = unname(tools::md5sum(BULK)), n = nb)))
saveRDS(sref, OUT)
# raw counts of the reference (same profiles and genes, before normalisation): input of reference/calibrate_thresholds.R
saveRDS(list(counts = counts, labels = labels), sub("\\.rds$", "_counts.rds", OUT))
cat("Written:", OUT, "; cells:", ncol(logcounts), "; genes:", nrow(logcounts),
    "; non-zero entries:", length(logcounts@x), "; size (MB):", round(file.size(OUT) / 1024^2), "\n")
print(table(labels))
