# ctceek_stromal_screen.R - screens candidate fibroblast and smooth-muscle genes for a CTCeek flag.
# Same logic as the endothelial flag: a flag gene must be frequent in its target cell type (atlas)
# and rare in CTCs, platelet-rich profiles and blood cells (reference groups of the final integration by ctc_class, all-gene counts; external CTCs).
# Detection = at least 1 read. Usage: Rscript ctceek_stromal_screen.R
if (!exists("CTCEEK_REPO_DIR")) source(Sys.getenv("CTCEEK_CONFIG", file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "config.R")))   # config.R of the repository (or CTCEEK_CONFIG)
suppressMessages(library(Seurat))
source(file.path(CTCEEK_REPO_DIR, "benchmarks", "ctceek_app_env.R"))

FIB <- c("COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL5A2", "COL6A3", "DCN", "LUM", "PDGFRA", "PDGFRB",
         "FAP", "FBLN1", "FBLN2", "DPT", "SFRP2", "MMP2", "THY1", "POSTN", "COL12A1", "FBN1", "PRRX1", "TWIST2")
SMC <- c("ACTA2", "MYH11", "CNN1", "TAGLN", "DES", "LMOD1", "MYOCD", "SYNPO2", "ACTG2", "MYLK",
         "CALD1", "TPM2", "SMTN", "PLN", "KCNMB1", "MYL9", "NOTCH3", "RGS5")
GENES <- unique(c(FIB, SMC))

rna_counts <- function(obj) {
  ls <- Layers(obj, assay = "RNA", search = "counts")
  if (length(ls) == 1) return(LayerData(obj, assay = "RNA", layer = ls))
  do.call(cbind, lapply(ls, function(l) LayerData(obj, assay = "RNA", layer = l)))
}
det <- function(m, groups) {                           # % of cells with >= 1 read, genes x groups
  g <- intersect(GENES, rownames(m))
  out <- sapply(split(seq_len(ncol(m)), groups), function(i) 100 * Matrix::rowMeans(m[g, i, drop = FALSE] > 0))
  out <- out[match(GENES, g), , drop = FALSE]; rownames(out) <- GENES; out
}

# Atlas: target cell types and other tissue cells
atlas <- ctceek_read_input(ATLAS_FILE)
a <- det(LayerData(atlas, assay = "RNA", layer = "counts"), as.character(atlas$cell_type)); rm(atlas); gc()

# Reference candidates (ctc_class of the final integration; all-gene counts, COUNTS_ALL_FILE) and PBMCs
md <- readRDS(INTEGRATED_FILE)@meta.data; md <- md[!as.character(md$ctc_class) %in% "PBMC", , drop = FALSE]
if (!identical(unname(tools::md5sum(COUNTS_ALL_FILE)), COUNTS_ALL_MD5)) stop("COUNTS_ALL_FILE md5 differs from COUNTS_ALL_MD5")
ca <- utils::read.table(COUNTS_ALL_FILE, header = TRUE, row.names = 1, stringsAsFactors = FALSE, check.names = TRUE, sep = "\t")
m <- Matrix::Matrix(as.matrix(ca[, rownames(md)]), sparse = TRUE); rm(ca); grp <- as.character(md$ctc_class)
r <- det(m, grp); n_ref <- table(grp)
pb <- readRDS(PBMCSCA_FILE); m <- rna_counts(pb)
r <- cbind(r, `reference PBMC` = det(m, rep("x", ncol(m)))[, 1])
ext <- readRDS(EXT_CTC136_FILE); m <- rna_counts(ext)
p90 <- read.csv(BENCH_90_FILE)$Cell_Barcode
r <- cbind(r, `90 external CTCs` = det(m[, p90], rep("x", 90))[, 1])

tab <- data.frame(gene = GENES, set = ifelse(GENES %in% FIB, "fibroblast", "smooth muscle"),
                  round(cbind(a[, c("fibroblast", "smooth muscle cell", "endothelial cell", "macrophage", "monocyte",
                                    "T cell", "dendritic cell")], r), 1), check.names = FALSE)
blood <- c(names(n_ref), "reference PBMC", "90 external CTCs")
tab$max_in_CTC_and_blood <- apply(tab[, blood], 1, max, na.rm = TRUE)
tab$max_in_blood_cells_of_atlas <- apply(tab[, c("macrophage", "monocyte", "T cell", "dendritic cell")], 1, max, na.rm = TRUE)
tab$target_pct <- pmax(tab$fibroblast, tab$`smooth muscle cell`)
# Rule (as for the endothelial flag): frequent in the target, < 5% in CTCs, platelet-rich profiles and blood
tab$pass <- tab$target_pct >= 50 & apply(tab[, blood], 1, max, na.rm = TRUE) < 5 & tab$max_in_blood_cells_of_atlas < 10

options(width = 250)
sink(file.path(CTCEEK_OUT_DIR, "stromal_screen.txt"), split = TRUE)
cat("Detection (% of profiles with >= 1 read). Reference group sizes:\n"); print(n_ref)
cat("\nGenes passing the rule\n"); print(tab[tab$pass, ], row.names = FALSE)
cat("\nAll candidates, by target detection\n"); print(tab[order(-tab$target_pct), ], row.names = FALSE)
sink()
write.csv(tab, file.path(CTCEEK_OUT_DIR, "stromal_screen.csv"), row.names = FALSE)
