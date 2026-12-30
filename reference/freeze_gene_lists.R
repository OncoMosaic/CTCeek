# freeze_gene_lists.R - CTCeek v1.2: the gene lists of the app, frozen in data/ctceek_gene_lists_v1.2.tsv (md5 written beside it).
# CTC score: the pan-CTC markers replicated in the external cohort, read from the marker rule's output of the paper's run
# (AUC_plot_genes_validation.csv, validation_status "Discovery effects + targeted FDR"), in the order of that table (Figure 4 order).
# Epithelial score: unchanged from v1.1 (EPCAM, CLDN4, AGR2, KRT8, CLDN3, EFNA1, TSPAN1); the script stops unless all of them are CTC score genes.
# TM4SF1/TNFRSF12A score and the endothelial and stromal flag genes: unchanged from v1.1. Mesenchymal score: removed (v1.2).
# Usage: Rscript freeze_gene_lists.R <AUC_plot_genes_validation.csv> [output.tsv]
args <- commandArgs(trailingOnly = TRUE)
VAL <- args[1]; OUT <- if (length(args) >= 2) args[2] else file.path("data", "ctceek_gene_lists_v1.2.tsv")
stopifnot(!is.na(VAL), file.exists(VAL))
val <- utils::read.csv(VAL, stringsAsFactors = FALSE)
stopifnot(all(c("gene", "validation_status") %in% names(val)), !anyDuplicated(val$gene))
ctc <- val$gene[val$validation_status %in% "Discovery effects + targeted FDR"]
if (!length(ctc)) stop("no replicated marker in ", VAL)
EPI <- c("EPCAM", "CLDN4", "AGR2", "KRT8", "CLDN3", "EFNA1", "TSPAN1")                 # v1.1 SCORE_EPI
if (!all(EPI %in% ctc)) stop("epithelial score genes not among the replicated markers: ", paste(setdiff(EPI, ctc), collapse = ", "),
                             " (decision 6 of Stage C2: stop and report)")
lists <- list(CTC = ctc, PAN_STATE = c("TM4SF1", "TNFRSF12A"), EPI = EPI,
              FLAG_ENDO = c("CDH5", "TIE1", "TEK", "KDR", "CLEC14A", "ROBO4"), FLAG_STROMAL = c("FAP", "COL3A1", "PLN", "LMOD1", "CNN1"))
src <- c(CTC = paste0("replicated markers, ", basename(VAL), " md5 ", unname(tools::md5sum(VAL))),
         PAN_STATE = "v1.1", EPI = "v1.1", FLAG_ENDO = "v1.1", FLAG_STROMAL = "v1.1")
tab <- do.call(rbind, lapply(names(lists), function(k) data.frame(list = k, gene = lists[[k]], source = src[[k]])))
dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)
utils::write.table(tab, OUT, sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(paste0(unname(tools::md5sum(OUT)), "  ", basename(OUT)), paste0(OUT, ".md5"))
cat("Written:", OUT, "md5", unname(tools::md5sum(OUT)), "\n"); print(table(tab$list)); cat("CTC:", ctc, "\n")
