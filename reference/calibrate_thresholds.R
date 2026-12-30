# calibrate_thresholds.R - CTCeek v1.2 support thresholds (decision 7 of Stage C2): the repository documents no procedure for the v1.1
# values (0.10, 0.15, 0.20), so each threshold is the 99th percentile (quantile type 7) of that score among the reference PBMCs and the
# reference platelets, pooled. Scores: the app's own compute_marker_scores() (evaluated from app.R, gene lists from GENE_LISTS_FILE) on
# the raw counts of the SingleR reference (<reference>_counts.rds written by build_singler_reference.R; gene universe of the reference).
# The external benchmark profiles are not used. Writes data/ctceek_thresholds_v1.2.tsv (and .md5) and <out>_scores.csv (all reference profiles).
# Usage: Rscript calibrate_thresholds.R <reference counts .rds> <app.R> <gene lists .tsv> [output.tsv]
suppressMessages({ library(Seurat); library(UCell) })
args <- commandArgs(trailingOnly = TRUE); stopifnot(length(args) >= 3)
RC <- args[1]; APP <- args[2]; GL <- args[3]; OUT <- if (length(args) >= 4) args[4] else file.path("data", "ctceek_thresholds_v1.2.tsv")
PROB <- 0.99; SCORES <- c("CTC_score", "epithelial_score")
gl <- utils::read.delim(GL, colClasses = "character"); GENE_LISTS <- split(gl$gene, gl$list)
m <- readLines(paste0(GL, ".md5"), n = 1); stopifnot(identical(unname(tools::md5sum(GL)), sub(" .*$", "", m)))
for (e in parse(APP, keep.source = FALSE)) if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("compute_marker_scores"))) eval(e)
stopifnot(exists("compute_marker_scores", mode = "function"))
rc <- readRDS(RC); lab <- rc$labels; grp <- ifelse(lab == "CTC", "CTC", ifelse(lab == "Platelet", "Platelet", "PBMC"))
cat("Reference profiles:", paste(names(table(grp)), table(grp), collapse = "; "), "| genes", nrow(rc$counts), "\n")
o <- CreateSeuratObject(counts = rc$counts, min.cells = 0, min.features = 0)
sc <- compute_marker_scores(o); sc$label <- lab; sc$group <- grp
cal <- sc$group %in% c("PBMC", "Platelet")
th <- data.frame(score = SCORES, threshold = vapply(SCORES, function(k) round(unname(stats::quantile(sc[[k]][cal], PROB, type = 7)), 4), numeric(1)),
                 rule = paste0("quantile ", PROB, " (type 7) among reference PBMCs and platelets, pooled"),
                 n_PBMC = sum(sc$group == "PBMC"), n_platelet = sum(sc$group == "Platelet"), source = basename(RC))
dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)
utils::write.table(th, OUT, sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(paste0(unname(tools::md5sum(OUT)), "  ", basename(OUT)), paste0(OUT, ".md5"))
utils::write.csv(cbind(profile = rownames(sc), sc), sub("\\.tsv$", "_scores.csv", OUT), row.names = FALSE)
print(th, row.names = FALSE)
for (k in SCORES) { t <- th$threshold[th$score == k]
  cat(k, ": share >= threshold - PBMC", round(100 * mean(sc[[k]][grp == "PBMC"] >= t), 2), "% | Platelet", round(100 * mean(sc[[k]][grp == "Platelet"] >= t), 2),
      "% | CTC (in-sample)", round(100 * mean(sc[[k]][grp == "CTC"] >= t), 2), "%\n") }
