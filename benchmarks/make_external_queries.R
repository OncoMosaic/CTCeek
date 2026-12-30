# make_external_queries.R - the two benchmark uploads from the external cohort (EXT_CTC136_FILE, GSE255889 and GSE295441, 136 QC-passed profiles):
# the 90 GSE255889 profiles sorted as CTCs by the original study (series GSE255889, source "CTC", sample name ending in "CTC"; the rule of the
# paper's external_cohort_by_annotation.R) and the other 46. Usage: Rscript make_external_queries.R <output folder>
if (!exists("CTCEEK_REPO_DIR")) source(Sys.getenv("CTCEEK_CONFIG", file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "config.R")))   # config.R of the repository (or CTCEEK_CONFIG)
suppressMessages(library(SeuratObject))
OUT <- commandArgs(trailingOnly = TRUE)[1]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
e <- readRDS(EXT_CTC136_FILE); md <- e[[]]; stopifnot(ncol(e) == 136)
k90 <- md$orig.ident %in% "GSE255889" & md$source_name_ch1 %in% "CTC" & grepl("CTC$", colnames(e))
if (sum(k90) != 90) stop("expected 90 CTC-sorted GSE255889 profiles, found ", sum(k90))
saveRDS(subset(e, cells = colnames(e)[k90]), file.path(OUT, "external_90.rds"))
saveRDS(subset(e, cells = colnames(e)[!k90]), file.path(OUT, "external_other46.rds"))
cat("Written:", file.path(OUT, c("external_90.rds", "external_other46.rds")), "\n")
