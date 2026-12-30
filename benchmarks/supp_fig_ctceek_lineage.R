# supp_fig_ctceek_lineage.R - Supplementary Fig. 13 and Supplementary Tables 18 and 19 of the article, for the 90 external profiles.
# The output files carry no item number (the paper pipeline names its copies): <prefix>.pdf/.png, _populations.csv, _patients.csv,
# _patients_profiles.csv, _copy_number.csv.
# Usage: Rscript supp_fig_ctceek_lineage.R <CTCeek predictions csv (app download or benchmarks/ctceek_score_headless.R)> [output prefix]
# Reads the 136-profile object for counts and for the copy-number calls (copykat.pred, class = SCEVAN). v1.2: the populations are the labels
# present in the predictions, ordered by the app's labels (CTC_LABEL, PLATELET_COATED_LABEL of app.R) and then by number of profiles; no list typed in.
if (!exists("CTCEEK_REPO_DIR")) source(Sys.getenv("CTCEEK_CONFIG", file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "config.R")))   # config.R of the repository (or CTCEEK_CONFIG)
suppressMessages({ library(Seurat); library(ggplot2) })
source(file.path(CTCEEK_REPO_DIR, "benchmarks", "ctceek_app_env.R")); ctceek_load_app(CTCEEK_APP)
args <- commandArgs(trailingOnly = TRUE)
PRED <- args[1]; OUT <- if (length(args) >= 2) args[2] else "ctceek_lineage"
EXT <- EXT_CTC136_FILE
GENES <- c("FLT3", "CD34", "VWF", "KRT18", "PPBP")

p <- read.csv(PRED, check.names = FALSE); stopifnot(nrow(p) == 90, !anyDuplicated(p$Cell_Barcode))
o <- readRDS(EXT); stopifnot(all(p$Cell_Barcode %in% colnames(o)))
o <- o[, p$Cell_Barcode]
m <- if (length(Layers(o, assay = "RNA", search = "counts")) > 1)
  LayerData(JoinLayers(o[["RNA"]], layers = "counts"), layer = "counts") else LayerData(o, assay = "RNA", layer = "counts")
m <- m[, p$Cell_Barcode]; stopifnot(all(GENES %in% rownames(m)))
cp10k <- t(t(as.matrix(m[GENES, ])) / Matrix::colSums(m)) * 1e4

# ---- Supplementary Fig. 13 ---------------------------------------------------
tl <- sort(table(p$Predicted_Cell_Type), decreasing = TRUE)
LEVELS <- c(intersect(c(CTC_LABEL, PLATELET_COATED_LABEL), names(tl)), setdiff(names(tl), c(CTC_LABEL, PLATELET_COATED_LABEL)))
cat("Populations (from the predictions):", paste0(LEVELS, " (", tl[LEVELS], ")", collapse = ", "), "\n")
n <- table(factor(p$Predicted_Cell_Type, LEVELS)); print(n)
write.csv(data.frame(population = LEVELS, n = as.integer(n)), paste0(OUT, "_populations.csv"), row.names = FALSE)   # figure order, for the legend
d <- do.call(rbind, lapply(GENES, function(g) data.frame(gene = g, value = log2(cp10k[g, ] + 1),
  group = factor(p$Predicted_Cell_Type, LEVELS))))
d$gene <- factor(d$gene, GENES)
g <- ggplot(d, aes(group, value, fill = group)) +
  geom_violin(scale = "width", linewidth = 0.3) + geom_jitter(width = 0.15, size = 0.5, alpha = 0.6) +
  facet_wrap(~gene, nrow = 1) + scale_fill_discrete(labels = paste0(LEVELS, " (n = ", n, ")"), name = NULL) +
  labs(x = NULL, y = expression(log[2] * "(counts per 10,000 + 1)")) + theme_classic(base_size = 8) +
  theme(legend.position = "bottom", axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        strip.background = element_blank(), strip.text = element_text(face = "italic"))
ggsave(paste0(OUT, ".pdf"), g, width = 180, height = 70, units = "mm")
ggsave(paste0(OUT, ".png"), g, width = 180, height = 70, units = "mm", dpi = 300)

# ---- Supplementary Table 18 ---------------------------------------------------
# Patients from the sample names (GSE255889_<library>_TR_<patient>CTC); metadata columns that may name the
# patient are cross-tabulated for confirmation.
pat <- sub("^.*_TR_(.*)CTC$", "\\1", p$Cell_Barcode); stopifnot(!any(pat == p$Cell_Barcode))
cat("\nProfiles by patient (from sample names):\n"); print(table(pat))
for (k in grep("patient|donor|subject|individual", colnames(o@meta.data), ignore.case = TRUE, value = TRUE)) {
  cat("\nsample-name patient x", k, "\n"); print(table(pat, o@meta.data[[k]], useNA = "ifany")) }
t13 <- data.frame(Cancer_type = c("Prostate", "Total"), Patients = rep(length(unique(pat)), 2), CTC_profiles = rep(nrow(p), 2),
                  Data_sets = c("GSE255889", "1 data set"))
print(t13); write.csv(t13, paste0(OUT, "_patients.csv"), row.names = FALSE)
write.csv(data.frame(Cell_Barcode = p$Cell_Barcode, patient = pat), paste0(OUT, "_patients_profiles.csv"), row.names = FALSE)

# ---- Supplementary Table 19 ---------------------------------------------------
ctceek <- p$CTC_supported %in% TRUE
ck <- as.character(o$copykat.pred) == "aneuploid"; sv <- grepl("^tum", as.character(o$class), ignore.case = TRUE)
stopifnot(!anyNA(o$copykat.pred), !anyNA(o$class))
row <- function(name, ref) { sh <- sum(ctceek & ref); ag <- sum(ctceek == ref)
  data.frame(Comparison = name, N = length(ref), Agreement = sprintf("%d (%.1f%%)", ag, 100 * ag / length(ref)),
    CTCeek_CTCs = sum(ctceek), Reference_CTCs = sum(ref), Shared_CTCs = sh,
    Jaccard = sprintf("%.3f", sh / (sum(ctceek) + sum(ref) - sh)),
    Sensitivity = sprintf("%.1f%% (%d/%d)", 100 * sh / sum(ref), sh, sum(ref))) }
t14 <- rbind(row("CTCeek vs CopyKAT", ck), row("CTCeek vs SCEVAN", sv))
print(t14); write.csv(t14, paste0(OUT, "_copy_number.csv"), row.names = FALSE)
cat("SCEVAN-positive also CopyKAT-aneuploid:", sum(sv & ck), "of", sum(sv), "\n")
cat("Not supported, with copy-number calls:\n")
print(data.frame(p[!ctceek, c("Cell_Barcode", "Predicted_Cell_Type", "CTC_score", "epithelial_score")],
                 copykat = o$copykat.pred[!ctceek], scevan = o$class[!ctceek]), row.names = FALSE)
