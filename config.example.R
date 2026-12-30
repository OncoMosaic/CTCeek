# Input paths of the reference builders and benchmarks. Copy to config.R (git-ignored) and edit.
# Each script sources the config.R of the repository (or the file named by the environment variable CTCEEK_CONFIG).
# The Shiny app (app/app.R) does not use this file: it reads its two reference files from app/www/.

CTCEEK_REPO_DIR <- "path/to/CTCeek"                                    # this repository
CTCEEK_APP      <- file.path(CTCEEK_REPO_DIR, "app", "app.R")          # benchmarks evaluate functions and constants from it
CTCEEK_REF_DIR  <- file.path(CTCEEK_REPO_DIR, "app", "www")            # the two reference files (see README)
ANCHOR_REF_FILE  <- file.path(CTCEEK_REF_DIR, "CTCeek_reference_v1.2.rds")
SINGLER_REF_FILE <- file.path(CTCEEK_REF_DIR, "CTCeek_singler_reference_v1.2.rds")
GENE_LISTS_FILE  <- file.path(CTCEEK_REPO_DIR, "data", "ctceek_gene_lists_v1.2.tsv")   # frozen gene lists of the app (v1.2)
CTCEEK_OUT_DIR  <- "."                                                 # outputs of the reference builders (defaults) and of the marker-score scripts
CTCEEK_BENCH_DIR <- file.path(CTCEEK_REPO_DIR, "bench")                               # benchmark outputs (v1.2)
BENCH_90_FILE    <- file.path(CTCEEK_BENCH_DIR, "CTCeek_Predictions_v1.2_90.csv")       # the 90 GSE255889 sorted CTCs (ctceek_score_headless.R)
BENCH_46_FILE    <- file.path(CTCEEK_BENCH_DIR, "CTCeek_Predictions_v1.2_other46.csv")  # the other 46 profiles of the 136

# Objects of the paper (OncoMosaic/panCTC-markers)
INTEGRATED_FILE     <- "path/to/obj.integrated.Scanorama.noCellLines.rds"            # CTC/PBMC integration of the paper's final run (ctc_class)
COUNTS_ALL_FILE     <- "path/to/counts_set2592_gencode47.tsv.gz"                     # realigned all-gene count matrix (CTC counts of the SingleR reference)
COUNTS_ALL_MD5      <- "4f10f2a89bb1ed1aecdc20a8f0813ad2"
PAR_GENES_FILE      <- "path/to/par_genes_gencode47.tsv"                             # protein-coding PAR genes (panCTC-markers data/), left out of the gene universe
PBMCSCA_FILE        <- "path/to/pbmcsca.rds"                                         # pbmcsca (SeuratData), saved as .rds

# External CTC cohort (GSE255889 and GSE295441, 136 QC-passed profiles); the 90 analysed are those of BENCH_90_FILE
EXT_CTC136_FILE     <- "path/to/GSE255889andGSE295441.CTC.QC.136.rds"

# PBMC and tissue query sets (benchmarks); each file must be listed, by name, in BENCH_INPUTS_MD5SUMS (md5sum format), checked on reading
BENCH_INPUTS_MD5SUMS <- "path/to/MD5SUMS_benchmarks.txt"
HEALTHY_PBMC_FILE         <- "path/to/Healthy_PBMC_original.rds"         # ctceek_marker_score.R: GSE192693, normotensive pregnant women (43,623 cells)
PREECLAMPSIA_PBMC_FILE    <- "path/to/Preeclampsia_PBMC_original.rds"    # ctceek_marker_score.R: GSE192693, preeclampsia (55,662 cells)
HEALTHY_PBMC_QC_FILE      <- "path/to/Healthy_PBMC.rds"                  # ctceek_singler.R healthy_QC: GSE192693, normotensive pregnant women (QC-filtered, 1,147 cells)
PREECLAMPSIA_PBMC_QC_FILE <- "path/to/Preeclampsia_PBMC.rds"             # ctceek_singler.R preecl_QC: GSE192693, preeclampsia (QC-filtered, 1,309 cells)
ATLAS_FILE         <- "path/to/AtherosclerosisAtlas_QC9000_1500_MT15_C080_HGNC_shiftedLog.rds"   # 33,890 cells
GSE171555_FILE     <- "path/to/gse171555_healthy_pbmc_250cells_per_sample.rds"
GSE171555_ALL_FILE <- "path/to/gse171555_healthy_pbmc_total.59K.rds"
GSE171555_QC_FILE  <- "path/to/gse171555_healthy_pbmc_total.59K.QC.rds"

# Platelet profiles of the SingleR reference (build_singler_reference.R reads them from CTCEEK_PLT_BULK; see README)
GSE68086_PLATELET_FILE <- "path/to/GSE68086_healthy_platelets_54_all_genes_counts.rds"
GSE68086_PLATELET_MD5  <- "3e4d0cb03a93baa3b9c3d3cc311fd91a"   # checked by build_singler_reference.R
