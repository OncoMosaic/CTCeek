WWW_DIR  <- file.path("./www")
CTC_DIR  <- file.path("./")
CTCEEK_VERSION <- "1.2"
REF_RDS  <- file.path("./www/CTCeek_reference_v1.2.rds")           # anchor reference: UMAP display only (CTCs and PBMC cell types)
SINGLER_RDS <- file.path("./www/CTCeek_singler_reference_v1.2.rds")  # SingleR reference (CTC, PBMC cell types, Platelet: GSE68086 bulk)
# Gene lists and thresholds (v1.2): frozen data files of the repository (data/), each checked against its .md5 file
read_checked_tsv <- function(f) {
  m <- readLines(paste0(f, ".md5"), n = 1); if (!identical(unname(tools::md5sum(f)), sub(" .*$", "", m))) stop("md5 differs: ", f)
  utils::read.delim(f, stringsAsFactors = FALSE, colClasses = "character") }
GENE_LISTS_FILE <- file.path("..", "data", "ctceek_gene_lists_v1.2.tsv")
THRESHOLDS_FILE <- file.path("..", "data", "ctceek_thresholds_v1.2.tsv")
.gl <- read_checked_tsv(GENE_LISTS_FILE); GENE_LISTS <- split(.gl$gene, .gl$list)[unique(.gl$list)]
stopifnot(all(c("CTC", "PAN_STATE", "EPI", "FLAG_ENDO", "FLAG_STROMAL") %in% names(GENE_LISTS)))
.th <- read_checked_tsv(THRESHOLDS_FILE); THRESHOLDS <- setNames(as.numeric(.th$threshold), .th$score)
stopifnot(all(c("CTC_score", "epithelial_score") %in% names(THRESHOLDS)), !anyNA(THRESHOLDS))
MAX_QUERY_CELLS <- 10000L  # upper limit of profiles per uploaded object
SINGLER_THREADS <- 8L      # threads for SingleR (labels do not depend on the number of threads)
QC_MIN_COUNTS <- 9000      # paper QC: profiles kept with > 9,000 counts and > 1,500 detected genes
QC_MIN_GENES  <- 1500
qc_pass_cells <- function(obj) {          # names of profiles passing the paper's absolute QC thresholds
  ls <- Layers(obj, assay = "RNA", search = "counts")
  m <- if (length(ls) == 1) LayerData(obj, assay = "RNA", layer = ls) else
         LayerData(JoinLayers(obj[["RNA"]], layers = "counts"), layer = "counts")   # unifies genes across layers
  m <- m[, colnames(obj), drop = FALSE]
  colnames(obj)[Matrix::colSums(m) > QC_MIN_COUNTS & Matrix::colSums(m > 0) > QC_MIN_GENES]
}
# Labels (v1.2): the CTC label and the platelet label of the SingleR reference, and the label of a supported platelet-rich profile;
# scripts (benchmarks, figures) read them from here
CTC_LABEL <- "CTC"; PLATELET_LABEL <- "Platelet"; PLATELET_COATED_LABEL <- "platelet-coated CTC"
CTC_SCORE_MIN <- THRESHOLDS[["CTC_score"]]          # a "CTC" call is supported if CTC_score >= this value (v1.2: from THRESHOLDS_FILE)
# CTC_supported: NA for non-CTC labels or if the scores could not be computed; otherwise as below.
EPI_SCORE_MIN <- THRESHOLDS[["epithelial_score"]]   # epithelial evidence required for a supported "CTC" call (v1.2: from THRESHOLDS_FILE)
# Supported "CTC" call: CTC_score >= CTC_SCORE_MIN and epithelial_score >= EPI_SCORE_MIN, no endothelial or
# stromal flag. (v1.2: no mesenchymal-like label, score or rule.) A "Platelet" label marks a platelet-rich
# profile; it is supported as a (possibly platelet-associated) CTC under the "CTC" condition. The rule is a second filter on cells that
# already carry a CTC label; it is not a classifier on its own. A profile that fails the QC thresholds
# (n_counts <= QC_MIN_COUNTS or n_genes <= QC_MIN_GENES) is never supported: its scores are not reliable.
add_ctc_support <- function(md, label_col = "CTCeek_final_prediction", min_score = CTC_SCORE_MIN,
                            min_epi = EPI_SCORE_MIN) {
  lab <- as.character(md[[label_col]])
  col <- function(k) if (k %in% colnames(md)) md[[k]] else rep(NA, nrow(md))
  sc <- col("CTC_score"); ep <- col("epithelial_score")
  flag <- (col("endothelial_flag") %in% TRUE) | (col("stromal_flag") %in% TRUE)
  qc_fail <- (col("n_counts") <= QC_MIN_COUNTS | col("n_genes") <= QC_MIN_GENES) %in% TRUE
  epi_ok <- sc >= min_score & ep >= min_epi
  out <- rep(NA, nrow(md))
  i <- lab %in% CTC_LABEL;              out[i] <- epi_ok[i] & !flag[i] & !qc_fail[i]
  i <- lab %in% PLATELET_LABEL;         out[i] <- epi_ok[i] & !flag[i] & !qc_fail[i]
  out[lab %in% PLATELET_LABEL & !(out %in% TRUE)] <- NA    # unsupported platelet-rich profiles: not a CTC call
  out
}
# Why a CTC-labelled profile is or is not supported (NA for other labels).
ctc_support_reason <- function(md, label_col = "CTCeek_final_prediction") {
  lab <- as.character(md[[label_col]]); n <- nrow(md)
  col <- function(k) if (k %in% colnames(md)) md[[k]] else rep(NA, n)
  sup <- add_ctc_support(md, label_col)
  why <- cbind(
    ifelse((col("n_counts") <= QC_MIN_COUNTS | col("n_genes") <= QC_MIN_GENES) %in% TRUE, "fails QC (counts or genes)", NA),
    ifelse(col("endothelial_flag") %in% TRUE, "endothelial flag", NA),
    ifelse(col("stromal_flag") %in% TRUE, "stromal flag", NA),
    ifelse(lab %in% CTC_LABEL & (col("CTC_score") < CTC_SCORE_MIN) %in% TRUE, "CTC score below cutoff", NA),
    ifelse(lab %in% CTC_LABEL & (col("epithelial_score") < EPI_SCORE_MIN) %in% TRUE, "epithelial score below cutoff", NA))
  txt <- apply(why, 1, function(r) paste(r[!is.na(r)], collapse = "; "))
  out <- rep(NA_character_, n); i <- lab %in% CTC_LABEL
  out[i] <- ifelse(sup[i] %in% TRUE, "supported", ifelse(txt[i] == "", "scores not available", txt[i]))
  out[lab %in% PLATELET_LABEL & sup %in% TRUE] <- paste0("supported (", PLATELET_COATED_LABEL, ")")
  out
}

# ---- CTCeek label: SingleR on the counts reference (per cell; independent of the other uploaded cells) ----
# SingleR is called with SingleR:: and not attached (it would mask Seurat's Assays()).
ctceek_singler_label <- function(obj, sref, threads = 1L) {
  if (!"RNA" %in% Assays(obj)) stop("no RNA assay")
  ls <- Layers(obj, assay = "RNA", search = "counts")
  if (length(ls) == 0) stop("no RNA counts")
  m <- if (length(ls) == 1) LayerData(obj, assay = "RNA", layer = ls) else
         LayerData(JoinLayers(obj[["RNA"]], layers = "counts"), layer = "counts")   # unifies genes across layers
  m <- m[, colnames(obj), drop = FALSE]
  lq <- Seurat::NormalizeData(m, normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)
  shared <- intersect(rownames(sref$logcounts), rownames(lq))
  if (length(shared) < 2000) stop(paste("too few genes shared with the SingleR reference:", length(shared)))
  pr <- SingleR::SingleR(test = lq[shared, , drop = FALSE], ref = sref$logcounts[shared, ], labels = sref$labels,
                         de.method = "wilcox", fine.tune = TRUE,
                         BPPARAM = if (threads > 1) BiocParallel::MulticoreParam(threads) else BiocParallel::SerialParam())
  data.frame(SingleR_label = pr$labels, SingleR_low_confidence = is.na(pr$pruned.labels),
             SingleR_delta = round(pr$delta.next, 4), row.names = colnames(obj))
}
LABEL_COLS <- c("label_method", "SingleR_label", "SingleR_low_confidence", "Anchor_label")

# ---- Descriptive marker scores (UCell, raw RNA counts); they do not change the CTCeek label ----
compute_marker_scores <- function(obj) {
  # v1.2: gene lists from GENE_LISTS_FILE. CTC: the pan-CTC markers replicated externally (marker rule of the paper's run)
  SCORE_CTC <- GENE_LISTS$CTC
  # State-independent markers (expressed in epithelial and mesenchymal CTCs; also in endothelial and stromal cells)
  SCORE_PAN_STATE <- GENE_LISTS$PAN_STATE
  # Epithelial state genes (as v1.1)
  SCORE_EPI <- GENE_LISTS$EPI
  # Flags: at least 2 genes detected (>= 1 read)
  FLAG_ENDO    <- GENE_LISTS$FLAG_ENDO
  FLAG_STROMAL <- GENE_LISTS$FLAG_STROMAL
  FLAG_MIN <- 2L
  cells <- colnames(obj); n <- length(cells); NAn <- rep(NA, n)
  na_df <- data.frame(n_counts = NAn, n_genes = NAn, CTC_score = NAn, TM4SF1_TNFRSF12A_score = NAn, epithelial_score = NAn,
                      endothelial_genes = NAn, endothelial_flag = NAn, stromal_genes = NAn, stromal_flag = NAn,
                      row.names = cells)
  if (!"RNA" %in% Assays(obj)) return(na_df)
  ls <- Layers(obj, assay = "RNA", search = "counts")
  if (length(ls) == 0) return(na_df)
  m <- if (length(ls) == 1) LayerData(obj, assay = "RNA", layer = ls) else
         LayerData(JoinLayers(obj[["RNA"]], layers = "counts"), layer = "counts")   # unifies genes across layers
  m <- m[, cells, drop = FALSE]
  sigs <- list(CTC = SCORE_CTC, PAN = SCORE_PAN_STATE, EPI = SCORE_EPI)
  sigs <- lapply(sigs, intersect, rownames(m))
  sigs <- sigs[lengths(sigs) > 0]
  sc <- UCell::ScoreSignatures_UCell(m, features = sigs, ncores = 1)
  get <- function(k) if (paste0(k, "_UCell") %in% colnames(sc)) round(sc[cells, paste0(k, "_UCell")], 3) else NAn
  ndet <- function(g) { g <- intersect(g, rownames(m)); if (length(g) == 0) return(NAn); Matrix::colSums(m[g, , drop = FALSE] > 0) }
  out <- data.frame(n_counts = Matrix::colSums(m), n_genes = Matrix::colSums(m > 0),
                    CTC_score = get("CTC"), TM4SF1_TNFRSF12A_score = get("PAN"),
                    epithelial_score = get("EPI"),
                    endothelial_genes = ndet(FLAG_ENDO), stromal_genes = ndet(FLAG_STROMAL), row.names = cells)
  out$endothelial_flag <- out$endothelial_genes >= FLAG_MIN
  out$stromal_flag <- out$stromal_genes >= FLAG_MIN
  out[, c("n_counts", "n_genes", "CTC_score", "TM4SF1_TNFRSF12A_score", "epithelial_score",
          "endothelial_genes", "endothelial_flag", "stromal_genes", "stromal_flag")]
}
SCORE_COLS <- c("CTC_supported", "CTC_support_reason", "QC_pass", "n_counts", "n_genes", "CTC_score", "TM4SF1_TNFRSF12A_score", "epithelial_score",
                "endothelial_genes", "endothelial_flag", "stromal_genes", "stromal_flag")

shiny::addResourcePath("static", WWW_DIR)

# --- 1. Library loading ---
library(shiny)
library(shinycssloaders)
library(shiny.emptystate)
library(Seurat)
library(dplyr)
library(DT)
library(ggplot2)
library(shinyjs)
library(patchwork)
library(promises)
library(future)
library(UCell)

# ---- Utility ----
safe_npcs <- function(object, assay = DefaultAssay(object), requested = 50, min_pcs = 2) {
  mat <- tryCatch(GetAssayData(object, assay = assay, layer = "scale.data"), error = function(e) NULL)
  if (is.null(mat) || nrow(mat) == 0 || ncol(mat) == 0) {
    nf <- length(VariableFeatures(object, assay = assay))
    nc <- ncol(object)
    max_rank <- max(0, min(nf, nc) - 1L)
  } else {
    max_rank <- max(0, min(nrow(mat), ncol(mat)) - 1L)
  }
  max_allowed <- max(min_pcs, max_rank)
  as.integer(min(requested, max_allowed))
}

# ---- Utility----
pick_ref_label_col <- function(ref_obj) {
  candidates <- c(
    "celltype.l2","predicted.celltype.l2","celltype.l1","predicted.celltype.l1",
    "seurat_annotations","celltype","CellType","cell_type","celltypes","major.celltype",
    "annotation","annotations","label","labels","SubCellType","subclass","class"
  )
  hit <- intersect(candidates, colnames(ref_obj@meta.data))
  if (length(hit) > 0) return(hit[1])
  idvec <- tryCatch(Idents(ref_obj), error = function(e) NULL)
  if (!is.null(idvec)) { ref_obj$ctcscan_idents <- as.character(idvec); return("ctcscan_idents") }
  ref_obj$ctcscan_dummy <- "Reference"; "ctcscan_dummy"
}

# ---- Global reference loading (shared across sessions) ----
if (!file.exists(REF_RDS)) stop(paste0("Reference file not found: ", REF_RDS))

.GLOBAL_REFERENCE_SEURAT_OBJ <- readRDS(REF_RDS)
.GLOBAL_REFERENCE_SEURAT_OBJ <- UpdateSeuratObject(.GLOBAL_REFERENCE_SEURAT_OBJ)
DefaultAssay(.GLOBAL_REFERENCE_SEURAT_OBJ) <- "SCT"

.GLOBAL_REFERENCE_LABEL_COL <- if ("CTCeek_label" %in% colnames(.GLOBAL_REFERENCE_SEURAT_OBJ@meta.data)) "CTCeek_label" else pick_ref_label_col(.GLOBAL_REFERENCE_SEURAT_OBJ)

.GLOBAL_NPCS_REF <- safe_npcs(.GLOBAL_REFERENCE_SEURAT_OBJ, assay = "SCT", requested = 50)
.GLOBAL_REFERENCE_SEURAT_OBJ <- RunPCA(.GLOBAL_REFERENCE_SEURAT_OBJ, assay = "SCT", verbose = FALSE, npcs = .GLOBAL_NPCS_REF)

if (!"umap.scanorama" %in% names(.GLOBAL_REFERENCE_SEURAT_OBJ@reductions)) {
  stop("Error: 'umap.scanorama' reduction not found in reference object.")
}
if (!file.exists(SINGLER_RDS)) stop(paste0("SingleR reference file not found: ", SINGLER_RDS))
.GLOBAL_SINGLER_REF <- readRDS(SINGLER_RDS)
stopifnot(is.list(.GLOBAL_SINGLER_REF), ncol(.GLOBAL_SINGLER_REF$logcounts) == length(.GLOBAL_SINGLER_REF$labels))

# --- 2. UI ---
ui <- fluidPage(
useShinyjs(),
tags$head(tags$script(HTML("
  window.ctceekTimers = {};
  window.ctceekStartTimer = function(id){
    window.ctceekStopTimer(id);
    var el = document.getElementById(id);
    if(!el) return;
    var start = Date.now();
    el.textContent = 'Elapsed time: 0 s';
    window.ctceekTimers[id] = setInterval(function(){
      var secs = Math.floor((Date.now() - start)/1000);
      var target = document.getElementById(id);
      if(target){ target.textContent = 'Elapsed time: ' + secs + ' s'; }
    }, 1000);
  };
  window.ctceekStopTimer = function(id){
    if(window.ctceekTimers[id]){ clearInterval(window.ctceekTimers[id]); delete window.ctceekTimers[id]; }
    var el = document.getElementById(id);
    if(el){ el.textContent = ''; }
  };
"))),
  tags$style(HTML("/* Basic Body and Font Styling */
    html {
      font-size: 16px;
    }
    body {
      background-image: url('background_red.png');
      background-size: cover;
      background-position: center center;
      background-repeat: no-repeat;
      background-attachment: fixed;
      font-family: 'Open Sans', sans-serif;
      color: #333;
      margin: 0;
      padding: 0;
      overflow-x: hidden;
    }

    /* Lab navigation buttons */
    .lab-nav-bar {
      max-width: 1680px;
      width: 95%;
      margin: 10px auto 0 auto;
      text-align: center;
    }
    .lab-nav-btn {
      display: inline-block;
      margin: 4px 8px;
      padding: 10px 18px;
      border-radius: 999px;
      font-weight: 600;
      text-decoration: none;
      background-color: #b30021;
      border: 1px solid #b30021;
      color: #ffffff !important;
      box-shadow: 0 2px 5px rgba(0,0,0,0.15);
    }
    .lab-nav-btn:hover {
      background-color: #8f001a;
      border-color: #8f001a;
      color: #ffffff !important;
      text-decoration: none;
    }

    /* Logo Section */
    #logo-section {
      text-align: center;
      padding: 10px 10px;
      background-color: rgba(245, 218, 218, 0.5);
      margin-bottom: 8px;
      border-bottom: 1px solid transparent;
    }
    #logo-section img {
      max-width: 150%;
      height: 240px;
      object-fit: contain;
    }

    /* Main Content Container (Card-like) */
    .app-card {
      background-color: rgba(255, 255, 255, 1);
      padding: 20px;
      border-radius: 15px;
      box-shadow: 0 8px 16px rgba(0, 0, 0, 0.2);
      margin: 10px auto;
      max-width: 1680px;
      width: 99%;
      box-sizing: border-box;
      animation: fadeIn 1s ease-out;
    }

    @keyframes fadeIn {
      from { opacity: 0; transform: translateY(20px); }
      to { opacity: 1; transform: translateY(0); }
    }

    .app-card h2 {
      text-align: center;
      font-weight: 600;
      color: #b30021;
      margin-bottom: 25px;
      padding-bottom: 10px;
      border-bottom: 2px solid #f5dada;
    }
    .app-card h3 {
      font-weight: 500;
      color: #b30021;
      margin-top: 30px;
      margin-bottom: 15px;
      border-bottom: 1px solid #eee;
      padding-bottom: 5px;
    }
    .app-card h4 {
      font-weight: 600;
      color: #b30021;
      margin-top: 25px;
      margin-bottom: 15px;
      border-bottom: 1px solid #f5dada;
      padding-bottom: 5px;
      font-size: 1.3em;
    }

    .app-card p {
      font-size: 1rem;
      line-height: 1.6;
      margin-bottom: 15px;
    }
    .app-card p.contact-info {
        font-size: 0.9rem;
        color: #f5dada;
    }

    .info-panel {
      background-color: #f5dada;
      border: 1px solid #f5dada;
      border-radius: 10px;
      padding: 20px;
      margin-bottom: 25px;
      box-shadow: 0 2px 4px rgba(0,0,0,0.05);
      display: flex;
      align-items: flex-start;
      flex-wrap: wrap;
    }
    .info-panel .icon {
      font-size: 2.5em;
      color: #b30021;
      margin-right: 15px;
      flex-shrink: 0;
    }
    .info-panel .text-content {
      flex-grow: 1;
      min-width: 0;
    }
    .info-panel h4.panel-title {
        margin-top: 0;
        margin-bottom: 10px;
        color: #b30021;
        font-weight: 600;
        font-size: 1.2rem;
        border-bottom: none;
        padding-bottom: 0;
    }
    .info-panel p {
        font-size: 0.95rem;
        margin-bottom: 5px;
    }
    .info-panel p strong {
        color: #b30021;
    }
    .info-panel ul {
    padding-left: 20px;
    margin-top: 10px;
    }
    
    .info-panel a {
        color: #b30021;
        text-decoration: none;
    }
    .info-panel li {
    margin-bottom: 8px;
    color: #333;
    }
    .info-panel li strong {
    color: #b30021;
    }
    .info-panel a:hover {
        text-decoration: underline;
    }

    .form-group.shiny-input-container {
      margin-bottom: 25px;
    }
    .btn-file {
      background-color: #b30021;
      color: white;
      border-color: #b30021;
      transition: background-color 0.3s ease;
    }
    .btn-file:hover {
      background-color: #b30021;
      border-color: #b30021;
    }
    .umap-container { border-radius:15px; box-shadow:0 4px 8px rgba(0,0,0,0.1); background:#f8f9fa; padding:15px; margin-top:25px; }
    #footer { text-align:center; padding:10px 20px; font-size:13px; color:#6c757d; background-color: rgba(245,218,218,0.9); margin-top:40px; }
    .footer-logo { max-width:280px; height:auto; margin:5px 20px; display:inline-block; vertical-align:middle; }
  ")),
  div(id = "logo-section", img(src = "static/CTCeek_logo.png", alt = "CTCeek Logo")),
  div(
    class = "lab-nav-bar",
    tags$a(
      href = "https://singlecell.unife.it/",
      class = "lab-nav-btn",
      "Lab home"
    ),
    tags$a(
      href = "https://singlecell.unife.it/software/ctceek/",
      class = "lab-nav-btn",
      "CTCeek software page"
    )
  ),
  div(class = "app-card",
      h2(paste0("Welcome to CTCeek v", CTCEEK_VERSION)),
      fluidRow(
        column(6,
               div(class = "info-panel",
                   style = "margin-bottom: 20px;",
                   tags$div(class = "icon", tags$i(class = "fas fa-info-circle")),
                   tags$div(class = "text-content",
                            tags$h4(class = "panel-title", "Project Overview"),
                            tags$p("This tool is part of the CTCeek project for identifying circulating tumor cells."),
                            tags$p("CTCeek operates by leveraging the Seurat R package in several key steps:"),
                            tags$ul(
                              tags$li(tags$strong("Data Upload: "), "Upload your scRNA-seq expression matrix (e.g., RDS object, count matrix) into the app."),
                              tags$li(tags$strong("Model Loading: "), "Wait for the pre-computed reference model to load into the application. This may take a minute."),
                              tags$li(tags$strong("Cell Classification: "), "CTCeek labels each cell with ", tags$code("SingleR"), " against the reference (CTCs and blood cell types); a CTC label counts as supported only with marker evidence and no endothelial or stromal flag. ", tags$code("FindTransferAnchors"), " and ", tags$code("MapQuery"), " project the cells onto the reference UMAP for display."),
                              tags$li(tags$strong("Visualization & Export: "), "Explore results through interactive tables and download findings for further research.")
                            )
                   )
               )
        ),
        column(6,
               div(class = "info-panel",
                   tags$div(class = "icon", tags$i(class = "fas fa-microscope")),
                   tags$div(class = "text-content",
                            tags$h4(class = "panel-title", "Software Description"),
                            tagList(
                              tags$p("CTCeek is a powerful R Shiny application designed to streamline the identification of Circulating Tumor Cell (CTCs) from single-cell RNA sequencing (scRNA-seq) data. It achieves this by employing a sophisticated, anchor-based framework to measure similarity between query cells and reference cell clusters. Leveraging robust methodologies from the Seurat R package, CTCeek facilitates the accurate classification of individual cells, identifying bona fide CTCs."),
                              tags$p("Test files and documentation are available on Zenodo: ", tags$a(href = "https://doi.org/10.5281/zenodo.17780234", target = "_blank", "https://doi.org/10.5281/zenodo.17780234")),
                              tags$p("Further information and original scripts can be found at ", tags$a(href = "https://github.com/PietroAnc/CTCeek", target = "_blank", "https://github.com/PietroAnc/CTCeek")),
                              div(style = "margin-top: 12px;",
                                  tags$a(href = "https://zenodo.org/records/17780234/files/GSE255889andGSE295441.CTC.QC.136.rds?download=1",
                                         target = "_blank",
                                         class = "btn btn-primary",
                                         style = "color: white;",
                                         "Download example RDS from Zenodo"))
                            )
                   )
               )
        )
      ),
      br(),
      
      h3("1. Upload Your Seurat Object (putative CTC profiles to test)"),
      fluidRow(
        column(9, uiOutput("file_input_ui")),
        column(3, div(style="margin-top: 25px; text-align:right;", actionButton("reset_app", "Reset", class="btn-warning")))
      ),
      uiOutput("empty_state"),
      uiOutput("qc_ui"),
      plotOutput("qc_feature_plot"),
      plotOutput("qc_umi_plot"),
      plotOutput("qc_mt_plot"),
      conditionalPanel(
         condition = "output.file_uploaded",
         h3("2. Start Analysis"),
         div(style="text-align:center;", checkboxInput("qc_filter",
             "Keep only profiles with > 9,000 counts and > 1,500 detected genes (QC of the reference; recommended)", value = TRUE)),
         div(style="text-align:center;", actionButton("Start", "Analyze", class="btn-lg btn-success")),
         br()
      ),
      
      h3("3. View Analysis & Download Results"),
      withSpinner(uiOutput("dynamic_table"), type = 8, color = "#007bff"),
      uiOutput("ctc_summary"),
      conditionalPanel(
        condition = "output.analysis_complete",
        div(style="text-align:center; margin-top:10px;",
            downloadButton("download_predictions_csv", "Download Predictions (CSV)"),
            downloadButton("download_seurat_obj", "Download Annotated Seurat Object")
        )
      ),
      uiOutput("markers_zip_download_ui"),
      br(),
      
      conditionalPanel(
        condition = "output.analysis_complete",
        h3("4. Visualize Data on Reference UMAP"),
uiOutput("hide_umap_button_js"),
        div(id="umap_button_div",
            div(style="text-align:center; margin-top:20px;",
                actionButton("compute_umap","Project onto Reference UMAP", class="btn-primary"),
                helpText("Click to project your data onto the reference UMAP.")
            )),
        shinyjs::hidden(
          div(id="umap_spinner_div",
              withSpinner(plotOutput("dummy_spinner_plot_1", height="100px"), type=8),
              p("Finding anchors and projecting data onto reference UMAP, please wait..."),
              uiOutput("umap_elapsed_ui"))),
        shinyjs::hidden(
          div(id="umap_plot_div",
              div(class="umap-container",
                  plotOutput("combined_umap_plot", height=500, width="100%"),
                  downloadButton("download_umap_plot","Download UMAP Plot"))))
      ),
      
      conditionalPanel(
        condition = "output.analysis_complete",
        h3("5. Find Marker Genes per Cell Type (one-vs-all)"),
        p("Select the cell types to compare against all other cells (one-vs-all)."),
        uiOutput("group_selector_ui"),
        div(id="markers_button_div",
            div(style="text-align:center; margin-top:10px;",
                actionButton("find_markers_groups","Calculate Selected Markers", class="btn-primary"))),
        shinyjs::hidden(
          div(id="markers_spinner_div",
              withSpinner(plotOutput("dummy_spinner_plot_2", height="90px"), type=8),
              p("Calculating per-group marker genes, please wait..."),
              uiOutput("markers_elapsed_ui"))),
        uiOutput("per_group_marker_tabs")
      )
  ),
  div(id = "contact-footer",
      style = "max-width: 1680px; margin: 0 auto; width: 95%;",
      div(class = "info-panel",
          tags$div(class = "icon", tags$i(class = "fas fa-envelope")),
          tags$div(class = "text-content",
                   tags$h4(class = "panel-title", "Contact Us"),
                   tags$p("Prof. Stefano Volinia: ", tags$strong(tags$a(href = "mailto:s.volinia@unife.it", "s.volinia@unife.it"))),
                   tags$p("Pietro Ancona: ", tags$strong(tags$a(href = "mailto:ncnptr@unife.it", "ncnptr@unife.it")))
          )
      )
  ),
  
  div(id="footer",
      img(src="static/pnrr-logo.jpg", alt="PNRR Logo", class="footer-logo"),
      img(src="static/medtras.png",  alt="MedTras Logo", class="footer-logo"),
      p("Volinia Lab — Department of Translational Medicine, University of Ferrara, Italy."))
)

# --- 3. Server ---
server <- function(input, output, session) {
  options(shiny.maxRequestSize   = 4000 * 1024^2)
  options(future.globals.maxSize = 4000 * 1024^2)
  
  TARGET_CTC_TYPES <- CTC_LABEL
  
  showNotification("Loading and preparing reference data...", id="ref_load", duration=NULL, type="message")
  
  reference_seurat <- reactiveVal(.GLOBAL_REFERENCE_SEURAT_OBJ)
  reference_label_col <- reactiveVal(.GLOBAL_REFERENCE_LABEL_COL)
  
  removeNotification("ref_load")
  showNotification("App is ready.", type="message", duration=5)
  
  raw_seurat_object        <- reactiveVal(NULL)
  processed_seurat_object  <- reactiveVal(NULL)
  mapped_seurat_object     <- reactiveVal(NULL)
  is_analysis_complete     <- reactiveVal(FALSE)
  analyze_trigger          <- reactiveVal(0)
  selected_gene_for_plot   <- reactiveVal(NULL)

  output$file_uploaded <- reactive({
    return(!is.null(input$file))
  })
  outputOptions(output, "file_uploaded", suspendWhenHidden = FALSE)

  per_group_markers_rv     <- reactiveVal(NULL)
  selected_groups_rv       <- reactiveVal(NULL)
  umap_start_time         <- reactiveVal(NULL)
  markers_start_time      <- reactiveVal(NULL)

  
  reset_umap_view <- function(){
    mapped_seurat_object(NULL)
    shinyjs::hide("umap_plot_div");
    shinyjs::hide("umap_spinner_div");
    shinyjs::show("umap_button_div") }
  reset_markers_view <- function(){
    per_group_markers_rv(NULL); selected_groups_rv(NULL)
    shinyjs::hide("markers_spinner_div"); shinyjs::show("markers_button_div")
    output$per_group_marker_tabs <- renderUI({ NULL })
  }
  
  output$empty_state <- renderUI({
    if (is.null(input$file)) {
      div(style="text-align:center; padding:20px 0;",
          shiny.emptystate::empty_state_component(
            title="NO DATA FOUND. Please upload a Seurat object to get started.",
            content=tags$img(src="static/undraw_no-data_ig65.png", style="height:20rem;")
          ))
    }
  })

  file_input_trigger <- reactiveVal(0)

  output$file_input_ui <- renderUI({
    file_input_trigger()
    fileInput("file", paste0("Upload your Seurat object (.rds, max ", MAX_QUERY_CELLS, " cells)"), accept = ".rds")
  })
  
  observeEvent(input$reset_app, {
    raw_seurat_object(NULL)
    processed_seurat_object(NULL)
    mapped_seurat_object(NULL)
    is_analysis_complete(FALSE)
    analyze_trigger(0)
    selected_gene_for_plot(NULL)
    per_group_markers_rv(NULL)
    selected_groups_rv(NULL)
    umap_start_time(NULL)
    markers_start_time(NULL)
    output$qc_ui <- renderUI({ NULL })
    output$qc_feature_plot <- renderPlot({ NULL })
    output$qc_umi_plot <- renderPlot({ NULL })
    output$qc_mt_plot <- renderPlot({ NULL })
    output$dynamic_table <- renderUI({ NULL })
    output$ctc_summary <- renderUI({ NULL })
    output$markers_zip_download_ui <- renderUI({ NULL })
    output$per_group_marker_tabs <- renderUI({ NULL })
    shinyjs::hide("umap_plot_div")
    shinyjs::hide("umap_spinner_div")
    shinyjs::show("umap_button_div")
    shinyjs::hide("markers_spinner_div")
    shinyjs::show("markers_button_div")
    file_input_trigger(file_input_trigger() + 1)
    showNotification("App reset. You can upload a new Seurat object.", type = "message", duration = 4)
  })

  observeEvent(input$file, {
    req(input$file)
    
    showNotification("Loading user data and running QC checks...", id="qc_load", duration=NULL, type="message")
    raw_obj <- tryCatch({ readRDS(input$file$datapath) }, error=function(e) NULL)
    
    if (is.null(raw_obj)) {
      removeNotification("qc_load")
      showNotification("Error: cannot read RDS file.", type="error")
      return(NULL)
    }
    
    if (ncol(raw_obj) > MAX_QUERY_CELLS) {
      removeNotification("qc_load")
      raw_seurat_object(NULL)
      is_analysis_complete(FALSE); analyze_trigger(0); reset_umap_view(); reset_markers_view()
      showNotification(paste0("Error: the object has ", ncol(raw_obj), " cells; the limit is ", MAX_QUERY_CELLS,
                              ". Please subset the object and upload it again."), type="error", duration=NULL)
      return(NULL)
    }
    
    raw_seurat_object(raw_obj)
    is_analysis_complete(FALSE)
    analyze_trigger(0)
    reset_umap_view()
    reset_markers_view()
    
    gene_names <- rownames(raw_obj)
    mt_pattern <- NULL
    if (any(grepl("^MT-", gene_names))) {
      mt_pattern <- "^MT-"
    } else if (any(grepl("^mt-", gene_names))) {
      mt_pattern <- "^mt-"
    } else if (any(grepl("^Mt-", gene_names))) {
      mt_pattern <- "^Mt-"
    } else if (any(grepl("^MT_", gene_names))) {
      mt_pattern <- "^MT_"
    } else if (any(grepl("^mtr", gene_names, ignore.case = TRUE))) {
      mt_pattern <- "(?i)^mtr"
    }
    
    if (!is.null(mt_pattern)) {
      raw_obj[["percent.mt"]] <- PercentageFeatureSet(raw_obj, pattern = mt_pattern)
      message(paste("Detected mitochondrial genes using pattern:", mt_pattern))
    } else {
      raw_obj[["percent.mt"]] <- 0
      message("No mitochondrial genes detected — check gene naming convention.")
    }

    output$qc_feature_plot <- renderPlot({
      FeatureScatter(raw_obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", pt.size = 2) +
        ggtitle("QC: nCount_RNA vs nFeature_RNA")
    })
    
    output$qc_umi_plot <- renderPlot({
      VlnPlot(raw_obj, features = c("nFeature_RNA", "nCount_RNA"), ncol = 2, pt.size = 0.5) +
        ggtitle("QC: feature & UMI distributions")
    })
    
    output$qc_mt_plot <- renderPlot({
      VlnPlot(raw_obj, features = "percent.mt", pt.size = 0.5) +
        ggtitle("QC: % mitochondrial content")
    })
    
    output$qc_ui <- renderUI({
      n_cells <- ncol(raw_obj)
      n_genes <- nrow(raw_obj)
      avg_genes <- round(mean(raw_obj$nFeature_RNA))
      avg_umis  <- round(mean(raw_obj$nCount_RNA))
      avg_mt    <- round(mean(raw_obj$percent.mt), 2)
      
      genes_status <- if(avg_genes >= 200 && avg_genes <= 7000) "✓ PASS" else "⚠ CHECK"
      umis_status  <- if(avg_umis >= 500 && avg_umis <= 50000) "✓ PASS" else "⚠ CHECK"
      mt_status    <- if(avg_mt <= 10) "✓ PASS" else "⚠ CHECK"
      
      genes_color <- if(grepl("PASS", genes_status)) "#28a745" else "#ffc107"
      umis_color  <- if(grepl("PASS", umis_status)) "#28a745" else "#ffc107"
      mt_color    <- if(grepl("PASS", mt_status)) "#28a745" else "#ffc107"
      
      tagList(
        tags$h4("Quality Control Summary"),
        fluidRow(
          column(6,
                 tags$h5("Your Data", style = "color: #b30021; font-weight: 600;"),
                 tags$p(paste("Total Cells:", n_cells)),
                 tags$p(paste("Total Genes:", n_genes)),
                 tags$p(paste("Avg Genes/Cell:", avg_genes), 
                        tags$span(genes_status, style = paste0("color:", genes_color, "; font-weight: bold; margin-left: 10px;"))),
                 tags$p(paste("Avg UMIs/Cell:", avg_umis),
                        tags$span(umis_status, style = paste0("color:", umis_color, "; font-weight: bold; margin-left: 10px;"))),
                 tags$p(paste("Avg % Mitochondrial:", avg_mt, "%"),
                        tags$span(mt_status, style = paste0("color:", mt_color, "; font-weight: bold; margin-left: 10px;")))
          ),
          column(6,
                 tags$h5("Recommended Thresholds", style = "color: #b30021; font-weight: 600;"),
                 tags$ul(
                   tags$li(tags$strong("Genes/Cell: "), "200–7,000 (typical range)"),
                   tags$li(tags$strong("UMIs/Cell: "), "500–50,000 (depends on protocol)"),
                   tags$li(tags$strong("% Mitochondrial: "), "< 5% (mouse), < 10% (human)"),
                   tags$li(tags$strong("Note: "), "CTCs may have higher MT%")
                 ),
                 tags$p(style = "font-size: 0.85rem; color: #6c757d; margin-top: 10px;",
                        "Thresholds vary by tissue type and protocol. Use MAD-based filtering for adaptive QC. Please revise you QCs results and filter the rds before running the analysis when required.")
          )
        )
      )
    })
    
    removeNotification("qc_load")
    showNotification("QC complete. Review plots before proceeding.", type="message", duration=5)
  })
  
  observeEvent(input$Start, {
    req(raw_seurat_object())
    is_analysis_complete(FALSE); reset_umap_view(); reset_markers_view(); analyze_trigger(analyze_trigger()+1)
  })
  
  output$dummy_spinner_plot_1 <- renderPlot({ NULL })
  output$dummy_spinner_plot_2 <- renderPlot({ NULL })

  # client-side timers are handled in JavaScript
  
  observeEvent(analyze_trigger(), {
    if (analyze_trigger() > 0) {
      seurat_obj <- raw_seurat_object(); req(seurat_obj)
      if (isTRUE(input$qc_filter)) {
        keep <- tryCatch(qc_pass_cells(seurat_obj), error = function(e) NULL)
        if (is.null(keep)) {
          showNotification("QC filter not applied: no RNA counts found.", type = "warning", duration = 8)
        } else if (length(keep) < 3) {
          showNotification(paste0("Only ", length(keep), " of ", ncol(seurat_obj), " profiles pass the QC thresholds (> ",
                                  QC_MIN_COUNTS, " counts and > ", QC_MIN_GENES, " genes); at least 3 are needed. ",
                                  "Untick the QC option to analyse all profiles."), type = "error", duration = NULL)
          return()
        } else {
          if (length(keep) < ncol(seurat_obj)) seurat_obj <- subset(seurat_obj, cells = keep)
          showNotification(paste0("QC: ", length(keep), " of ", length(colnames(raw_seurat_object())), " profiles kept (> ",
                                  QC_MIN_COUNTS, " counts and > ", QC_MIN_GENES, " genes)."), type = "message", duration = 8)
        }
      }
      showNotification("Starting Query Preprocessing (SCTransform, PCA)...", id="query_prep_notif", type="message", duration=NULL)
      
      future_promise({
        if (!"SCT" %in% Seurat::Assays(seurat_obj)) {
          seurat_obj <- SCTransform(seurat_obj, assay="RNA", verbose=FALSE)
        }
        DefaultAssay(seurat_obj) <- "SCT"
        
        max_pcs <- min(ncol(seurat_obj), nrow(seurat_obj)) 
        n_pcs <- min(50, max_pcs - 1)
        if (n_pcs < 2) stop("Too few cells/features to compute PCA. Please provide a larger object.")
        seurat_obj <- RunPCA(seurat_obj, assay="SCT", verbose=FALSE, npcs=n_pcs)
        seurat_obj <- PrepSCTFindMarkers(seurat_obj, verbose=FALSE)
        return(seurat_obj)
      }, seed=TRUE) %...>% {
        processed_seurat_object(.)
        showNotification("Query Preprocessing Complete!", type="message", duration=5)
        is_analysis_complete(TRUE)
        removeNotification("query_prep_notif")
      } %...!% (function(e) {
        showNotification(paste("Preprocessing Error:", e$message), type="error", duration=NULL)
        is_analysis_complete(FALSE)
        removeNotification("query_prep_notif")
      })
    }
  }, ignoreInit=TRUE)
  
  output$analysis_complete <- reactive({ is_analysis_complete() })
  outputOptions(output, "analysis_complete", suspendWhenHidden=FALSE)
  
  umap_trigger <- reactiveVal(0)
  
  observeEvent(is_analysis_complete(), {
    if (is_analysis_complete()) {
      Sys.sleep(0.5)
      umap_trigger(umap_trigger() + 1)
    }
  }, ignoreInit = TRUE)
  
  observeEvent(input$compute_umap, {
    umap_trigger(umap_trigger() + 1)
  })
  
  observeEvent(umap_trigger(), {
    if (umap_trigger() == 0) return()
    
    query_seurat <- processed_seurat_object(); req(query_seurat)
    ref_obj  <- reference_seurat(); req(ref_obj)
    ref_col  <- reference_label_col()
    
    shinyjs::hide("umap_button_div"); shinyjs::show("umap_spinner_div")
    umap_start_time(Sys.time())
    showNotification("Starting UMAP projection...", id="umap_proj_notif", type="message", duration=NULL)
    
    future_promise({

      common_sct_features <- intersect(VariableFeatures(ref_obj), VariableFeatures(query_seurat))
      if (length(common_sct_features) < 200) {
        stop(paste("Low feature overlap between reference and query:", length(common_sct_features)))
      }
      
      k_score_safe  <- min(30, ncol(query_seurat) - 1, ncol(ref_obj) - 1)
      k_weight_safe <- min(20, ncol(query_seurat) - 1)
      
      pcs_ref   <- if ("pca" %in% Reductions(ref_obj)) ncol(Embeddings(ref_obj[["pca"]])) else 30
      pcs_query <- if ("pca" %in% Reductions(query_seurat)) ncol(Embeddings(query_seurat[["pca"]])) else 30
      max_dims  <- min(50, pcs_ref, pcs_query)
      if (max_dims < 5) stop("Too few shared PCs for projection.")
      
      anchors <- FindTransferAnchors(
        reference = ref_obj,
        query = query_seurat,
        normalization.method = "SCT",
        recompute.residuals = TRUE,
        features = common_sct_features,
        reference.reduction = "pca",
        dims = 1:max_dims,
        k.score = k_score_safe
      )
      
      umap_model_name <- if ("umap.scanorama" %in% Reductions(ref_obj)) "umap.scanorama" else "umap"
      if (is.null(ref_obj[[umap_model_name]]@misc$model)) {
        message("⚠️ Reference UMAP model not found, recomputing transferable model...")
        ref_obj <- RunUMAP(ref_obj, reduction = "pca", dims = 1:max_dims, return.model = TRUE)
        umap_model_name <- "umap"
      }
      
      refdata_vec <- ref_obj@meta.data[[ref_col]]
      if (is.data.frame(refdata_vec) || is.matrix(refdata_vec)) refdata_vec <- refdata_vec[, 1]
      refdata_vec <- as.vector(refdata_vec)
      names(refdata_vec) <- colnames(ref_obj)
      
      mapped_query <- MapQuery(
        anchorset = anchors,
        reference = ref_obj,
        query = query_seurat,
        refdata = setNames(list(refdata_vec), ref_col),
        reference.reduction = "pca",
        reduction.model = umap_model_name,
        transferdata.args = list(k.weight = k_weight_safe)
      )
      
      possible_names <- c(ref_col, paste0("predicted.", ref_col))
      actual_prediction_col <- intersect(possible_names, colnames(mapped_query@meta.data))
      if (length(actual_prediction_col) == 0) {
        stop(paste("Could not find transferred metadata column. Looked for:",
                   paste(possible_names, collapse = " or ")))
      }
      mapped_query$Anchor_label <- mapped_query[[actual_prediction_col[1]]]   # anchor transfer: display only
      sr <- tryCatch(ctceek_singler_label(mapped_query, .GLOBAL_SINGLER_REF, threads = SINGLER_THREADS), error = function(e) {
        message("SingleR label not computed: ", conditionMessage(e)); NULL })
      if (!is.null(sr)) {
        mapped_query <- AddMetaData(mapped_query, sr)
        mapped_query$CTCeek_final_prediction <- sr[colnames(mapped_query), "SingleR_label"]
        mapped_query$label_method <- "SingleR"
      } else {
        mapped_query$CTCeek_final_prediction <- mapped_query$Anchor_label
        mapped_query$label_method <- "anchors (SingleR failed)"
      }
      
      sc <- tryCatch(compute_marker_scores(mapped_query), error = function(e) {
        message("Marker scores not computed: ", conditionMessage(e)); NULL })
      if (!is.null(sc)) mapped_query <- AddMetaData(mapped_query, sc)
      if (all(c("n_counts", "n_genes") %in% colnames(mapped_query@meta.data)))
        mapped_query$QC_pass <- mapped_query$n_counts > QC_MIN_COUNTS & mapped_query$n_genes > QC_MIN_GENES
      mapped_query$CTC_supported <- add_ctc_support(mapped_query@meta.data, min_score = CTC_SCORE_MIN)
      mapped_query$CTC_support_reason <- ctc_support_reason(mapped_query@meta.data)
      # supported platelet-rich profiles are reported as platelet-coated CTCs (SingleR label kept in SingleR_label)
      pc <- mapped_query$CTCeek_final_prediction %in% PLATELET_LABEL & mapped_query$CTC_supported %in% TRUE
      if (any(pc)) mapped_query$CTCeek_final_prediction[pc] <- PLATELET_COATED_LABEL
      
      mapped_query
    }, seed=TRUE) %...>% {
      removeNotification("umap_proj_notif")
      umap_start_time(NULL)
      showNotification("Projection complete!", type="message", duration=4)
      mapped_seurat_object(.)
      shinyjs::hide("umap_spinner_div"); shinyjs::show("umap_plot_div")
    } %...!% (function(e) {
      removeNotification("umap_proj_notif")
      umap_start_time(NULL)
      showNotification(paste("Error during UMAP projection:", e$message), type="error", duration=NULL)
      reset_umap_view()
    })
  })
  
combined_umap_plot_reactive <- reactive({
  req(processed_seurat_object())
  query_mapped <- mapped_seurat_object()
  req("ref.umap" %in% names(query_mapped@reductions))
  ref_obj <- reference_seurat(); req(ref_obj)
  ref_col <- reference_label_col()
  
  p1 <- DimPlot(ref_obj, reduction="umap.scanorama", group.by=ref_col, label=TRUE, repel=TRUE) +
    NoLegend() + ggtitle("Reference Cells")+
    xlab("UMAP1") +
    ylab("UMAP2")
  
  p1_build <- ggplot_build(p1)
  x_limits <- p1_build$layout$panel_params[[1]]$x.range
  y_limits <- p1_build$layout$panel_params[[1]]$y.range
  
  p1 <- p1 + coord_fixed(xlim = x_limits, ylim = y_limits)
  
  p2 <- DimPlot(query_mapped, reduction="ref.umap", group.by="CTCeek_final_prediction",
                pt.size=1.5, label=TRUE, repel=TRUE) +
    ggtitle("Query Cells Projected on Reference") +
    xlab("UMAP1") +
    ylab("UMAP2") +
    coord_fixed(xlim = x_limits, ylim = y_limits)
  
  p1 + p2
})

output$combined_umap_plot <- renderPlot({ combined_umap_plot_reactive() })
output$hide_umap_button_js <- renderUI({
  req(mapped_seurat_object())
  tags$script(HTML("setTimeout(function(){ if(window.Shiny) { $('#umap_button_div').hide(); $('#umap_status_div').hide(); $('#umap_spinner_div').hide(); } }, 50);"))
})

output$download_umap_plot <- downloadHandler(
  filename = function() { "CTCeek_UMAP.png" },
  content  = function(file) { 
    ggsave(file, plot = combined_umap_plot_reactive(), width=14, height=7, dpi=300) 
  }
)

  output$dynamic_table <- renderUI({
    req(is_analysis_complete(), mapped_seurat_object())
    tagList(h4("Cell Metadata with Predictions"), DTOutput("prediction_table"))
  })
  
  output$prediction_table <- renderDT({
    req(mapped_seurat_object())
    md <- mapped_seurat_object()@meta.data
    if (!("CTCeek_final_prediction" %in% colnames(md))) return(NULL)
    display_df <- data.frame(Cell_Barcode = rownames(md), Predicted_Cell_Type = md$CTCeek_final_prediction)
    sc_cols <- intersect(c(SCORE_COLS, LABEL_COLS), colnames(md))
    if (length(sc_cols)) display_df <- cbind(display_df, md[, sc_cols, drop = FALSE])
    datatable(display_df, options = list(pageLength=10, scrollX=TRUE), rownames=FALSE)
  })
  
  output$download_predictions_csv <- downloadHandler(
    filename = function() { "CTCeek_Predictions.csv" },
    content  = function(file) {
      req(mapped_seurat_object())
      md <- mapped_seurat_object()@meta.data
      df <- data.frame(Cell_Barcode = rownames(md), Predicted_Cell_Type = md$CTCeek_final_prediction)
      sc_cols <- intersect(c(SCORE_COLS, LABEL_COLS), colnames(md))
      if (length(sc_cols)) df <- cbind(df, md[, sc_cols, drop = FALSE])
      write.csv(df, file, row.names = FALSE)
    }
  )
  
  output$ctc_summary <- renderUI({
    req(is_analysis_complete(), mapped_seurat_object())
    md <- mapped_seurat_object()@meta.data
    n_lab <- sum(md$CTCeek_final_prediction %in% TARGET_CTC_TYPES, na.rm = TRUE)
    has_sup <- "CTC_supported" %in% colnames(md) && any(!is.na(md$CTC_supported))
    n <- if (has_sup) sum(md$CTC_supported %in% TRUE) else n_lab
    n_unsup <- if (has_sup) sum(md$CTCeek_final_prediction %in% TARGET_CTC_TYPES & !(md$CTC_supported %in% TRUE)) else 0
    n_plt <- sum(md$CTCeek_final_prediction %in% PLATELET_COATED_LABEL)
    note <- paste0(
      if (n_plt > 0) paste0("<br><span style='font-weight:normal; font-size:0.95rem;'>", n_plt,
                            " of them platelet-coated CTC(s) (platelet-rich profiles with CTC marker evidence).</span>") else "",
      if (n_unsup > 0) paste0("<br><span style='font-weight:normal; font-size:0.95rem;'>", n_unsup,
                              " further CTC label(s) not supported by the marker scores (column CTC_support_reason).</span>") else "")
    if (n > 0) {
      div(style="font-weight:bold; font-size:1.1rem; padding:10px; margin-top:10px; background:#d4edda; color:#155724; border-radius:8px; text-align:center;",
          HTML(paste0("<strong>", n, " CTC(s) found!</strong>", note)))
    } else {
      div(style="font-weight:bold; font-size:1.1rem; padding:10px; margin-top:10px; background:#fff3cd; color:#856404; border-radius:8px; text-align:center;",
          HTML(paste0("No CTCs detected.", note)))
    }
  })
  
  output$download_seurat_obj <- downloadHandler(
    filename = function() { "CTCeek_Seurat_Object.rds" },
    content  = function(file) {
      req(mapped_seurat_object())
      saveRDS(mapped_seurat_object(), file = file) }
  )
  
  output$group_selector_ui <- renderUI({
    req(mapped_seurat_object())
    md <- mapped_seurat_object()@meta.data
    labs <- sort(unique(as.character(md$CTCeek_final_prediction)))
    priority <- c("CTC","platelet-coated CTC","non-CTC contaminant","NK","NK cells","CD4 T","CD8 T","T cells","B cells","Monocytes")
    ordered <- unique(c(priority[priority %in% labs], setdiff(labs, priority)))
    checkboxGroupInput("groups_to_run", NULL, choices = ordered,
                       selected = intersect(ordered, c("CTC","platelet-coated CTC","NK","CD8 T","CD4 T")))
  })
  
  observeEvent(input$find_markers_groups, {
    req(mapped_seurat_object(), input$groups_to_run)
    shinyjs::hide("markers_button_div"); shinyjs::show("markers_spinner_div")
    markers_start_time(Sys.time())
    
    groups <- input$groups_to_run
    selected_groups_rv(groups)
    current_mapped <- mapped_seurat_object()
    
    future_promise({
      seurat_obj <- current_mapped
      if (!"CTCeek_final_prediction" %in% colnames(seurat_obj@meta.data))
        stop("Prediction metadata ('CTCeek_final_prediction') not found. Ensure UMAP projection is complete.")
      
      Idents(seurat_obj) <- "CTCeek_final_prediction"
      DefaultAssay(seurat_obj) <- "SCT"
      
      out_list <- list()
      for (g in groups) {
        if (!(g %in% levels(Idents(seurat_obj)))) next
        mk <- tryCatch(
          FindMarkers(seurat_obj, ident.1 = g, assay = "SCT", only.pos = TRUE, verbose = FALSE),
          error = function(e) { NULL }
        )
        if (!is.null(mk) && nrow(mk) > 0) {
          mk$gene <- rownames(mk)
          mk <- mk[, c("gene","p_val","avg_log2FC","pct.1","pct.2","p_val_adj")]
          out_list[[g]] <- mk
        } else {
          out_list[[g]] <- data.frame(
            gene = character(0),
            p_val = numeric(0),
            avg_log2FC = numeric(0),
            pct.1 = numeric(0),
            pct.2 = numeric(0),
            p_val_adj = numeric(0)
          )
        }
      }
      out_list
    }, seed = TRUE) %...>% (function(res_list) {
      per_group_markers_rv(res_list)
      markers_start_time(NULL)
      shinyjs::hide("markers_spinner_div"); shinyjs::show("markers_button_div")
      
      output$per_group_marker_tabs <- renderUI({
        req(per_group_markers_rv())
        tabs <- lapply(names(per_group_markers_rv()), function(g) {
          safe_id <- make.names(g)
          tabPanel(
            title = g,
            fluidRow(
              column(12,
                     DTOutput(outputId = paste0("tbl_", safe_id)),
                     downloadButton(outputId = paste0("dl_", safe_id), label = paste0("Download ", g, " markers"))
              )
            )
          )
        })
        do.call(tabsetPanel, c(id = "marker_tabs", tabs))
      })
      
      lapply(names(res_list), function(g) {
        local({
          grp <- g
          safe_id <- make.names(g)
          df  <- res_list[[grp]]
          output[[paste0("tbl_", safe_id)]] <- renderDT({
            datatable(df, rownames = FALSE, selection = 'single',
                      options = list(pageLength = 10, scrollX = TRUE))
          })
          output[[paste0("dl_", safe_id)]] <- downloadHandler(
            filename = function() paste0("Markers_", gsub("[^A-Za-z0-9_]+","_", grp), ".csv"),
            content  = function(file) write.csv(df, file, row.names = FALSE)
          )
        })
      })
      
      output$markers_zip_download_ui <- renderUI({
        req(per_group_markers_rv())
        div(style="text-align:center; margin-top:10px;",
            downloadButton("download_all_markers_zip", "Download ALL marker tables (ZIP)"))
      })
      
    }) %...!% (function(e) {
      markers_start_time(NULL)
      shinyjs::hide("markers_spinner_div"); shinyjs::show("markers_button_div")
      showNotification(paste("Marker Calculation Error:", e$message), type="error", duration=NULL)
    })
  })
  
  output$download_all_markers_zip <- downloadHandler(
    filename = function() { "CTCeek_AllMarkers.zip" },
    content = function(file) {
      req(per_group_markers_rv())
      td <- tempdir()
      fpaths <- c()
      for (nm in names(per_group_markers_rv())) {
        fn <- file.path(td, paste0("Markers_", gsub("[^A-Za-z0-9_]+","_", nm), ".csv"))
        write.csv(per_group_markers_rv()[[nm]], fn, row.names = FALSE)
        fpaths <- c(fpaths, fn)
      }
      oldwd <- getwd(); setwd(td)
      utils::zip(zipfile = file, files = basename(fpaths))
      setwd(oldwd)
    }
  )
  
}

# --- 4. Run App ---
shinyApp(ui = ui, server = server)
