# supp_fig_ctceek_workflow.R - Supplementary Fig. 12 of the article: the CTCeek workflow (v1.2), drawn from the code it describes,
# in the style of the v1 figure (reference in navy, query in dark red, display-only steps in a dashed grey frame).
# Thresholds, limits, labels and gene lists are read from app.R (benchmarks/ctceek_app_env.R: the app's data files); the composition of the
# SingleR reference from its .rds.
# Assets folder: the screenshots of the v1.2 application, panels b-c (required; the script stops
# without them; the v1.1 screenshots are not used): screen_table_v1.2.png and screen_umap_v1.2.png; screen_qc_v1.2.png is optional.
# Usage: Rscript supp_fig_ctceek_workflow.R <app.R> <SingleR reference .rds> [output prefix] [assets folder]
if (!exists("CTCEEK_REPO_DIR")) source(Sys.getenv("CTCEEK_CONFIG", file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "config.R")))   # config.R of the repository (or CTCEEK_CONFIG)
suppressMessages({ library(grid); library(Matrix) })
args <- commandArgs(trailingOnly = TRUE)
APP <- args[1]; SREF <- args[2]; OUT <- if (length(args) >= 3) args[3] else "ctceek_workflow"
ASSETS <- if (length(args) >= 4) args[4] else ""
SCREENS_REQUIRED <- c(table = "screen_table_v1.2.png", umap = "screen_umap_v1.2.png"); SCREEN_OPTIONAL <- c(qc = "screen_qc_v1.2.png")
.miss <- SCREENS_REQUIRED[!file.exists(file.path(ASSETS, SCREENS_REQUIRED))]
if (!nzchar(ASSETS) || length(.miss))
  stop("The workflow figure needs screenshots of the v1.2 application, not found in the assets folder (", if (nzchar(ASSETS)) ASSETS else "not given", "): ",
       paste(.miss, collapse = ", "), ". Take them from the running app (see README, 'Benchmark outputs') and save them there; the v1.1 screenshots are not used.")
img <- function(f) { p <- file.path(ASSETS, f)
  if (file.exists(p)) png::readPNG(p) else { message("not found, left out: ", p); NULL } }
SCR <- c(list(qc = img(SCREEN_OPTIONAL[["qc"]])), lapply(SCREENS_REQUIRED, img))[c("qc", "table", "umap")]
SCR <- SCR[!vapply(SCR, is.null, logical(1))]
stopifnot(file.exists(APP), file.exists(SREF))
if (!isTRUE(l10n_info()$`UTF-8`)) invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))   # for the ≥ and ≤ signs

# ---- values from app.R (benchmarks/ctceek_app_env.R) ----------------------------
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "ctceek_app_env.R"))
ctceek_load_app(APP)
stopifnot(all(vapply(c("MAX_QUERY_CELLS", "QC_MIN_COUNTS", "QC_MIN_GENES", "CTC_SCORE_MIN", "EPI_SCORE_MIN", "GENE_LISTS", "CTC_LABEL",
                       "PLATELET_LABEL", "PLATELET_COATED_LABEL"), exists, logical(1))))
G <- list(SCORE_CTC = GENE_LISTS$CTC, SCORE_PAN_STATE = GENE_LISTS$PAN_STATE, SCORE_EPI = GENE_LISTS$EPI,
          FLAG_ENDO = GENE_LISTS$FLAG_ENDO, FLAG_STROMAL = GENE_LISTS$FLAG_STROMAL)

# ---- composition of the SingleR reference --------------------------------------
sref <- readRDS(SREF); lab <- as.character(sref$labels)
n_ctc <- sum(lab == CTC_LABEL); n_plt <- sum(lab == PLATELET_LABEL)
n_bulk <- if (!is.null(sref$info$platelets_bulk$n)) sref$info$platelets_bulk$n else NA
pbmc <- lab[!lab %in% c(CTC_LABEL, PLATELET_LABEL)]
n_genes <- nrow(sref$logcounts); rm(sref)
stopifnot(n_ctc > 0, n_plt > 0, !is.na(n_bulk))
cat("Reference:", n_ctc, "CTC;", length(pbmc), "PBMCs in", length(unique(pbmc)), "types;",
    n_plt, "platelets (", n_bulk, "bulk );", n_genes, "genes\n")
f0 <- function(x) formatC(x, format = "d", big.mark = ",")
f2 <- function(x) formatC(x, format = "f", digits = 2)

# ---- style ---------------------------------------------------------------------
NAVY <- "#1F2A55"; RED <- "#7A1F1F"; RED2 <- "#7B4747"; FRAME <- "#9A9CA6"
W <- 180; HW <- 128                                    # width and height of the workflow (panel a), mm
GAP <- 4; SW <- if (length(SCR)) (W - 2 - GAP * (length(SCR) - 1)) / length(SCR) else 0   # slot width of each screenshot
SH <- vapply(SCR, function(im) SW * nrow(im) / ncol(im), numeric(1))                       # its height at full slot width
HS <- if (length(SCR)) min(max(SH), 70) + 9 else 0     # height of the screenshot row (panels b-d), mm
H <- HW + HS
TITLE_PT <- 7; BODY_PT <- 6.2

# box: centre (x, y), width, height in mm; first line bold, other lines plain; white text
box <- function(x, y, w, h, title, body = NULL, col = RED, dashed_inner = FALSE) {
  vp <- viewport(x = unit(x, "mm"), y = unit(y, "mm"), width = unit(w, "mm"), height = unit(h, "mm"))
  grid.roundrect(vp = vp, r = unit(1.2, "mm"), gp = gpar(fill = col, col = NA))
  if (dashed_inner) grid.roundrect(vp = vp, width = unit(w - 1.4, "mm"), height = unit(h - 1.4, "mm"), r = unit(0.9, "mm"),
                                   gp = gpar(fill = NA, col = "#C9CEE6", lty = "22", lwd = 0.6))
  nb <- length(body); lh <- BODY_PT * 0.42                # line height in mm
  y0 <- (nb * lh + TITLE_PT * 0.42) / 2
  grid.text(title, vp = vp, x = 0.5, y = unit(h / 2 + y0 - TITLE_PT * 0.21, "mm"),
            gp = gpar(col = "white", fontface = "bold", fontsize = TITLE_PT))
  for (i in seq_len(nb))
    grid.text(body[i], vp = vp, x = 0.5, y = unit(h / 2 + y0 - TITLE_PT * 0.42 - (i - 0.5) * lh, "mm"),
              gp = gpar(col = "white", fontsize = BODY_PT))
  invisible(list(x = x, y = y, w = w, h = h))
}
arr <- function(x, y) grid.lines(unit(x, "mm"), unit(y, "mm"), gp = gpar(lwd = 1.6, col = "#222222", fill = "#222222", linejoin = "mitre"),
                                 arrow = arrow(length = unit(1.8, "mm"), type = "closed", angle = 25))
top <- function(b) b$y + b$h / 2; bot <- function(b) b$y - b$h / 2; lft <- function(b) b$x - b$w / 2; rgt <- function(b) b$x + b$w / 2

tag <- function(l, x, y) grid.text(l, x = unit(x, "mm"), y = unit(y, "mm"), just = c("left", "top"),
                                   gp = gpar(fontface = "bold", fontsize = 9))
# panels b-d: screenshots side by side, each scaled into its slot with a thin grey frame and a title
draw_screens <- function() {
  ttl <- c(qc = "Quality-control plots", table = "Labels and supported CTC calls", umap = "Projection on the reference UMAP")
  n <- length(SCR); gap <- GAP; sw <- SW; sh <- HS - 9
  for (i in seq_len(n)) {
    k <- names(SCR)[i]; im <- SCR[[k]]; x0 <- 1 + (i - 1) * (sw + gap)
    ar <- ncol(im) / nrow(im); w <- min(sw, sh * ar); h <- w / ar
    tag(letters[i + 1], x0, HS - 1)
    grid.text(ttl[[k]], x = unit(x0 + 4, "mm"), y = unit(HS - 1.4, "mm"), just = c("left", "top"), gp = gpar(fontsize = TITLE_PT, fontface = "bold", col = RED))
    xc <- x0 + sw / 2; yc <- HS - 7 - h / 2               # top-aligned under the title
    grid.raster(im, x = unit(xc, "mm"), y = unit(yc, "mm"), width = unit(w, "mm"), height = unit(h, "mm"))
    grid.rect(x = unit(xc, "mm"), y = unit(yc, "mm"), width = unit(w, "mm"), height = unit(h, "mm"), gp = gpar(fill = NA, col = FRAME, lwd = 0.6))
  }
}

draw <- function() {
  grid.newpage()
  pushViewport(viewport(width = unit(W, "mm"), height = unit(H, "mm")))
  if (length(SCR)) draw_screens()
  pushViewport(viewport(x = 0, y = unit(HS, "mm"), width = unit(W, "mm"), height = unit(HW, "mm"), just = c("left", "bottom")))
  if (length(SCR)) tag("a", 1, HW - 1)
  # frames (drawn first, behind the boxes)
  grid.roundrect(x = unit(138.5, "mm"), y = unit(65, "mm"), width = unit(81, "mm"), height = unit(64, "mm"), r = unit(3, "mm"),
                 gp = gpar(fill = NA, col = FRAME, lty = "44", lwd = 1.1))
  grid.text("display only: does not enter the call", x = unit(176, "mm"), y = unit(35.5, "mm"), just = "right",
            gp = gpar(col = "#6E7080", fontsize = BODY_PT, fontface = "italic"))
  grid.circle(x = unit(25, "mm"), y = unit(103, "mm"), r = unit(22, "mm"), gp = gpar(fill = "#EEEEF1", col = NA))

  # reference (navy)
  r1 <- box(25, 118, 44, 11, sprintf("%s CTCs of this study", f0(n_ctc)),
            "high-confidence and stable co-clustered", NAVY, TRUE)
  r2 <- box(25, 103, 44, 11, sprintf("%s PBMCs", f0(length(pbmc))),
            sprintf("pbmcsca, %d Azimuth cell types", length(unique(pbmc))), NAVY, TRUE)
  r3 <- box(25, 88, 44, 11, sprintf("%s platelets", f0(n_plt)),
            sprintf("%s bulk (GSE68086) + %s single-cell", f0(n_bulk), f0(n_plt - n_bulk)), NAVY, TRUE)
  r4 <- box(25, 66, 44, 14, "SingleR reference", c("raw counts, log-normalised", sprintf("%s genes", f0(n_genes))), NAVY, TRUE)
  arr(c(25, 25), c(bot(r3), top(r4)))

  # query (dark red)
  q1 <- box(73, 118, 44, 11, ".rds query upload", sprintf("raw RNA counts, \u2264 %s profiles", f0(MAX_QUERY_CELLS)), RED, TRUE)
  q2 <- box(73, 103, 44, 11, "QC filter", sprintf("> %s counts, > %s genes", f0(QC_MIN_COUNTS), f0(QC_MIN_GENES)), RED, TRUE)
  q3 <- box(73, 66, 44, 14, "SingleR label", c("each profile labelled", "independently"), RED)
  q4 <- box(73, 46, 44, 17, "UCell scores and flags",
            c(sprintf("CTC (%d genes), epithelial (%d),", length(G$SCORE_CTC), length(G$SCORE_EPI)),
              sprintf("TM4SF1/TNFRSF12A (%d);", length(G$SCORE_PAN_STATE)),
              "endothelial and stromal flags"), RED)
  q5 <- box(50, 22, 92, 17, "Supported CTC call",
            c(sprintf("%s label: QC passed, no flag, CTC score \u2265 %s, epithelial score \u2265 %s", CTC_LABEL, formatC(CTC_SCORE_MIN, format = "f", digits = 3),
                      formatC(EPI_SCORE_MIN, format = "f", digits = 3)),
              sprintf("%s label meeting the CTC conditions: %s", PLATELET_LABEL, PLATELET_COATED_LABEL)), RED)
  q6 <- box(50, 5.5, 92, 9, "Results table (.csv)", "label, supported call and reason, scores, flags, QC values", RED2)
  arr(c(73, 73), c(bot(q1), top(q2)))
  arr(c(rgt(r4), lft(q3)), c(66, 66))
  arr(c(73, 73), c(bot(q2), top(q3)))
  arr(c(73, 73), c(bot(q3), top(q4)))
  arr(c(73, 73), c(bot(q4), top(q5)))
  arr(c(50, 50), c(bot(q5), top(q6)))

  # display branch (inside the dashed frame)
  d1 <- box(113, 84, 26, 11, "SCTransform", "and PCA", RED2)
  a1 <- box(153, 84, 42, 11, "Anchor reference", c("SCT model and UMAP of the", "CTC/PBMC integration"), NAVY, TRUE)
  d2 <- box(133, 64, 56, 12, "FindTransferAnchors and MapQuery", "anchor label reported, not used for the call", RED2)
  d3 <- box(133, 44, 40, 12, "UMAP projection", "query in the reference embedding", RED2)
  d4 <- box(146, 22, 56, 17, "Find marker genes", c("per CTCeek label (one vs all,", "selected labels; SCT data);", "descriptive, after the call"), RED2)
  arr(c(rgt(q2), 113, 113), c(103, 103, top(d1)))
  arr(c(113, 113), c(bot(d1), top(d2)))
  arr(c(153, 153), c(bot(a1), top(d2)))
  arr(c(133, 133), c(bot(d2), top(d3)))
  arr(c(rgt(q5), lft(d4)), c(22, 22))

  # key
  box(150, 5.5, 14, 5, "Query", NULL, RED); box(168, 5.5, 18, 5, "Reference", NULL, NAVY)
  popViewport(); popViewport()
}

dev <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
dev(paste0(OUT, ".pdf"), width = W / 25.4, height = H / 25.4); draw(); invisible(dev.off())
png(paste0(OUT, ".png"), width = W / 25.4, height = H / 25.4, units = "in", res = 300); draw(); invisible(dev.off())
cat("Written:", paste0(OUT, c(".pdf", ".png")), "\n")
