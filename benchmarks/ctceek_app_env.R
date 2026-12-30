# ctceek_app_env.R - the app's own definitions for the benchmark and figure scripts (v1.2): every top-level assignment of app.R before the UI
# (constants, labels, gene lists and thresholds read from the data files, functions) is evaluated from the app file, in the app's folder
# (the data files are read relative to it), except the start-up loading of the reference objects (.GLOBAL_*). Nothing is copied from app.R.
ctceek_load_app <- function(app, envir = globalenv()) {
  app <- normalizePath(app, mustWork = TRUE); env <- new.env()
  old <- setwd(dirname(app)); on.exit(setwd(old))
  for (e in parse(app, keep.source = FALSE)) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]])) {
      nm <- as.character(e[[2]]); if (nm %in% c("ui", "server")) break
      if (!startsWith(nm, ".GLOBAL_")) eval(e, env)
    }
  }
  for (nm in ls(env, all.names = TRUE)) assign(nm, get(nm, env), envir = envir)
  invisible(ls(env, all.names = TRUE))
}
# The app's final call (server code of app.R): a supported profile labelled PLATELET_LABEL is reported as PLATELET_COATED_LABEL.
# Label constants from app.R (v1.2); an app file without them (v1.1, used only to reproduce its outputs) uses the v1.1 strings.
ctceek_final_call <- function(label, supported) {
  pl <- if (exists("PLATELET_LABEL")) PLATELET_LABEL else "Platelet"
  pc <- if (exists("PLATELET_COATED_LABEL")) PLATELET_COATED_LABEL else "platelet-coated CTC"
  ifelse(label %in% pl & supported %in% TRUE, pc, label)
}

# Benchmark inputs (Stage C4): files listed in BENCH_INPUTS_MD5SUMS (md5sum format, by file name) are checked before reading; a file not listed,
# missing or with another md5 stops the script. ctceek_check_inputs() lists every missing input at once.
ctceek_input_md5 <- function() { if (!exists("BENCH_INPUTS_MD5SUMS") || !file.exists(BENCH_INPUTS_MD5SUMS)) stop("BENCH_INPUTS_MD5SUMS not set or not found (config.R)")
  x <- utils::read.table(BENCH_INPUTS_MD5SUMS, colClasses = "character", col.names = c("md5", "file")); setNames(x$md5, basename(x$file)) }
ctceek_check_inputs <- function(files) { miss <- files[!file.exists(files)]
  if (length(miss)) stop("benchmark inputs missing: ", paste(miss, collapse = ", "))
  m <- ctceek_input_md5(); nl <- basename(files)[!basename(files) %in% names(m)]
  if (length(nl)) stop("benchmark inputs not listed in ", BENCH_INPUTS_MD5SUMS, ": ", paste(nl, collapse = ", ")); invisible(TRUE) }
ctceek_read_input <- function(f) { ctceek_check_inputs(f); m <- ctceek_input_md5()
  if (!identical(unname(tools::md5sum(f)), m[[basename(f)]])) stop("md5 of ", f, " differs from ", BENCH_INPUTS_MD5SUMS)
  message("md5 checked: ", basename(f)); readRDS(f) }
