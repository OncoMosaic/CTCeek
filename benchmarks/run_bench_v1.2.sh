#!/usr/bin/env bash
# run_bench_v1.2.sh - CTCeek v1.2 benchmark outputs in bench/: the app's calls (benchmarks/ctceek_score_headless.R, the app's code) for the 90
# GSE255889 sorted CTCs (QC filter on, as in the app) and the other 46 profiles of the external cohort (QC filter off: every profile labelled),
# Supplementary Fig. 13 and Supplementary Tables 18 and 19 (supp_fig_ctceek_lineage.R; files without item number) and bench/MD5SUMS. Run from the repository folder with config.R set.
set -euo pipefail
R=$(cd "$(dirname "$0")/.." && pwd); B=$R/bench; mkdir -p "$B/queries"
cfg() { Rscript -e "source('$R/config.R'); cat($1)"; }
APP=$(cfg CTCEEK_APP); SREF=$(cfg SINGLER_REF_FILE); AREF=$(cfg ANCHOR_REF_FILE)
Rscript "$R/benchmarks/make_external_queries.R" "$B/queries" > "$B/queries/make_external_queries.log" 2>&1
Rscript "$R/benchmarks/ctceek_score_headless.R" "$APP" "$SREF" "$AREF" "$B/queries/external_90.rds" "$B/CTCeek_Predictions_v1.2_90.csv" TRUE > "$B/score_90.log" 2>&1
Rscript "$R/benchmarks/ctceek_score_headless.R" "$APP" "$SREF" "$AREF" "$B/queries/external_other46.rds" "$B/CTCeek_Predictions_v1.2_other46.csv" FALSE > "$B/score_other46.log" 2>&1
(cd "$B" && Rscript "$R/benchmarks/supp_fig_ctceek_lineage.R" CTCeek_Predictions_v1.2_90.csv ctceek_lineage > ctceek_lineage.log 2>&1)
(cd "$B" && find . -maxdepth 1 -type f ! -name MD5SUMS ! -name "*.log" | sort | xargs md5sum > MD5SUMS)
echo "bench written: $B"
