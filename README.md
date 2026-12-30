# CTCeek v1.2

CTCeek labels single-cell RNA-seq profiles as circulating tumour cells (CTCs) or blood cells, as a Shiny
application. Version 1.2 replaces v1.1 (reference rebuilt from the final analysis of the paper; mesenchymal-like label
removed; gene lists and thresholds in data files). v1 is at https://github.com/PietroAnc/CTCeek. The analysis of the paper is in
https://github.com/OncoMosaic/panCTC-markers.

## What it does

- **Label:** each profile is labelled with SingleR (`de.method = "wilcox"`, `fine.tune = TRUE`) against the curated
  reference: CTCs, PBMC cell types (pbmcsca) and a platelet class. SingleR scores every profile on its own, so a label
  does not depend on the other profiles of the upload.
- **Marker scores:** UCell scores on raw counts: the CTC score (the pan-CTC markers replicated in the paper's external
  cohort), the TM4SF1/TNFRSF12A score (reported) and the epithelial score. Gene lists: `data/ctceek_gene_lists_v1.2.tsv`
  (md5 in `.md5`; made by `reference/freeze_gene_lists.R` from the paper's marker-rule output).
- **Flags:** an endothelial flag (at least 2 of CDH5, TIE1, TEK, KDR, CLEC14A, ROBO4 detected) and a stromal flag
  (at least 2 of FAP, COL3A1, PLN, LMOD1, CNN1).
- **Supported CTC calls:** a CTC label is supported if CTC score and epithelial score reach their thresholds, no flag is
  raised and the profile passes QC. Thresholds: `data/ctceek_thresholds_v1.2.tsv` (md5 in `.md5`; made by
  `reference/calibrate_thresholds.R`: the 99th percentile of each score among the reference PBMCs and platelets). The rule
  filters profiles that already carry a CTC label; it is not a classifier on its own.
- **Platelet-coated CTCs:** a profile labelled Platelet that meets the CTC condition is reported as a platelet-coated CTC.
- **Anchor projection:** Seurat anchor mapping onto the reference UMAP is computed for display only; it does not change
  the label.
- **Limits and QC:** at most 10,000 profiles per upload. Default QC keeps profiles with > 9,000 counts and > 1,500
  detected genes; a profile that fails QC is never supported.

`CTC_supported` and `CTC_support_reason` are NA when the predicted label is not a CTC label (CTC or platelet-coated CTC),
because no support is then assessed. For a CTC label, `CTC_supported` is NA and `CTC_support_reason` is "scores not
available" when the marker scores could not be computed; otherwise `CTC_supported` is TRUE or FALSE, with the reason given
in `CTC_support_reason`.

## Running the app

The two reference files are not in git. Put them, or links to them, in `app/www/`:

- `CTCeek_reference_v1.2.rds`: the anchor reference, used for the UMAP display
- `CTCeek_singler_reference_v1.2.rds`: the SingleR reference

Both will be deposited on Zenodo (https://doi.org/10.5281/zenodo.25574511). The app reads `data/` of the repository. Then run, from the repository folder:

```
R -e 'shiny::runApp("app", port = 4321, launch.browser = FALSE)'
```

## Building the reference files

Copy `config.example.R` to `config.R` and set the paths. Inputs: the paper's final integration (`INTEGRATED_FILE`,
`ctc_class`: high-confidence and stable co-clustered CTCs form the label CTC; borderline, platelet-rich and
grouped-with-PBMCs profiles are left out), the realigned all-gene count matrix for the CTC counts (`COUNTS_ALL_FILE`,
md5 `COUNTS_ALL_MD5`), pbmcsca (`PBMCSCA_FILE`), the protein-coding PAR genes (`PAR_GENES_FILE`) and the GSE68086
healthy-donor platelets (54 samples, bulk RNA-seq; one Platelet profile per sample; `GSE68086_PLATELET_FILE`, md5 checked).

```
Rscript reference/freeze_gene_lists.R <AUC_plot_genes_validation.csv of the paper's run> data/ctceek_gene_lists_v1.2.tsv
Rscript reference/build_reference_noContam.R <INTEGRATED_FILE> app/www/CTCeek_reference_v1.2.rds
Rscript reference/build_singler_reference.R app/www/CTCeek_reference_v1.2.rds app/www/CTCeek_singler_reference_v1.2.rds
Rscript reference/calibrate_thresholds.R app/www/CTCeek_singler_reference_v1.2_counts.rds app/app.R data/ctceek_gene_lists_v1.2.tsv data/ctceek_thresholds_v1.2.tsv
```

Gene universe of the SingleR reference: symbols with at least one read in the CTCs and in the PBMCs, minus the PAR genes,
restricted to the genes matched in the platelet matrix (`<reference>_genes.tsv` counts each condition).

## Benchmark outputs and Supplementary Figs 12-13

`benchmarks/run_bench_v1.2.sh` writes `bench/`: the app's calls (`benchmarks/ctceek_score_headless.R`, which runs the app's
own code) for the 90 GSE255889 sorted CTCs and the other 46 profiles of the external cohort, Supplementary Fig. 13 and
Supplementary Tables 18 and 19 (`benchmarks/supp_fig_ctceek_lineage.R`), and `bench/MD5SUMS`. The files of `bench/` carry no item number
(`ctceek_lineage.*`, `ctceek_workflow.*`); the paper pipeline names its copies.

Supplementary Fig. 12 (`benchmarks/supp_fig_ctceek_workflow.R <app.R> <SingleR reference> ctceek_workflow assets`)
needs screenshots of the v1.2 app in `assets/`; it stops without them:
- `screen_table_v1.2.png`: the table view ("Cell Metadata with Predictions", first page, with the summary line below it)
  after analysing the upload `bench/queries/external_90.rds` (the 90 GSE255889 profiles), QC filter on;
- `screen_umap_v1.2.png`: the UMAP view ("Reference Cells" and "Query Cells Projected on Reference") for the same upload;
- `screen_qc_v1.2.png` (optional): the QC plots of the same upload.

## R packages

The installed versions on the server where v1.1 was built and tested (v1.2 built on the same versions): R 4.5.1; shiny 1.13.0, shinyjs 2.1.0,
shiny.emptystate 0.1.0, shinycssloaders 1.1.0, DT 0.34.0, Seurat 5.5.0, SeuratObject 5.4.0, ggplot2 4.0.3,
patchwork 1.3.2, dplyr 1.2.1, future 1.80.0, promises 1.5.0, UCell 2.12.0, SingleR 2.10.0, scrapper 1.2.1, scran 1.36.0,
BiocParallel 1.42.2, Matrix 1.7.4; for the reference builder and benchmarks also SummarizedExperiment 1.38.1,
AnnotationDbi 1.70.0, org.Hs.eg.db 3.21.0, EnsDb.Hsapiens.v75 2.99.0, SeuratData 0.2.2.9002 (pbmc3k.SeuratData 3.1.4), png 0.1.9 (Supplementary Fig. 12).

SingleR must not be attached with `library(SingleR)`: it attaches SummarizedExperiment, whose `Assays()` masks
Seurat's. The app and the scripts call `SingleR::SingleR`.

## Benchmarks

Run each script from a working folder, with `config.R` set. The scripts read the app's definitions (constants, labels,
gene lists, thresholds, functions) from `app/app.R` through `benchmarks/ctceek_app_env.R`; they do not copy them.

| Script | Data | Output |
|---|---|---|
| `ctceek_score_headless.R` | any query `.rds`; the app's steps (QC filter, anchor mapping, SingleR, scores, support) | the app's download (`.csv`) |
| `run_bench_v1.2.sh`, `make_external_queries.R` | the external cohort (`EXT_CTC136_FILE`): the 90 sorted CTCs and the other 46 | `bench/` |
| `supp_fig_ctceek_lineage.R` | the app's predictions for the 90 GSE255889 profiles (`bench/CTCeek_Predictions_v1.2_90.csv`) | `<prefix>.pdf/.png` (Supplementary Fig. 13), `<prefix>_populations.csv`, `<prefix>_patients.csv`, `<prefix>_patients_profiles.csv`, `<prefix>_copy_number.csv` |
| `supp_fig_ctceek_workflow.R` | `app/app.R`, the SingleR reference and the v1.2 screenshots in `assets/` | `<prefix>.pdf/.png` (Supplementary Fig. 12) |
| `ctceek_on_candidates.R` | the candidates of the paper's final integration by `ctc_class` (all-gene counts) | `ctceek_on_candidates_summary.txt`, `ctceek_on_candidates_predictions.csv` |
| `ctceek_singler.R` | the 90 and the 46 external profiles (anchor labels from `bench/`), GSE192693 PBMCs (QC-filtered), GSE171555, pbmc3k, atherosclerosis atlas | `singler_comparison_summary.txt`, `singler_comparison_cells.csv`, `singler_parts/` |
| `ctceek_size_test.R` | a query object subsampled to n profiles (timing for the 10,000-profile limit) | `size_test_timings.csv` |
| `ctceek_marker_score.R` | reference groups (`ctc_class`), pbmcsca, the external cohort, GSE192693 PBMCs, pbmc3k | `marker_score_cells.csv`, `marker_score_summary.txt` |
| `ctceek_score_atlas.R` | atherosclerosis atlas | `marker_score_atlas_cells.csv`, `marker_score_atlas_summary.txt` |
| `ctceek_stromal_screen.R` | atherosclerosis atlas, reference groups, pbmcsca, the 90 external CTCs (choice of the stromal flag genes) | `stromal_screen.txt`, `stromal_screen.csv` |

## Citation

Zenodo: https://doi.org/10.5281/zenodo.25574511

Terrazzan et al., manuscript in revision; this line will be updated on publication.

## License

This project is licensed under the GNU GENERAL PUBLIC LICENSE v3 - see the `LICENSE` file for details.
CTCeek v1.1 and v1.2 are modified versions of CTCeek v1 (https://github.com/PietroAnc/CTCeek), changed in December 2026.

## Authors

CTCeek was developed by Pachara Trevisan, Stefano Volinia and Pietro Ancona.
