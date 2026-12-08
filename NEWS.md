# MicroBioMeta 0.99.4

Changes made during the Bioconductor review.

* Package accepted in Bioconductor (December 2026).

NEW FEATURES

* Every exported function accepts a `TreeSummarizedExperiment` (or
  `SummarizedExperiment`) as input, with `assay.type` to choose the assay;
  plain tables plus metadata are still accepted.
* `collapse_table()` and `merge_feature_taxonomy()` return a
  `TreeSummarizedExperiment` when given one.
* `beta_test_table()` returns the PERMANOVA/betadisper results as a table
  by default (`output = "table"`); `output = "plot"` gives the image.

SIGNIFICANT USER-VISIBLE CHANGES

* Packages used by a single function (ANCOMBC, randomForest,
  ggvenn, ggVennDiagram, circlize, geosphere) moved from Imports to Suggests.
* Documentation of `save_table` states that nothing is written to disk
  unless `save_table = TRUE`.
* `?collapse_table` explains how it differs from `mia::agglomerateByRank()`.

DOCUMENTATION

* Vignettes use `BiocStyle::html_document`, install with `BiocManager` only,
  open with an Introduction (purpose and input data) and build a
  `TreeSummarizedExperiment` near the top.
* The comparison vignette, renamed *MicroBioMeta and other microbiome
  packages*, now includes `mia`/`miaViz` (bar plot and alpha diversity) next
  to `phyloseq` and `microbiome`, explains `collapse_table()` versus
  `mia::agglomerateByRank()`, uses colorblind-friendly palettes and shows how
  to edit a figure with `ggplot2::theme()`.
* Package-level help page (`?MicroBioMeta`); `\donttest` removed from
  examples.
* Provenance of the taxonomy parser (adapted from `qiime2R`) and of the
  example traits and tree is documented.

INTERNAL

* Helpers in `R/zzz.R` split into topic files (`utils_*.R`).
* Fewer `suppressWarnings()`/`suppressMessages()` calls.
* Code, tests and vignettes wrapped to 80 characters where possible.
* New tests check that each function gives the same result from a
  `TreeSummarizedExperiment` as from the equivalent tables.

# MicroBioMeta 0.99.0

NEW FEATURES

* Initial submission to Bioconductor.
* Functions for metabarcoding (16S/18S/ITS) and shotgun metagenomic
  (Kraken2/Bracken) tables with a taxonomy column, plus a metadata table:
  - Data preparation: `merge_feature_taxonomy()`, `collapse_table()`,
    `from_phyloseq()` and `from_tse()`.
  - Composition: `abundance_bar_plot()`, `abundance_heatmap_plot()` and
    `abundance_sankey_plot()`.
  - Alpha diversity: `alpha_hill_corr_plot()`, `alpha_hill_plot()`,
    `alpha_diversity_plot()`, `alpha_decay_plot()` and `venn_plot()`.
  - Beta diversity: `beta_ord_plot()`, `beta_test_table()`,
    `beta_partition_ord_plot()`, `beta_dissimilarity_plot()`,
    `beta_turnover_plot()` and `beta_decay_plot()`.
  - Differential abundance and important taxa: `aldex_volcano_plot()`,
    `aldex_heatmap_plot()`, `ancombc_plot()`, `random_forest_lollipop_plot()`
    and `ratios_bubble_plot()`.
  - Environmental variables: `corr_env_abund_plot()` and `cca_rda_biplot()`.
* Bacterial phylum names are shown with their validly published names
  (e.g. Proteobacteria -> Pseudomonadota, Firmicutes -> Bacillota) in every
  function that uses taxonomy, with a message listing the changes.
* Example 16S, 18S and Kraken2 datasets in `inst/extdata`, and vignettes in
  English and Spanish.
