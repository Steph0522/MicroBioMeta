# Changelog

## MicroBioMeta 0.99.4

Changes made during the Bioconductor review.

- Package accepted in Bioconductor (December 2026).

NEW FEATURES

- Every exported function accepts a `TreeSummarizedExperiment` (or
  `SummarizedExperiment`) as input, with `assay.type` to choose the
  assay; plain tables plus metadata are still accepted.
- [`collapse_table()`](https://steph0522.github.io/MicroBioMeta/reference/collapse_table.md)
  and
  [`merge_feature_taxonomy()`](https://steph0522.github.io/MicroBioMeta/reference/merge_feature_taxonomy.md)
  return a `TreeSummarizedExperiment` when given one.
- [`beta_test_table()`](https://steph0522.github.io/MicroBioMeta/reference/beta_test_table.md)
  returns the PERMANOVA/betadisper results as a table by default
  (`output = "table"`); `output = "plot"` gives the image.

SIGNIFICANT USER-VISIBLE CHANGES

- Packages used by a single function (ANCOMBC, randomForest, ggvenn,
  ggVennDiagram, circlize, geosphere) moved from Imports to Suggests.
- Documentation of `save_table` states that nothing is written to disk
  unless `save_table = TRUE`.
- [`?collapse_table`](https://steph0522.github.io/MicroBioMeta/reference/collapse_table.md)
  explains how it differs from
  [`mia::agglomerateByRank()`](https://microbiome.github.io/mia/reference/agglomerate-methods.html).

DOCUMENTATION

- Vignettes use
  [`BiocStyle::html_document`](https://rdrr.io/pkg/BiocStyle/man/html_document.html),
  install with `BiocManager` only, open with an Introduction (purpose
  and input data) and build a `TreeSummarizedExperiment` near the top.
- The comparison vignette, renamed *MicroBioMeta and other microbiome
  packages*, now includes `mia`/`miaViz` (bar plot and alpha diversity)
  next to `phyloseq` and `microbiome`, explains
  [`collapse_table()`](https://steph0522.github.io/MicroBioMeta/reference/collapse_table.md)
  versus
  [`mia::agglomerateByRank()`](https://microbiome.github.io/mia/reference/agglomerate-methods.html),
  uses colorblind-friendly palettes and shows how to edit a figure with
  [`ggplot2::theme()`](https://ggplot2.tidyverse.org/reference/theme.html).
- Package-level help page
  ([`?MicroBioMeta`](https://steph0522.github.io/MicroBioMeta/reference/MicroBioMeta-package.md));
  `\donttest` removed from examples.
- Provenance of the taxonomy parser (adapted from `qiime2R`) and of the
  example traits and tree is documented.

INTERNAL

- Helpers in `R/zzz.R` split into topic files (`utils_*.R`).
- Fewer
  [`suppressWarnings()`](https://rdrr.io/r/base/warning.html)/[`suppressMessages()`](https://rdrr.io/r/base/message.html)
  calls.
- Code, tests and vignettes wrapped to 80 characters where possible.
- New tests check that each function gives the same result from a
  `TreeSummarizedExperiment` as from the equivalent tables.

## MicroBioMeta 0.99.0

NEW FEATURES

- Initial submission to Bioconductor.
- Functions for metabarcoding (16S/18S/ITS) and shotgun metagenomic
  (Kraken2/Bracken) tables with a taxonomy column, plus a metadata
  table:
  - Data preparation:
    [`merge_feature_taxonomy()`](https://steph0522.github.io/MicroBioMeta/reference/merge_feature_taxonomy.md),
    [`collapse_table()`](https://steph0522.github.io/MicroBioMeta/reference/collapse_table.md),
    [`from_phyloseq()`](https://steph0522.github.io/MicroBioMeta/reference/from_phyloseq.md)
    and
    [`from_tse()`](https://steph0522.github.io/MicroBioMeta/reference/from_tse.md).
  - Composition:
    [`abundance_bar_plot()`](https://steph0522.github.io/MicroBioMeta/reference/abundance_bar_plot.md),
    [`abundance_heatmap_plot()`](https://steph0522.github.io/MicroBioMeta/reference/abundance_heatmap_plot.md)
    and
    [`abundance_sankey_plot()`](https://steph0522.github.io/MicroBioMeta/reference/abundance_sankey_plot.md).
  - Alpha diversity:
    [`alpha_hill_corr_plot()`](https://steph0522.github.io/MicroBioMeta/reference/alpha_hill_corr_plot.md),
    [`alpha_hill_plot()`](https://steph0522.github.io/MicroBioMeta/reference/alpha_hill_plot.md),
    [`alpha_diversity_plot()`](https://steph0522.github.io/MicroBioMeta/reference/alpha_diversity_plot.md),
    [`alpha_decay_plot()`](https://steph0522.github.io/MicroBioMeta/reference/alpha_decay_plot.md)
    and
    [`venn_plot()`](https://steph0522.github.io/MicroBioMeta/reference/venn_plot.md).
  - Beta diversity:
    [`beta_ord_plot()`](https://steph0522.github.io/MicroBioMeta/reference/beta_ord_plot.md),
    [`beta_test_table()`](https://steph0522.github.io/MicroBioMeta/reference/beta_test_table.md),
    [`beta_partition_ord_plot()`](https://steph0522.github.io/MicroBioMeta/reference/beta_partition_ord_plot.md),
    [`beta_dissimilarity_plot()`](https://steph0522.github.io/MicroBioMeta/reference/beta_dissimilarity_plot.md),
    [`beta_turnover_plot()`](https://steph0522.github.io/MicroBioMeta/reference/beta_turnover_plot.md)
    and
    [`beta_decay_plot()`](https://steph0522.github.io/MicroBioMeta/reference/beta_decay_plot.md).
  - Differential abundance and important taxa:
    [`aldex_volcano_plot()`](https://steph0522.github.io/MicroBioMeta/reference/aldex_volcano_plot.md),
    [`aldex_heatmap_plot()`](https://steph0522.github.io/MicroBioMeta/reference/aldex_heatmap_plot.md),
    [`ancombc_plot()`](https://steph0522.github.io/MicroBioMeta/reference/ancombc_plot.md),
    [`random_forest_lollipop_plot()`](https://steph0522.github.io/MicroBioMeta/reference/random_forest_lollipop_plot.md)
    and
    [`ratios_bubble_plot()`](https://steph0522.github.io/MicroBioMeta/reference/ratios_bubble_plot.md).
  - Environmental variables:
    [`corr_env_abund_plot()`](https://steph0522.github.io/MicroBioMeta/reference/corr_env_abund_plot.md)
    and
    [`cca_rda_biplot()`](https://steph0522.github.io/MicroBioMeta/reference/cca_rda_biplot.md).
- Bacterial phylum names are shown with their validly published names
  (e.g. Proteobacteria -\> Pseudomonadota, Firmicutes -\> Bacillota) in
  every function that uses taxonomy, with a message listing the changes.
- Example 16S, 18S and Kraken2 datasets in `inst/extdata`, and vignettes
  in English and Spanish.
