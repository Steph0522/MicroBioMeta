#' MicroBioMeta: microbiome diversity, composition and differential abundance
#'
#' One-call functions to explore, analyse and plot metabarcoding and
#' metagenomic count tables (taxa by samples, taxonomy in the last column)
#' together with sample metadata.
#'
#' @section Data input:
#' [merge_feature_taxonomy()], [collapse_table()], [from_tse()],
#' [from_phyloseq()].
#'
#' @section Composition:
#' [abundance_bar_plot()], [abundance_heatmap_plot()],
#' [abundance_sankey_plot()], [venn_plot()].
#'
#' @section Alpha diversity:
#' [alpha_diversity_plot()], [alpha_hill_plot()], [alpha_hill_corr_plot()],
#' [alpha_decay_plot()].
#'
#' @section Beta diversity:
#' [beta_ord_plot()], [beta_test_table()], [beta_dissimilarity_plot()],
#' [beta_partition_ord_plot()], [beta_turnover_plot()], [beta_decay_plot()],
#' [cca_rda_biplot()], [corr_env_abund_plot()].
#'
#' @section Differential abundance and classification:
#' [aldex_volcano_plot()], [aldex_heatmap_plot()], [ancombc_plot()],
#' [ratios_bubble_plot()], [random_forest_lollipop_plot()].
#'
#' @section Vignettes:
#' \itemize{
#'   \item `vignette("metabarcoding", package = "MicroBioMeta")`
#'   \item `vignette("metagenomic", package = "MicroBioMeta")`
#'   \item `vignette("hill_diversity", package = "MicroBioMeta")`
#'   \item `vignette("tse", package = "MicroBioMeta")`
#'   \item `vignette("comparison", package = "MicroBioMeta")`
#' }
#' Spanish versions: `metabarcoding_es`, `metagenomic_es`,
#' `hill_diversity_es`, `tse_es`, `comparison_es`.
#'
#' @keywords internal
"_PACKAGE"
