# MicroBioMeta: microbiome diversity, composition and differential abundance

One-call functions to explore, analyse and plot metabarcoding and
metagenomic count tables (taxa by samples, taxonomy in the last column)
together with sample metadata.

## Data input

[`merge_feature_taxonomy()`](https://steph0522.github.io/MicroBioMeta/reference/merge_feature_taxonomy.md),
[`collapse_table()`](https://steph0522.github.io/MicroBioMeta/reference/collapse_table.md),
[`from_tse()`](https://steph0522.github.io/MicroBioMeta/reference/from_tse.md),
[`from_phyloseq()`](https://steph0522.github.io/MicroBioMeta/reference/from_phyloseq.md).

## Composition

[`abundance_bar_plot()`](https://steph0522.github.io/MicroBioMeta/reference/abundance_bar_plot.md),
[`abundance_heatmap_plot()`](https://steph0522.github.io/MicroBioMeta/reference/abundance_heatmap_plot.md),
[`abundance_sankey_plot()`](https://steph0522.github.io/MicroBioMeta/reference/abundance_sankey_plot.md),
[`venn_plot()`](https://steph0522.github.io/MicroBioMeta/reference/venn_plot.md).

## Alpha diversity

[`alpha_diversity_plot()`](https://steph0522.github.io/MicroBioMeta/reference/alpha_diversity_plot.md),
[`alpha_hill_plot()`](https://steph0522.github.io/MicroBioMeta/reference/alpha_hill_plot.md),
[`alpha_hill_corr_plot()`](https://steph0522.github.io/MicroBioMeta/reference/alpha_hill_corr_plot.md),
[`alpha_decay_plot()`](https://steph0522.github.io/MicroBioMeta/reference/alpha_decay_plot.md).

## Beta diversity

[`beta_ord_plot()`](https://steph0522.github.io/MicroBioMeta/reference/beta_ord_plot.md),
[`beta_test_table()`](https://steph0522.github.io/MicroBioMeta/reference/beta_test_table.md),
[`beta_dissimilarity_plot()`](https://steph0522.github.io/MicroBioMeta/reference/beta_dissimilarity_plot.md),
[`beta_partition_ord_plot()`](https://steph0522.github.io/MicroBioMeta/reference/beta_partition_ord_plot.md),
[`beta_turnover_plot()`](https://steph0522.github.io/MicroBioMeta/reference/beta_turnover_plot.md),
[`beta_decay_plot()`](https://steph0522.github.io/MicroBioMeta/reference/beta_decay_plot.md),
[`cca_rda_biplot()`](https://steph0522.github.io/MicroBioMeta/reference/cca_rda_biplot.md),
[`corr_env_abund_plot()`](https://steph0522.github.io/MicroBioMeta/reference/corr_env_abund_plot.md).

## Differential abundance and classification

[`aldex_volcano_plot()`](https://steph0522.github.io/MicroBioMeta/reference/aldex_volcano_plot.md),
[`aldex_heatmap_plot()`](https://steph0522.github.io/MicroBioMeta/reference/aldex_heatmap_plot.md),
[`ancombc_plot()`](https://steph0522.github.io/MicroBioMeta/reference/ancombc_plot.md),
[`ratios_bubble_plot()`](https://steph0522.github.io/MicroBioMeta/reference/ratios_bubble_plot.md),
[`random_forest_lollipop_plot()`](https://steph0522.github.io/MicroBioMeta/reference/random_forest_lollipop_plot.md).

## Vignettes

- [`vignette("metabarcoding", package = "MicroBioMeta")`](https://steph0522.github.io/MicroBioMeta/articles/metabarcoding.md)

- [`vignette("metagenomic", package = "MicroBioMeta")`](https://steph0522.github.io/MicroBioMeta/articles/metagenomic.md)

- [`vignette("hill_diversity", package = "MicroBioMeta")`](https://steph0522.github.io/MicroBioMeta/articles/hill_diversity.md)

- [`vignette("tse", package = "MicroBioMeta")`](https://steph0522.github.io/MicroBioMeta/articles/tse.md)

- [`vignette("comparison", package = "MicroBioMeta")`](https://steph0522.github.io/MicroBioMeta/articles/comparison.md)

Spanish versions: `metabarcoding_es`, `metagenomic_es`,
`hill_diversity_es`, `tse_es`, `comparison_es`.

## See also

Useful links:

- <https://github.com/Steph0522/MicroBioMeta>

- <https://steph0522.github.io/MicroBioMeta/>

- Report bugs at <https://github.com/Steph0522/MicroBioMeta/issues>

## Author

**Maintainer**: Stephanie Hereira Pacheco <shereirap@gmail.com>
([ORCID](https://orcid.org/0000-0003-1433-8187))

Authors:

- Stephanie Hereira Pacheco <shereirap@gmail.com>
  ([ORCID](https://orcid.org/0000-0003-1433-8187))

- Nina Montoya Ciriaco <aninck298@hotmail.com>
  ([ORCID](https://orcid.org/0009-0000-3555-0692))

- Karla Zarco González <estephania_zarcogg@cinvestav.mx>
  ([ORCID](https://orcid.org/0009-0003-3407-9036))

Other contributors:

- Jordan Bisanz (qiime2R::parse_taxonomy(), adapted in the taxonomy
  parser (MIT License)) \[copyright holder\]
