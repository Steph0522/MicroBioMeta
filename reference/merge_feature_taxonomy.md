# Merge feature table and taxonomy

This function joins a feature table (counts per sample) with the
corresponding taxonomy data.

## Usage

``` r
merge_feature_taxonomy(
  table,
  taxonomy,
  save_table = FALSE,
  table_filename = "merged_feature_taxonomy.txt",
  assay.type = "counts"
)
```

## Arguments

- table:

  A data frame with features in rows and samples in columns, or a
  `(Tree)SummarizedExperiment` (see
  [`from_tse`](https://steph0522.github.io/MicroBioMeta/reference/from_tse.md)).
  Row names must hold the feature IDs (OTUs, ASVs, species...). If the
  table has no row names (e.g. read without `row.names = 1`), its first
  column is used as feature IDs.

- taxonomy:

  A data frame or matrix with the taxonomy. Row names (or, if absent,
  the first column) must hold the feature IDs of `table`. Features are
  matched by ID, so both inputs can be in any order.

- save_table:

  Logical. If `TRUE`, saves the merged table as a tab-delimited file.
  Default `FALSE`. Nothing is written to disk unless
  `save_table = TRUE`.

- table_filename:

  Character. Name or path of the saved file (used when
  `save_table = TRUE`). Default `"merged_feature_taxonomy.txt"`.

- assay.type:

  Character. Name of the assay with the counts, used when the input is a
  `(Tree)SummarizedExperiment`. Default `"counts"`.

## Value

A data frame with the counts of `table` and the taxonomy columns. A
single taxonomy column is renamed to `taxonomy`. If `table` is a
`(Tree)SummarizedExperiment`, an object of the same class instead, with
the taxonomy as its `rowData`.

## Examples

``` r
table_path <- system.file("extdata", "subset_table_bacteria.txt",
    package = "MicroBioMeta")
full_table <- read.delim(table_path, row.names = 1, check.names = FALSE)

feature_table <- full_table[, setdiff(colnames(full_table), "taxonomy")]
taxonomy_df <- full_table[, "taxonomy", drop = FALSE]

merged <- merge_feature_taxonomy(
    table    = feature_table,
    taxonomy = taxonomy_df
)
```
