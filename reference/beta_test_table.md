# PERMANOVA or betadisper results table

Runs a PERMANOVA (vegan::adonis2()) or a test of homogeneity of
dispersions (vegan::betadisper()) on the distances between samples and
returns the results as a data frame or, with `output = "plot"`, as a
table figure.

## Usage

``` r
beta_test_table(
  table,
  metadata,
  formula_str,
  distance = "euclidean",
  test = c("permanova", "betadisper"),
  permutations = 999,
  mc_samples = 1,
  strata_var = NULL,
  digits = 3,
  save_table = FALSE,
  table_filename = "beta_test_results.txt",
  q = 1,
  diversity = "taxonomic",
  tree = NULL,
  traits = NULL,
  tau = NULL,
  output = c("table", "plot"),
  assay.type = "counts"
)
```

## Arguments

- table:

  A data frame with taxa in rows and samples in columns, or a
  `(Tree)SummarizedExperiment` (see
  [`from_tse`](https://steph0522.github.io/MicroBioMeta/reference/from_tse.md)).
  The last column must be named `taxonomy`, containing full taxonomic
  strings.

- metadata:

  A data frame containing sample metadata. Its first column must hold
  the sample IDs (the column names of `table`).

- formula_str:

  Character. Right-hand side of the model formula, with columns of
  `metadata` (e.g. `"Type_of_soil*Treatment"`).

- distance:

  Character. Distance metric: `"compositional"` (CLR with ALDEx2),
  `"aitchison"`, `"robust.aitchison"` or any other method of
  [`vegan::vegdist()`](https://vegandevs.github.io/vegan/reference/vegdist.html)
  (e.g. `"bray"`, `"jaccard"`), or the Hill-number dissimilarities
  `"U"`, `"C"`, `"V"` or `"S"` of
  [`hilldiv3::hillpair()`](https://alberdilab.github.io/hilldiv3/reference/hillpair.html)
  (see `q`). Default `"euclidean"`. Case-insensitive. Ignored when
  `table` is already a distance.

- test:

  Statistical test to run: one of `"permanova"` (default) or
  `"betadisper"`. Case-insensitive.

- permutations:

  Integer. Number of permutations for the test. Default `999`.

- mc_samples:

  Number of ALDEx2 Monte Carlo instances used when
  `distance = "compositional"`. With `1` (default) the clr values of one
  random instance are used: fast, but the result changes between runs
  (use [`set.seed()`](https://rdrr.io/r/base/Random.html)). With more,
  the clr values are averaged across instances, which gives an almost
  identical result in every run; `128` (ALDEx2's default) is suggested
  for final analyses, and takes longer. Ignored for other distances.

- strata_var:

  Character. Name of a column in `metadata` within which the
  permutations are restricted (strata). Optional; `NULL` (default) for
  none.

- digits:

  Integer. Decimal places of the numeric columns (except the p-value).
  Default `3`.

- save_table:

  Logical. If `TRUE`, saves the results table as a tab-delimited file.
  Default `FALSE`. Nothing is written to disk unless
  `save_table = TRUE`.

- table_filename:

  Character. Name or path of the saved file (used when
  `save_table = TRUE`). Default `"beta_test_results.txt"`.

- q:

  Numeric. Order of the Hill-number dissimilarities `"U"`, `"C"`, `"V"`
  and `"S"`: 0 (presence/absence), 1 (default) or 2 (dominant taxa).
  Ignored by the other distances.

- diversity:

  Character. What the Hill-number dissimilarities use: `"taxonomic"`
  (default), `"phylogenetic"` (needs `tree`) or `"functional"` (needs
  `traits`). Case-insensitive.

- tree:

  A rooted `phylo` tree whose tip labels are the taxa of `table`. Used
  when `diversity = "phylogenetic"`.

- traits:

  A data frame with taxa in rows and traits in columns. Used when
  `diversity = "functional"`.

- tau:

  Numeric. Threshold of functional distinctiveness: taxa at this
  distance or more count as different functional groups. `NULL`
  (default) uses the mean distance between two reads of the pooled
  samples (Chao et al. 2019). Used when `diversity = "functional"`.

- output:

  Character. What to return: `"table"` (default), a data frame with the
  results, or `"plot"`, the same results drawn as a table figure ready
  to publish. Case-insensitive.

- assay.type:

  Character. Name of the assay with the counts, used when the input is a
  `(Tree)SummarizedExperiment`. Default `"counts"`.

## Value

With `output = "table"`, a data frame with one row per term (`Term`,
degrees of freedom, sums of squares, `R2`, `F`, p-value), numbers
rounded to `digits`. With `output = "plot"`, a ggplot object
([`ggpubr::ggtexttable()`](https://rpkgs.datanovia.com/ggpubr/reference/ggtexttable.html))
with the same table; significant p-values are in bold.

## Details

The first column of `metadata` must hold the sample IDs; metadata rows
are matched to the samples by ID, so their order doesn't matter. A
precomputed distance is used as-is (`distance` is ignored). The p-values
come from permutations; call
[`set.seed()`](https://rdrr.io/r/base/Random.html) before the function
to make the result reproducible.

## Examples

``` r
table_path <- system.file("extdata", "subset_table_bacteria.txt",
    package = "MicroBioMeta")
table <- read.delim(table_path, row.names = 1, check.names = FALSE)

metadata_path <- system.file("extdata", "subset_metadata_bacteria.txt",
    package = "MicroBioMeta")
metadata <- read.delim(metadata_path, check.names = FALSE)

# Example using a data frame: the results as a data frame...
beta_test_table(
    table = table,
    metadata = metadata,
    formula_str = "Location*Treatment",
    distance = "bray",
    test = "permanova",
    permutations = 999,
    strata_var = "Plot"
)
#>                 Term Df SumOfSqs    R2     F Pr(>F)
#> 1           Location  1    1.051 0.074 3.564  0.001
#> 2          Treatment  2    0.618 0.043 1.048  0.346
#> 3 Location:Treatment  2    0.787 0.055 1.334  0.055
#> 4           Residual 40   11.794 0.828    NA     NA
#> 5              Total 45   14.249 1.000    NA     NA

# ...or as a table figure
beta_test_table(
    table = table,
    metadata = metadata,
    formula_str = "Location*Treatment",
    distance = "bray",
    test = "permanova",
    permutations = 999,
    strata_var = "Plot",
    output = "plot"
)


# Example using a distance matrix
dist_matrix <- vegan::vegdist(
    t(table[, setdiff(colnames(table), "taxonomy")]),
    method = "bray"
)
beta_test_table(
    table       = dist_matrix,
    metadata    = metadata,
    formula_str = "Location",
    test        = "betadisper"
)
#>        Term Df Sum Sq Mean Sq      F N.Perm Pr(>F)
#> 1  Location  1  0.042   0.042 14.819    999  0.002
#> 2 Residuals 44  0.126   0.003     NA     NA     NA

# Compositional PERMANOVA (CLR via ALDEx2, then Euclidean)
beta_test_table(
    table = table,
    metadata = metadata,
    formula_str = "Location",
    distance = "compositional",
    test = "permanova",
    permutations = 999
)
#> no conditions provided: forcing denom = 'all'
#> no conditions provided: forcing conds = 'NA'
#> conditions vector supplied
#> operating in serial mode
#> computing center with all features
#>       Term Df  SumOfSqs    R2     F Pr(>F)
#> 1 Location  1  25856.31 0.028 1.263  0.001
#> 2 Residual 44 900980.51 0.972    NA     NA
#> 3    Total 45 926836.82 1.000    NA     NA
```
