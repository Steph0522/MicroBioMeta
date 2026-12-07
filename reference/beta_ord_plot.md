# Beta diversity ordination plot

Computes the beta diversity between samples with several distance
metrics (including the compositional CLR/Aitchison distance via ALDEx2)
and plots a PCA, PCoA or NMDS ordination.

## Usage

``` r
beta_ord_plot(
  table,
  metadata,
  distance = "compositional",
  mc_samples = 1,
  ordination = "PCA",
  group_col = NULL,
  palette = "colorb",
  shape_col = NULL,
  legend_title = NULL,
  taxonomy_db = "silva",
  arrows_size = 10,
  top_n = 5,
  title = "auto",
  save_table = FALSE,
  table_filename = "ordination_scores.txt",
  q = 1,
  diversity = "taxonomic",
  tree = NULL,
  traits = NULL,
  tau = NULL,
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

- distance:

  Distance method: one of `"euclidean"`, `"bray"`, `"jaccard"`,
  `"sorensen"`, `"compositional"` (default; CLR/Aitchison via ALDEx2),
  `"aitchison"`, `"robust.aitchison"`, or the Hill-number
  dissimilarities `"U"`, `"C"`, `"V"` or `"S"` of
  [`hilldiv3::hillpair()`](https://alberdilab.github.io/hilldiv3/reference/hillpair.html)
  (with PCoA or NMDS; see `q`). Case-insensitive. Note:
  `ordination = "PCA"` requires `distance = "compositional"`.

- mc_samples:

  Number of ALDEx2 Monte Carlo instances used when
  `distance = "compositional"`. With `1` (default) the clr values of one
  random instance are used: fast, but the result changes between runs
  (use [`set.seed()`](https://rdrr.io/r/base/Random.html)). With more,
  the clr values are averaged across instances, which gives an almost
  identical result in every run; `128` (ALDEx2's default) is suggested
  for final analyses, and takes longer. Ignored for other distances.

- ordination:

  Ordination method: one of `"PCA"` (default), `"PCoA"`, or `"NMDS"`.
  Case-insensitive.

- group_col:

  Character. Name of the column in `metadata` used to color the points;
  if it is numeric, a continuous color scale is used. Optional; `NULL`
  (default) for no groups.

- palette:

  Either a palette **name** or a **vector of fixed colors**; which scale
  it produces depends on whether `group_col` is discrete or continuous.

  - Named, discrete `group_col`: one of `"colorb"` (default; qualitative
    colorblind-friendly palette), `"safe"` (colorblind-friendly CARTO
    "Safe"), `"earth"` (CARTO "Earth", brown to teal; best for two or
    ordered groups), `"grey"`, `"viridis"`, or `"brewer"` (`"Set2"`).

  - Named, continuous `group_col`: `"viridis"` (default;
    `option = "cividis"`) or `"gradient"`

  - Vector of colors, discrete `group_col`: used as-is, one color per
    level (`scale_*_manual`).

  - Vector of colors, continuous `group_col`: used as gradient stops
    (`scale_*_gradientn`).

- shape_col:

  Character. Name of the column in `metadata` used for the point shapes.
  Optional; `NULL` (default) for one shape.

- legend_title:

  Character. Title of the legend. If `NULL` (default), the name of
  `group_col` is used.

- taxonomy_db:

  Character. Database the taxonomy strings come from: `"silva"`
  (default), `"gg2"` (Greengenes2, also `"gg"`), `"unite"` or
  `"Kraken2"` (also `"kraken"`). Case-insensitive. Only used when
  `ordination = "PCA"`.

- arrows_size:

  Numeric. Size/length scaling factor for biplot arrows. Default `10`.

- top_n:

  Integer. Number of taxa that contribute most to the PCA, drawn as
  arrows. Default `5`.

- title:

  Character. Plot title. `"auto"` (default) shows
  `"Ordination - <distance>"`; `NULL` shows no title; any other text is
  used as the title.

- save_table:

  Logical. If `TRUE`, saves the ordination scores and loadings (one
  table) as a tab-delimited file. Default `FALSE`. Nothing is written to
  disk unless `save_table = TRUE`.

- table_filename:

  Character. Name or path of the saved file (used when
  `save_table = TRUE`). Default `"ordination_scores.txt"`.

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

- assay.type:

  Character. Name of the assay with the counts, used when the input is a
  `(Tree)SummarizedExperiment`. Default `"counts"`.

## Value

A ggplot object.

## Details

With `distance = "compositional"` and `mc_samples = 1`, the clr values
come from one random Monte Carlo instance of
[`ALDEx2::aldex.clr()`](https://rdrr.io/pkg/ALDEx2/man/aldex.clr.function.html);
call [`set.seed()`](https://rdrr.io/r/base/Random.html) before the
function to make the result reproducible, or use `mc_samples = 128`.

## Examples

``` r
table_path <- system.file("extdata", "subset_table_bacteria.txt",
    package = "MicroBioMeta")
table <- read.delim(table_path, row.names = 1, check.names = FALSE)

metadata_path <- system.file("extdata", "subset_metadata_bacteria.txt",
    package = "MicroBioMeta")
metadata <- read.delim(metadata_path, check.names = FALSE)

beta_ord_plot(
    table      = table,
    metadata   = metadata,
    distance   = "aitchison",
    ordination = "NMDS",
    group_col  = "Location",
    top_n      = 5
)
#> Run 0 stress 0.1706715 
#> Run 1 stress 0.1940791 
#> Run 2 stress 0.1799908 
#> Run 3 stress 0.2062185 
#> Run 4 stress 0.1729304 
#> Run 5 stress 0.2075341 
#> Run 6 stress 0.2099821 
#> Run 7 stress 0.1793053 
#> Run 8 stress 0.1774599 
#> Run 9 stress 0.1727544 
#> Run 10 stress 0.1887966 
#> Run 11 stress 0.1942527 
#> Run 12 stress 0.197417 
#> Run 13 stress 0.1901713 
#> Run 14 stress 0.1967606 
#> Run 15 stress 0.1863081 
#> Run 16 stress 0.2152531 
#> Run 17 stress 0.1831072 
#> Run 18 stress 0.2032349 
#> Run 19 stress 0.1885143 
#> Run 20 stress 0.1977588 
#> Run 21 stress 0.2029407 
#> Run 22 stress 0.2166477 
#> Run 23 stress 0.1861593 
#> Run 24 stress 0.1908779 
#> Run 25 stress 0.2109228 
#> Run 26 stress 0.1812072 
#> Run 27 stress 0.2000571 
#> Run 28 stress 0.1900508 
#> Run 29 stress 0.1710639 
#> ... Procrustes: rmse 0.05292422  max resid 0.2262934 
#> Run 30 stress 0.1928333 
#> Run 31 stress 0.2055967 
#> Run 32 stress 0.2120175 
#> Run 33 stress 0.2084432 
#> Run 34 stress 0.2080118 
#> Run 35 stress 0.2001974 
#> Run 36 stress 0.1873659 
#> Run 37 stress 0.2072941 
#> Run 38 stress 0.2079181 
#> Run 39 stress 0.1986527 
#> Run 40 stress 0.1943711 
#> Run 41 stress 0.1823526 
#> Run 42 stress 0.1840743 
#> Run 43 stress 0.2010406 
#> Run 44 stress 0.1938863 
#> Run 45 stress 0.1911367 
#> Run 46 stress 0.2004592 
#> Run 47 stress 0.2072447 
#> Run 48 stress 0.2110974 
#> Run 49 stress 0.1807864 
#> Run 50 stress 0.2026898 
#> Run 51 stress 0.1820487 
#> Run 52 stress 0.185421 
#> Run 53 stress 0.1816421 
#> Run 54 stress 0.1906071 
#> Run 55 stress 0.2030296 
#> Run 56 stress 0.1853135 
#> Run 57 stress 0.1976155 
#> Run 58 stress 0.1992828 
#> Run 59 stress 0.178009 
#> Run 60 stress 0.1881504 
#> Run 61 stress 0.1873843 
#> Run 62 stress 0.1825795 
#> Run 63 stress 0.1882756 
#> Run 64 stress 0.18353 
#> Run 65 stress 0.179255 
#> Run 66 stress 0.1716136 
#> Run 67 stress 0.2089586 
#> Run 68 stress 0.1882654 
#> Run 69 stress 0.1835937 
#> Run 70 stress 0.1808594 
#> Run 71 stress 0.1968111 
#> Run 72 stress 0.1961269 
#> Run 73 stress 0.1774076 
#> Run 74 stress 0.1756018 
#> Run 75 stress 0.2054602 
#> Run 76 stress 0.1848757 
#> Run 77 stress 0.1788604 
#> Run 78 stress 0.1828446 
#> Run 79 stress 0.1846573 
#> Run 80 stress 0.2039357 
#> Run 81 stress 0.208545 
#> Run 82 stress 0.1722588 
#> Run 83 stress 0.1787123 
#> Run 84 stress 0.2064672 
#> Run 85 stress 0.1987995 
#> Run 86 stress 0.1820333 
#> Run 87 stress 0.1901749 
#> Run 88 stress 0.1993161 
#> Run 89 stress 0.1903767 
#> Run 90 stress 0.2255967 
#> Run 91 stress 0.1777333 
#> Run 92 stress 0.1985513 
#> Run 93 stress 0.1831076 
#> Run 94 stress 0.181452 
#> Run 95 stress 0.183063 
#> Run 96 stress 0.1901974 
#> Run 97 stress 0.2186101 
#> Run 98 stress 0.1830363 
#> Run 99 stress 0.2155682 
#> Run 100 stress 0.2194792 
#> *** Best solution was not repeated -- monoMDS stopping criteria:
#>     18: no. of iterations >= maxit
#>     82: stress ratio > sratmax
#> Coordinate system already present.
#> ℹ Adding new coordinate system, which will replace the existing one.
```
