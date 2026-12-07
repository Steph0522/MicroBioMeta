# Alpha diversity indices plot

Computes the Chao1, Shannon and Simpson indices of each sample (or
Faith's phylogenetic diversity or Rao's quadratic entropy, see
`diversity`) and plots them as box plots or bar plots, one panel per
index, optionally faceted by one or two metadata variables and with
statistical comparisons between groups.

## Usage

``` r
alpha_diversity_plot(
  table,
  metadata,
  type = "boxplot",
  stat = NULL,
  p_adjust_method = "holm",
  x_col,
  fill_col,
  facet_by = NULL,
  facet_by2 = NULL,
  facet_orientation = "horizontal",
  palette = "colorb",
  group_colors = NULL,
  n_cols = NULL,
  n_rows = NULL,
  strip_color = "grey",
  show_legend = TRUE,
  title = NULL,
  legend_title = NULL,
  legend_position = "bottom",
  x_axis_title = NULL,
  y_axis_title = NULL,
  free_y = FALSE,
  rarefy_depth = NULL,
  panel_label_case = "upper",
  panel_labels = NULL,
  panel_label_bold = TRUE,
  x_label_angle = 0,
  strip_text_bold = FALSE,
  aspect_ratio = NULL,
  save_table = FALSE,
  table_filename = "diversity.txt",
  diversity = "taxonomic",
  tree = NULL,
  traits = NULL,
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

- type:

  Type of plot: `"boxplot"` (default) or `"barplot"`. Case-insensitive.

- stat:

  Character or `NULL`. Statistical test to compare the groups within
  each panel. `"wilcox.test"` or `"t.test"` compare every pair of
  groups, each with its own bracket and p-value
  ([`ggpubr::stat_pwc()`](https://rpkgs.datanovia.com/ggpubr/reference/geom_pwc.html));
  `"kruskal.test"` or `"anova"` give one global p-value per panel.
  Default `NULL` (no test shown).

- p_adjust_method:

  Character. Multiple-testing correction for the pairwise tests
  (`stat = "wilcox.test"` or `"t.test"`), applied within each panel, any
  method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). Default
  `"holm"`; `"none"` uses the raw p-values.

- x_col:

  Character. Name of the column in `metadata` for the x-axis.

- fill_col:

  Character. Name of the column in `metadata` for the fill color.

- facet_by:

  Character. Name of the column in `metadata` to facet the plot by.
  Optional; `NULL` (default) for no facets.

- facet_by2:

  Character. Name of a second column in `metadata` to facet by.
  Optional; `NULL` (default) for none.

- facet_orientation:

  Character. `"horizontal"` (default) puts the `facet_by` facets in
  columns; `"vertical"` in rows. Case-insensitive.

- palette:

  Character. Palette name: `"colorb"` (default, colorblind-friendly
  Okabe-Ito), `"safe"` (colorblind-friendly CARTO "Safe"), `"earth"`
  (CARTO "Earth", brown to teal; best for two or ordered groups),
  `"grey"`, `"viridis"` or `"brewer"`. Case-insensitive.

- group_colors:

  Optional character vector of colors, one per group, named after the
  groups or in their order. Overrides `palette`.

- n_cols:

  Integer. Number of columns of the facet grid. If `NULL` (default), set
  automatically.

- n_rows:

  Integer. Number of rows of the facet grid. If `NULL` (default), set
  automatically.

- strip_color:

  Character. Background color of the facet strips (used when `facet_by`
  is set). Default `"grey"`.

- show_legend:

  Logical. If `TRUE` (default), the legend is shown.

- title:

  Character. Plot title. `NULL` (default) shows no title.

- legend_title:

  Character. Title of the legend. If `NULL` (default), the legend has no
  title.

- legend_position:

  Character. Position of the legend: `"bottom"` (default), `"top"`,
  `"right"` or `"left"`.

- x_axis_title:

  Character. Title of the x-axis. Default `NULL` (no title).

- y_axis_title:

  Character. Title of the y-axis. Default `NULL`: `"Diversity measure"`,
  `"Branch length"` (Faith PD) or `"Mean functional distance"` (Rao Q).

- free_y:

  Logical. Each index always has its own y-axis scale (Chao1, Shannon
  and Simpson have very different ranges). If `FALSE` (default), that
  scale is shared by all the panels of the same index, so the groups can
  be compared across facets. If `TRUE`, every panel gets its own scale.

- rarefy_depth:

  Integer. If given, the samples are rarefied to this depth
  ([`vegan::rrarefy()`](https://vegandevs.github.io/vegan/reference/rarefy.html))
  before computing the indices. Default `NULL` (no rarefaction).

- panel_label_case:

  Character. Case of the panel tags (added to every panel): `"upper"`
  (default; A, B, C) or `"lower"` (a, b, c). Ignored if `panel_labels`
  is given.

- panel_labels:

  Optional character vector of custom panel tags, one per panel, used
  as-is (e.g. `c("(a)", "(b)", "(c)")`). Overrides `panel_label_case`.

- panel_label_bold:

  Logical. If `TRUE` (default), panel tags are bold. Set to `FALSE` for
  journals that require plain (non-bold) panel tags.

- x_label_angle:

  Numeric. Rotation (degrees) of the x-axis labels. Default `0`
  (horizontal); use `45` or `90` if they overlap.

- strip_text_bold:

  Logical. If `TRUE`, the facet strip labels are bold. Default `FALSE`.

- aspect_ratio:

  Numeric. Aspect ratio (height/width) of each panel. Default `NULL`
  (automatic).

- save_table:

  Logical. If `TRUE`, saves the diversity table as a tab-delimited file.
  Default `FALSE`. Nothing is written to disk unless
  `save_table = TRUE`.

- table_filename:

  Character. Name or path of the saved file (used when
  `save_table = TRUE`). Default `"diversity.txt"`.

- diversity:

  Character. `"taxonomic"` (default; Chao1, Shannon and Simpson),
  `"phylogenetic"` (Faith's PD, the summed branch length up to the root;
  needs `tree`) or `"functional"` (Rao's Q, the mean Gower distance
  between two random reads; needs `traits`). Case-insensitive.

- tree:

  A rooted `phylo` tree whose tip labels are the taxa of `table`. Used
  when `diversity = "phylogenetic"`.

- traits:

  A data frame with taxa in rows and traits in columns. Used when
  `diversity = "functional"`.

- assay.type:

  Character. Name of the assay with the counts, used when the input is a
  `(Tree)SummarizedExperiment`. Default `"counts"`.

## Value

A ggplot object.

## Examples

``` r
table_path <- system.file("extdata", "subset_table_bacteria.txt",
    package = "MicroBioMeta")
table <- read.delim(table_path, row.names = 1, check.names = FALSE)

metadata_path <- system.file("extdata", "subset_metadata_bacteria.txt",
    package = "MicroBioMeta")
metadata <- read.delim(metadata_path, check.names = FALSE)

# Panel tags (A/B/C) are always added (see panel_label_case and
# panel_labels to customize their case/format); stat additionally
# overlays p-value annotations on each panel
alpha_diversity_plot(
  table            = table,
  metadata         = metadata,
  type             = "barplot",
  x_col            = "Location",
  fill_col         = "Location",
  facet_by         = "Treatment",
  free_y           = TRUE,
  legend_position  = "top",
  stat             = "t.test",
  panel_label_case = "upper"
)
```
