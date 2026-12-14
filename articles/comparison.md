# MicroBioMeta and other microbiome packages

## Introduction

This vignette makes the same two figures, a composition bar plot and an
alpha diversity plot, with MicroBioMeta, `phyloseq`, `microbiome` and
`mia`/`miaViz`. It is not a benchmark: it shows how the workflow
differs. `phyloseq` and `microbiome` are built around a `phyloseq`
object that the user assembles and transforms step by step; MicroBioMeta
focuses on getting a finished figure, with its statistics, in one call.

`mia` and `miaViz` work on the same `TreeSummarizedExperiment` as
MicroBioMeta (the same object is used below for both) and provide the
building blocks (transformations, alpha indices, ordinations, PERMANOVA,
RDA/CCA), which the user combines step by step. MicroBioMeta adds, in
one call, figures with their statistics that are not available there as
a single function: Hill numbers (taxonomic, phylogenetic and functional)
by group with tests, turnover/nestedness partitions, distance-decay with
a Mantel test, ALDEx2 and ANCOMBC2 figures, random forest importance,
correlation heatmaps with environmental variables, and Venn and Sankey
diagrams.

## Installation

``` r

if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install(c("MicroBioMeta", "phyloseq", "microbiome", "mia",
    "miaViz"))
```

## Data

We use the 18S example of the package (microbial eukaryotes, mostly
fungi).

``` r

library(MicroBioMeta)
library(phyloseq)
library(microbiome)
library(mia)
library(miaViz)
library(ggplot2)

table_fungi <- read.delim(
    system.file("extdata", "table_fungi.txt", package = "MicroBioMeta"),
    row.names = 1, check.names = FALSE
)
taxonomy_fungi <- read.delim(
    system.file("extdata", "taxonomy_fungi.txt", package = "MicroBioMeta"),
    check.names = FALSE
)
metadata_fungi <- read.delim(
    system.file("extdata", "metadata_fungi.txt", package = "MicroBioMeta"),
    check.names = FALSE
)
metadata_fungi <- metadata_fungi[metadata_fungi$SAMPLEID %in%
    colnames(table_fungi), ]
table_fungi <- table_fungi[, metadata_fungi$SAMPLEID]
```

MicroBioMeta, `mia` and `miaViz` work on a `TreeSummarizedExperiment`,
and `phyloseq` and `microbiome` on a `phyloseq` object. Both are built
from the same tables. First, the taxonomy is split into one column per
rank:

``` r

ranks <- c("Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species")
tax <- strsplit(sub("^Unassigned$", "", taxonomy_fungi$Taxon), "; ?")
tax <- t(vapply(tax, function(x) {
    x <- sub("^[a-z]__", "", x)
    c(x, rep(NA, 7))[seq_len(7)]
}, character(7)))
dimnames(tax) <- list(taxonomy_fungi$Feature.ID, ranks)
```

The `TreeSummarizedExperiment`, used for MicroBioMeta, `mia` and
`miaViz`, keeps the counts in an assay, the ranks and the original
taxonomy string in `rowData` and the metadata in `colData`:

``` r

tse_fung <- TreeSummarizedExperiment(
    assays = list(counts = as.matrix(table_fungi)),
    rowData = S4Vectors::DataFrame(
        tax[rownames(table_fungi), ],
        taxonomy = taxonomy_fungi$Taxon[
            match(rownames(table_fungi), taxonomy_fungi$Feature.ID)
        ]
    ),
    colData = S4Vectors::DataFrame(metadata_fungi,
        row.names = metadata_fungi$SAMPLEID)
)
```

The `phyloseq` object, used for `phyloseq` and `microbiome`:

``` r

ps <- phyloseq(
    otu_table(as.matrix(table_fungi), taxa_are_rows = TRUE),
    tax_table(tax),
    sample_data(data.frame(metadata_fungi, row.names = metadata_fungi$SAMPLEID))
)
```

## Composition bar plot

**MicroBioMeta**: relative abundance per phylum, averaged by soil type
and faceted by treatment.

``` r

abundance_bar_plot(
    table = tse_fung,
    level = "phylum",
    top_n = 10,
    palette = "safe",
    x_col = "Type_of_soil",
    facet_by = "Treatment",
    add_remained = TRUE,
    label = "Phylum",
    x_label_angle = 45
)
```

![](comparison_files/figure-html/bar-mbm-1.png)

**phyloseq**: agglomerate, transform and plot each sample; grouping and
averaging need extra steps.

``` r

ps_phylum <- tax_glom(ps, "Phylum")
ps_phylum <- transform_sample_counts(ps_phylum, function(x) 100 * x / sum(x))
plot_bar(ps_phylum, fill = "Phylum") +
    facet_wrap(~Type_of_soil, scales = "free_x") +
    theme(axis.text.x = element_blank())
```

![](comparison_files/figure-html/bar-ps-1.png)

**microbiome**: aggregate the rare phyla and average by group.

``` r

ps_rel <- aggregate_rare(ps, level = "Phylum", detection = 1 / 100,
    prevalence = 10 / 100)
ps_rel <- microbiome::transform(ps_rel, "compositional")
plot_composition(ps_rel, average_by = "Type_of_soil")
```

![](comparison_files/figure-html/bar-microbiome-1.png)

**mia/miaViz**: agglomerate to phylum, transform to relative abundance,
keep the most abundant phyla and plot each sample, faceted by soil type.

``` r

tse_phylum <- agglomerateByRank(tse_fung, rank = "Phylum")
tse_phylum <- transformAssay(tse_phylum, method = "relabundance")
top_phyla <- getTop(tse_phylum, top = 10, assay.type = "relabundance")
plotAbundance(tse_phylum[top_phyla, ], assay.type = "relabundance",
    col.var = "Type_of_soil", facet.cols = TRUE, scales = "free_x",
    ncol = 3)
```

![](comparison_files/figure-html/bar-mia-1.png)

MicroBioMeta also takes the plain tables: the feature table with its
taxonomy and the metadata as a data frame. The bar plot above, from
tables:

``` r

table_fung <- merge_feature_taxonomy(table = table_fungi,
    taxonomy = taxonomy_fungi)
abundance_bar_plot(
    table = table_fung,
    metadata = metadata_fungi,
    level = "phylum",
    top_n = 10,
    palette = "safe",
    x_col = "Type_of_soil",
    facet_by = "Treatment",
    add_remained = TRUE,
    label = "Phylum",
    x_label_angle = 45
)
```

### `collapse_table()` and `agglomerateByRank()`

Both functions sum the counts of the features that share a taxon at the
chosen rank. They differ in what they do, by default, with the features
that are not assigned at that rank (for example, an ASV identified only
to family):
[`mia::agglomerateByRank()`](https://microbiome.github.io/mia/reference/agglomerate-methods.html)
removes them, while
[`collapse_table()`](https://steph0522.github.io/MicroBioMeta/reference/collapse_table.md)
keeps them, grouped at their deepest assigned rank, so no reads are
lost. In this dataset most features have no genus assigned, and at genus
level the defaults give:

``` r

genus_mbm <- collapse_table(table = tse_fung, level = "genus")
genus_mia <- agglomerateByRank(tse_fung, rank = "Genus")
data.frame(
    rows = c(nrow(genus_mbm), nrow(genus_mia)),
    reads_kept_percent = round(100 * c(sum(assay(genus_mbm)),
        sum(assay(genus_mia))) / sum(assay(tse_fung)), 1),
    row.names = c("collapse_table()", "agglomerateByRank()")
)
```

    ##                     rows reads_kept_percent
    ## collapse_table()     102              100.0
    ## agglomerateByRank()   52               77.7

`agglomerateByRank(empty.rm = FALSE)` keeps those features as well and
gives the same grouping as
[`collapse_table()`](https://steph0522.github.io/MicroBioMeta/reference/collapse_table.md).
[`collapse_table()`](https://steph0522.github.io/MicroBioMeta/reference/collapse_table.md)
also works on plain tables, without building a TSE. Users working in
`mia` can agglomerate with
[`agglomerateByRank()`](https://microbiome.github.io/mia/reference/agglomerate-methods.html)
and pass the result to any MicroBioMeta function.

## Alpha diversity

**MicroBioMeta**: Hill numbers of order 0, 1 and 2 by soil type, faceted
by treatment, with a Kruskal-Wallis test in each panel.

``` r

alpha_hill_plot(
    table = tse_fung,
    x_col = "Type_of_soil",
    fill_col = "Type_of_soil",
    facet_by = "Treatment",
    show_legend = FALSE,
    stat = "kruskal.test"
)
```

![](comparison_files/figure-html/alpha-mbm-1.png)

**phyloseq**: classic indices per group; tests are done apart.

``` r

plot_richness(ps, x = "Type_of_soil", measures = c("Observed", "Shannon")) +
    geom_boxplot()
```

![](comparison_files/figure-html/alpha-ps-1.png)

**microbiome**: a table of indices that you join to the metadata and
plot yourself.

``` r

div <- microbiome::alpha(ps, index = c("observed", "diversity_shannon"))
div$Type_of_soil <- meta(ps)$Type_of_soil
ggplot(div, aes(Type_of_soil, diversity_shannon)) +
    geom_boxplot()
```

![](comparison_files/figure-html/alpha-microbiome-1.png)

``` r

kruskal.test(diversity_shannon ~ Type_of_soil, data = div)
```

    ## 
    ##  Kruskal-Wallis rank sum test
    ## 
    ## data:  diversity_shannon by Type_of_soil
    ## Kruskal-Wallis chi-squared = 20.321, df = 2, p-value = 3.866e-05

**mia/miaViz**: add the indices to `colData`, plot them and run the test
apart.

``` r

tse_fung <- addAlpha(tse_fung, index = c("observed", "shannon_diversity"))
plotBoxplot(tse_fung, col.var = "shannon_diversity", x = "Type_of_soil")
```

![](comparison_files/figure-html/alpha-mia-1.png)

``` r

kruskal.test(shannon_diversity ~ Type_of_soil,
    data = as.data.frame(colData(tse_fung)))
```

    ## 
    ##  Kruskal-Wallis rank sum test
    ## 
    ## data:  shannon_diversity by Type_of_soil
    ## Kruskal-Wallis chi-squared = 20.321, df = 2, p-value = 3.866e-05

## Customizing the figures

Most MicroBioMeta functions return a `ggplot2` object (a `patchwork`
object when there are several panels), so titles, labels and the theme
can be changed with the usual `ggplot2` functions. The exceptions are
the heatmaps, which return a grid object, and the Sankey diagram, which
is an HTML widget.

``` r

p <- abundance_bar_plot(
    table = tse_fung,
    level = "phylum",
    top_n = 10,
    palette = "safe",
    x_col = "Type_of_soil",
    label = "Phylum"
)
p +
    labs(title = "Fungal phyla by soil type", x = NULL) +
    theme(legend.position = "bottom", text = element_text(size = 14))
```

![](comparison_files/figure-html/theme-example-1.png)

## What MicroBioMeta adds

- **One call per figure.** Grouping, averaging, faceting, colours and
  the statistical test are arguments of the same function.
- **Hill numbers.** Alpha and beta diversity as effective numbers,
  taxonomic, phylogenetic or functional, with the same call.
- **Compositional by default.** Beta diversity uses the Aitchison
  distance (CLR) unless another one is chosen.
- **Ready-to-publish figures.** Each figure comes with its statistical
  test, labelled axes and legends and a consistent theme, so it needs
  few or no extra steps before going into a manuscript. With `phyloseq`,
  `microbiome` and `miaViz` the test, the averaging and the styling are
  added with further code, as the examples above show.
- **Colorblind-friendly colors.** Group colors use the Okabe-Ito palette
  by default, and `palette = "safe"` (CARTO Safe) or `"viridis"` are
  also available; the bar plots in this vignette use `palette = "safe"`.
  Colors can also be set by hand with `group_colors` or `taxa_colors`.
- **ggplot2 output.** The figures can be edited with
  [`theme()`](https://ggplot2.tidyverse.org/reference/theme.html),
  [`labs()`](https://ggplot2.tidyverse.org/reference/labs.html) and the
  other `ggplot2` functions (see *Customizing the figures*).
- **TSE or plain tables.** The same functions take a
  `TreeSummarizedExperiment` or the tables that QIIME 2 or Kraken2
  export, with the metadata as a data frame.

The packages can also be used together:
[`from_phyloseq()`](https://steph0522.github.io/MicroBioMeta/reference/from_phyloseq.md)
turns a `phyloseq` object into MicroBioMeta tables, so data already in
`phyloseq` go straight into any MicroBioMeta function.

## Session information

``` r

sessionInfo()
```

    ## R version 4.6.1 (2026-06-24 ucrt)
    ## Platform: x86_64-w64-mingw32/x64
    ## Running under: Windows 11 x64 (build 26300)
    ## 
    ## Matrix products: default
    ##   LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] LC_COLLATE=Spanish_Mexico.utf8  LC_CTYPE=Spanish_Mexico.utf8   
    ## [3] LC_MONETARY=Spanish_Mexico.utf8 LC_NUMERIC=C                   
    ## [5] LC_TIME=Spanish_Mexico.utf8    
    ## 
    ## time zone: America/Mexico_City
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats4    stats     graphics  grDevices utils     datasets  methods  
    ## [8] base     
    ## 
    ## other attached packages:
    ##  [1] miaViz_1.20.0                   ggraph_2.2.2                   
    ##  [3] mia_1.20.0                      TreeSummarizedExperiment_2.20.0
    ##  [5] Biostrings_2.80.2               XVector_0.52.0                 
    ##  [7] SingleCellExperiment_1.34.0     MultiAssayExperiment_1.38.0    
    ##  [9] SummarizedExperiment_1.42.0     Biobase_2.72.0                 
    ## [11] GenomicRanges_1.64.0            Seqinfo_1.2.0                  
    ## [13] IRanges_2.46.0                  S4Vectors_0.50.1               
    ## [15] BiocGenerics_0.58.1             generics_0.1.4                 
    ## [17] MatrixGenerics_1.24.0           matrixStats_1.5.0              
    ## [19] microbiome_1.34.0               ggplot2_4.0.5                  
    ## [21] phyloseq_1.56.0                 MicroBioMeta_0.99.4            
    ## [23] BiocStyle_2.40.0               
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] splines_4.6.1               ggplotify_0.1.4            
    ##   [3] tibble_3.3.1                polyclip_1.10-7            
    ##   [5] DirichletMultinomial_1.54.1 lifecycle_1.0.5            
    ##   [7] rstatix_1.1.0               lattice_0.22-9             
    ##   [9] MASS_7.3-65                 backports_1.5.1            
    ##  [11] SnowballC_0.7.1             hillR_0.7.0                
    ##  [13] magrittr_2.0.5              sass_0.5.0                 
    ##  [15] rmarkdown_2.32              jquerylib_0.1.4            
    ##  [17] yaml_2.3.12                 otel_0.3.0                 
    ##  [19] DBI_1.4.0                   RColorBrewer_1.1-3         
    ##  [21] ade4_1.7-24                 abind_1.4-8                
    ##  [23] Rtsne_0.17                  purrr_1.2.2                
    ##  [25] yulab.utils_0.2.7           tweenr_2.0.3               
    ##  [27] gdtools_0.6.0               ggrepel_0.9.8              
    ##  [29] irlba_2.4.1                 tokenizers_0.3.0           
    ##  [31] tidytree_0.5.0              vegan_2.7-5                
    ##  [33] pkgdown_2.2.1               permute_0.10-1             
    ##  [35] DelayedMatrixStats_1.34.0   codetools_0.2-20           
    ##  [37] DelayedArray_0.38.2         scuttle_1.22.0             
    ##  [39] ggforce_0.6.0               tidyselect_1.2.1           
    ##  [41] aplot_0.3.2                 farver_2.1.2               
    ##  [43] ScaledMatrix_1.20.0         viridis_0.6.5              
    ##  [45] jsonlite_2.0.0              BiocNeighbors_2.6.0        
    ##  [47] multtest_2.68.0             Formula_1.2-6              
    ##  [49] decontam_1.32.0             tidygraph_1.3.1            
    ##  [51] survival_3.8-9              scater_1.40.2              
    ##  [53] iterators_1.0.14            systemfonts_1.3.5          
    ##  [55] foreach_1.5.2               tools_4.6.1                
    ##  [57] ggnewscale_0.5.2            treeio_1.36.1              
    ##  [59] ragg_1.5.2                  Rcpp_1.1.2                 
    ##  [61] glue_1.8.1                  gridExtra_2.3.1            
    ##  [63] SparseArray_1.12.2          xfun_0.60                  
    ##  [65] mgcv_1.9-4                  dplyr_1.2.1                
    ##  [67] withr_3.0.3                 BiocManager_1.30.27        
    ##  [69] fastmap_1.2.0               ggh4x_0.3.1                
    ##  [71] bluster_1.22.0              digest_0.6.39              
    ##  [73] rsvd_2.0.0                  R6_2.6.1                   
    ##  [75] gridGraphics_0.5-1          textshaping_1.1.0          
    ##  [77] ecodive_2.3.1               tidyr_1.3.2                
    ##  [79] fontLiberation_0.1.0        data.table_1.18.6.1        
    ##  [81] DECIPHER_3.8.1              graphlayouts_1.3.0         
    ##  [83] htmlwidgets_1.6.4           S4Arrays_1.12.0            
    ##  [85] pkgconfig_2.0.3             gtable_0.3.6               
    ##  [87] S7_1.0.1                    janeaustenr_1.0.0          
    ##  [89] htmltools_0.5.9             carData_3.0-6              
    ##  [91] fontBitstreamVera_0.1.1     bookdown_0.48              
    ##  [93] biomformat_1.40.0           scales_1.4.0               
    ##  [95] ggfun_0.2.3                 knitr_1.52                 
    ##  [97] rstudioapi_0.19.0           reshape2_1.4.5             
    ##  [99] nlme_3.1-169                cachem_1.1.0               
    ## [101] stringr_1.6.0               parallel_4.6.1             
    ## [103] vipor_0.4.7                 desc_1.4.3                 
    ## [105] pillar_1.11.1               grid_4.6.1                 
    ## [107] vctrs_0.7.3                 ggpubr_1.0.0               
    ## [109] car_3.1-5                   BiocSingular_1.28.1        
    ## [111] beachmat_2.28.0             cluster_2.1.8.2            
    ## [113] beeswarm_0.4.0              evaluate_1.0.5             
    ## [115] cli_3.6.6                   compiler_4.6.1             
    ## [117] rlang_1.3.0                 crayon_1.5.3               
    ## [119] tidytext_0.4.3              ggsignif_0.6.4             
    ## [121] labeling_0.4.3              plyr_1.8.9                 
    ## [123] fs_2.1.0                    ggbeeswarm_0.7.3           
    ## [125] ggiraph_0.9.9               stringi_1.8.9              
    ## [127] viridisLite_0.4.3           BiocParallel_1.46.0        
    ## [129] lazyeval_0.2.3              fontquiver_0.2.1           
    ## [131] Matrix_1.7-5                patchwork_1.3.2            
    ## [133] sparseMatrixStats_1.24.0    igraph_2.3.4               
    ## [135] broom_1.0.13                memoise_2.0.1              
    ## [137] bslib_0.12.0                ggtree_4.2.1               
    ## [139] ape_5.8-1
