# MicroBioMeta, phyloseq and microbiome: a short comparison

## Introduction

This vignette makes the same two figures, a composition bar plot and an
alpha diversity plot, with MicroBioMeta, `phyloseq` and `microbiome`. It
is not a benchmark: it shows how the workflow differs. `phyloseq` and
`microbiome` are built around a `phyloseq` object that the user
assembles and transforms step by step; MicroBioMeta focuses on getting a
finished figure, with its statistics, in one call.

`mia` and `miaViz` work on the same `TreeSummarizedExperiment` as
MicroBioMeta and provide the building blocks (transformations, alpha
indices, ordinations, PERMANOVA, RDA/CCA), which the user combines step
by step. MicroBioMeta adds, in one call, figures with their statistics
that are not available there as a single function: Hill numbers
(taxonomic, phylogenetic and functional) by group with tests,
turnover/nestedness partitions, distance-decay with a Mantel test,
ALDEx2 and ANCOMBC2 figures, random forest importance, correlation
heatmaps with environmental variables, and Venn and Sankey diagrams.

## Installation

``` r

if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install(c("MicroBioMeta", "phyloseq", "microbiome"))
```

## Data

We use the 18S example of the package (microbial eukaryotes, mostly
fungi).

``` r

library(MicroBioMeta)
library(phyloseq)
library(microbiome)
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

MicroBioMeta only needs the taxonomy added to the table:

``` r

table_fung <- merge_feature_taxonomy(table = table_fungi,
    taxonomy = taxonomy_fungi)
```

`phyloseq` and `microbiome` need a `phyloseq` object, with the taxonomy
split into one column per rank:

``` r

ranks <- c("Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species")
tax <- strsplit(sub("^Unassigned$", "", taxonomy_fungi$Taxon), "; ?")
tax <- t(vapply(tax, function(x) {
    x <- sub("^[a-z]__", "", x)
    c(x, rep(NA, 7))[seq_len(7)]
}, character(7)))
dimnames(tax) <- list(taxonomy_fungi$Feature.ID, ranks)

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
    table = table_fung,
    metadata = metadata_fungi,
    level = "phylum",
    top_n = 10,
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

## Alpha diversity

**MicroBioMeta**: Hill numbers of order 0, 1 and 2 by soil type, faceted
by treatment, with a Kruskal-Wallis test in each panel.

``` r

alpha_hill_plot(
    table = table_fung,
    metadata = metadata_fungi,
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

## What MicroBioMeta adds

- **Plain tables in.** It starts from the tables that QIIME 2 or Kraken2
  export; no object has to be built first (a `TreeSummarizedExperiment`
  is also accepted, see the Metabarcoding vignette).
- **One call per figure.** Grouping, averaging, faceting, colours and
  the statistical test are arguments of the same function.
- **Hill numbers.** Alpha and beta diversity as effective numbers,
  taxonomic, phylogenetic or functional, with the same call.
- **Compositional by default.** Beta diversity uses the Aitchison
  distance (CLR) unless another one is chosen.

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
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ## [1] microbiome_1.34.0   ggplot2_4.0.3       phyloseq_1.56.0    
    ## [4] MicroBioMeta_0.99.3 BiocStyle_2.40.0   
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] permute_0.9-10              rlang_1.3.0                
    ##   [3] magrittr_2.0.5              ade4_1.7-24                
    ##   [5] otel_0.2.0                  matrixStats_1.5.0          
    ##   [7] compiler_4.6.1              mgcv_1.9-4                 
    ##   [9] hillR_0.5.2                 systemfonts_1.3.5          
    ##  [11] vctrs_0.7.3                 reshape2_1.4.5             
    ##  [13] stringr_1.6.0               pkgconfig_2.0.3            
    ##  [15] crayon_1.5.3                fastmap_1.2.0              
    ##  [17] backports_1.5.1             XVector_0.52.0             
    ##  [19] labeling_0.4.3              rmarkdown_2.31             
    ##  [21] ragg_1.5.2                  purrr_1.2.2                
    ##  [23] xfun_0.60                   cachem_1.1.0               
    ##  [25] jsonlite_2.0.0              biomformat_1.40.0          
    ##  [27] DelayedArray_0.38.2         broom_1.0.13               
    ##  [29] parallel_4.6.1              cluster_2.1.8.2            
    ##  [31] R6_2.6.1                    bslib_0.11.0               
    ##  [33] stringi_1.8.7               RColorBrewer_1.1-3         
    ##  [35] car_3.1-5                   GenomicRanges_1.64.0       
    ##  [37] jquerylib_0.1.4             Rcpp_1.1.2                 
    ##  [39] Seqinfo_1.2.0               bookdown_0.47              
    ##  [41] SummarizedExperiment_1.42.0 iterators_1.0.14           
    ##  [43] knitr_1.51                  IRanges_2.46.0             
    ##  [45] Matrix_1.7-5                splines_4.6.1              
    ##  [47] igraph_2.3.3                tidyselect_1.2.1           
    ##  [49] rstudioapi_0.19.0           abind_1.4-8                
    ##  [51] yaml_2.3.12                 vegan_2.7-5                
    ##  [53] codetools_0.2-20            lattice_0.22-9             
    ##  [55] tibble_3.3.1                plyr_1.8.9                 
    ##  [57] Biobase_2.72.0              withr_3.0.3                
    ##  [59] S7_0.2.2                    evaluate_1.0.5             
    ##  [61] Rtsne_0.17                  desc_1.4.3                 
    ##  [63] survival_3.8-9              Biostrings_2.80.1          
    ##  [65] pillar_1.11.1               BiocManager_1.30.27        
    ##  [67] ggpubr_1.0.0                MatrixGenerics_1.24.0      
    ##  [69] carData_3.0-6               foreach_1.5.2              
    ##  [71] stats4_4.6.1                generics_0.1.4             
    ##  [73] S4Vectors_0.50.1            scales_1.4.0               
    ##  [75] glue_1.8.1                  tools_4.6.1                
    ##  [77] data.table_1.18.4           ggsignif_0.6.4             
    ##  [79] fs_2.1.0                    grid_4.6.1                 
    ##  [81] tidyr_1.3.2                 ape_5.8-1                  
    ##  [83] patchwork_1.3.2             nlme_3.1-169               
    ##  [85] Formula_1.2-5               cli_3.6.6                  
    ##  [87] textshaping_1.1.0           S4Arrays_1.12.0            
    ##  [89] dplyr_1.2.1                 gtable_0.3.6               
    ##  [91] ggh4x_0.3.1                 rstatix_1.1.0              
    ##  [93] sass_0.4.10                 digest_0.6.39              
    ##  [95] BiocGenerics_0.58.1         SparseArray_1.12.2         
    ##  [97] htmlwidgets_1.6.4           farver_2.1.2               
    ##  [99] htmltools_0.5.9             pkgdown_2.2.1              
    ## [101] multtest_2.68.0             lifecycle_1.0.5            
    ## [103] MASS_7.3-65
