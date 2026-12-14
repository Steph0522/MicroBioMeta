# Metagenomic

## Introduction

🍄 This vignette shows how to use `MicroBioMeta` on **shotgun
metagenomic** data, as an alternative to the amplicon (metabarcoding)
workflow covered in the [Metabarcoding
vignette](https://steph0522.github.io/MicroBioMeta/articles/metabarcoding.md):
composition, alpha and beta diversity, differential abundance and
environmental drivers of fungal communities in forest soils. The
functions and most of their parameters are the same in both workflows,
so they aren’t re-explained here; only what is specific to metagenomic
data is. The installation instructions are in the [Metabarcoding
vignette](https://steph0522.github.io/MicroBioMeta/articles/metabarcoding.md).

**Input data.** A species-level abundance table from Kraken2/Bracken,
merged into BIOM format with `kraken-biom` (one column per sample, with
the taxonomy string of each species), and the sample metadata with soil
variables and coordinates. Both go into a `TreeSummarizedExperiment`
used by all the examples.

For this example, reads were taxonomically classified with
[`Kraken2`](https://ccb.jhu.edu/software/kraken2/) ([Wood et al.
2019](#ref-wood2019kraken2)) and abundance-corrected at the species
level with [`Bracken`](https://ccb.jhu.edu/software/bracken/) ([Lu et
al. 2017](#ref-lu2017bracken)).

The data comes from forest soils along the Iztaccíhuatl-Popocatépetl
(PNIP) and La Malinche (PNML) transects, Central Mexico:

[Hereira-Pacheco, S. E. et al. (2025). Metagenomic analysis of fungal
assemblages at a regional scale in high-altitude temperate forest soils:
alternative methods to determine diversity, composition and
environmental drivers. *PeerJ*, 13,
e18323.](https://peerj.com/articles/18323/)

Raw data, metadata and the original analysis scripts:
[github.com/Steph0522/Fungal_Metagenomes_PNIP_PNML](https://github.com/Steph0522/Fungal_Metagenomes_PNIP_PNML)

## Installation

Install `MicroBioMeta` from Bioconductor with:

``` r

if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("MicroBioMeta")
```

## Loading data

First, let’s load `MicroBioMeta`, plus `dplyr`, `tidyr` and `ggplot2`
(used for data wrangling and saving figures):

``` r

library("MicroBioMeta")
library(dplyr)
library(tidyr)
library(ggplot2)
```

    ## Warning: package 'ggplot2' was built under R version 4.6.2

Each sample was processed separately, so the `bracken_species` reports
were merged into a single BIOM table with
[`kraken-biom`](https://github.com/smdabdoub/kraken-biom), which names
each sample after its report file
(`kraken_pluspfp_<id_metagenome>_report_bracken_species`), and then
exported to text with the taxonomy as the last column:

``` bash
kraken-biom kraken_pluspfp_*_report_bracken_species --fmt json \
    -o table_kraken.biom
biom convert -i table_kraken.biom -o table_kraken.txt \
    --to-tsv --header-key taxonomy
```

That text table is shipped with the package:

``` r

table_kraken <- read.delim(
    system.file("extdata", "table_kraken.txt", package = "MicroBioMeta"),
    row.names = 1, check.names = FALSE
)

table_kraken[1:3, c(1:2, ncol(table_kraken))]
```

    ##        kraken_pluspfp_100_report_bracken_species
    ## 101028                                      1302
    ## 36050                                        161
    ## 56646                                        108
    ##        kraken_pluspfp_105_report_bracken_species
    ## 101028                                      1066
    ## 36050                                        345
    ## 56646                                        203
    ##                                                                                                                  taxonomy
    ## 101028 k__Eukaryota; p__Ascomycota; c__Sordariomycetes; o__Hypocreales; f__Nectriaceae; g__Fusarium; s__pseudograminearum
    ## 36050               k__Eukaryota; p__Ascomycota; c__Sordariomycetes; o__Hypocreales; f__Nectriaceae; g__Fusarium; s__poae
    ## 56646          k__Eukaryota; p__Ascomycota; c__Sordariomycetes; o__Hypocreales; f__Nectriaceae; g__Fusarium; s__venenatum

Taxonomy is already in the table, so there is no need to use the
[`merge_feature_taxonomy()`](https://steph0522.github.io/MicroBioMeta/reference/merge_feature_taxonomy.md)
function.

⚠️ Taxonomy strings from Kraken2 use a `k__`/`p__`/`c__`/… prefix like
SILVA, but ranks are separated by `"; "` (semicolon **and space**)
instead of `";"`. `MicroBioMeta` already accounts for this wherever a
`taxonomy_db` argument exists, just pass `taxonomy_db = "Kraken2"`.

Now, let’s load the metadata:

``` r

metadata_meta <- read.delim(
    system.file("extdata", "metadata_metagenomic.txt",
        package = "MicroBioMeta"),
    check.names = FALSE
)

head(metadata_meta[, 1:10])
```

    ##   SAMPLEID id_sequence id_metagenome Poligono Sitio Transecto id_new id_fisicoq
    ## 1   P1S1T1         111           140        1     1         1     30         30
    ## 2   P1S1T2         112           152        1     1         2     13       <NA>
    ## 3   P1S1T3         113           164        1     1         3     21         21
    ## 4   P1S2T1         121           176        1     2         1     11         11
    ## 5   P1S2T2         122           188        1     2         2     33      13,33
    ## 6   P1S2T3         123           121        1     2         3     12         12
    ##   Sites         Names
    ## 1     1 Tetlanohcan 1
    ## 2     1 Tetlanohcan 1
    ## 3     1 Tetlanohcan 1
    ## 4     2 Tetlanohcan 2
    ## 5     2 Tetlanohcan 2
    ## 6     2 Tetlanohcan 2

Kraken column names encode a `id_metagenome` number (e.g.
`kraken_pluspfp_100_report_bracken_species`) rather than the sample’s
actual ID, so we recover it with a regular expression and use
`metadata_meta$id_metagenome` to rename each column to its `SampleID`:

``` r

sample_cols <- setdiff(colnames(table_kraken), "taxonomy")

id_metagenome <- as.integer(gsub("kraken_pluspfp_|_report_bracken_species", "",
    sample_cols))

colnames(table_kraken)[match(sample_cols, colnames(table_kraken))] <-
    metadata_meta$SAMPLEID[match(id_metagenome, metadata_meta$id_metagenome)]
```

Let’s rename and format the metadata:

``` r

metadata_meta$Polygon <- factor(paste0("Pol", metadata_meta$Poligono),
    levels = paste0("Pol", 1:6))
metadata_meta$Site <- as.character(metadata_meta$Sitio)
```

``` r

table_meta <- table_kraken[, c(metadata_meta$SAMPLEID, "taxonomy")]
```

Coordinates were taken and loaded:

``` r

coord_meta <- read.csv(
    system.file("extdata", "coord_metagenomic.csv", package = "MicroBioMeta")
) %>%
    # drop the CSV's own overall site index (1-12); we want `Sitio` (1-2)
    dplyr::select(-Site) %>%
    dplyr::rename(Polygon_num = pol, Site = Sitio) %>%
    dplyr::select(Polygon_num, Site, Transecto, Latitude, Longitude)

metadata_meta <- metadata_meta %>%
    dplyr::mutate(Polygon_num = as.integer(gsub("Pol", "", Polygon)),
        Site = as.integer(Site)) %>%
    dplyr::left_join(coord_meta, by = c("Polygon_num", "Site", "Transecto")) %>%
    dplyr::mutate(Site = as.character(Site))
```

### Building a TreeSummarizedExperiment

As in the metabarcoding vignette, the examples use a
`TreeSummarizedExperiment` (TSE), with the counts in an assay, the
taxonomy in `rowData` and the metadata in `colData`:

``` r

library(TreeSummarizedExperiment)
```

    ## Warning: package 'generics' was built under R version 4.6.2

``` r

tse_meta <- TreeSummarizedExperiment(
    assays = list(
        counts = as.matrix(table_meta[, metadata_meta$SAMPLEID])
    ),
    rowData = data.frame(
        taxonomy = table_meta$taxonomy, row.names = rownames(table_meta)
    ),
    colData = data.frame(metadata_meta,
        row.names = metadata_meta$SAMPLEID, check.names = FALSE
    )
)
tse_meta
```

    ## class: TreeSummarizedExperiment 
    ## dim: 87 36 
    ## metadata(0):
    ## assays(1): counts
    ## rownames(87): 101028 36050 ... 208348 27350
    ## rowData names(1): taxonomy
    ## colnames(36): P1S1T1 P1S1T2 ... P6S2T2 P6S2T3
    ## colData names(34): SAMPLEID id_sequence ... Latitude Longitude
    ## reducedDimNames(0):
    ## mainExpName: NULL
    ## altExpNames(0):
    ## rowLinks: NULL
    ## rowTree: NULL
    ## colLinks: NULL
    ## colTree: NULL

With the plain tables, give `table = table_meta` and
`metadata = metadata_meta` instead (the result is the same).
[`from_tse()`](https://steph0522.github.io/MicroBioMeta/reference/from_tse.md)
and
[`from_phyloseq()`](https://steph0522.github.io/MicroBioMeta/reference/from_phyloseq.md)
turn a TSE or a `phyloseq` object into these two tables.

## Composition exploration

### Abundance barplot

Same function as in the metabarcoding vignette; the only difference is
`taxonomy_db = "Kraken2"`, which tells the taxonomy-parsing logic to
expect Kraken2/Bracken-style strings.

``` r

abundance_bar_plot(
    table = tse_meta,
    taxonomy_db = "Kraken2",
    level = "genus",
    top_n = 20,
    x_col = "Polygon",
    x_axis_title = "Polygons",
    add_remained = TRUE,
    label = "Genus",
    save_table = FALSE
)
```

![](metagenomic_files/figure-html/bar-1.png)

### Abundance heatmap

Kraken2/Bracken taxa aren’t ASVs, so `feature_prefix = "Taxon"` is used
here instead of the default `"ASV"` row-label prefix. `condition2` adds
a second annotation bar, here the sampling site within each polygon.

``` r

abundance_heatmap_plot(
    table = tse_meta,
    top_n = 20,
    show_column_names = FALSE,
    condition1 = "Polygon",
    condition2 = "Site",
    feature_prefix = "Taxon"
)
```

![](metagenomic_files/figure-html/heat-1.png)

## Alpha diversity

As in the metabarcoding vignette,
`alpha_hill_corr_plot(table = tse_meta)` can be used first to check
whether the Hill numbers depend on sequencing depth.

### Alpha diversity visualization

`fill_col` is the same as `x_col` here, so the legend would just repeat
the x-axis tick labels - `show_legend = FALSE` drops it.

``` r

alpha_hill_plot(
    table = tse_meta,
    x_col = "Polygon",
    fill_col = "Polygon",
    facet_by = "Site",
    facet_orientation = "horizontal",
    legend_title = "",
    stat = "kruskal.test",
    show_legend = FALSE,
    save_table = FALSE
)
```

![](metagenomic_files/figure-html/alpha-1.png)

Richness (*q*=0) is nearly saturated and flat across polygons here —
this species-level Bracken table has only 87 fungal species, 83 of them
present in all 36 samples, so there is little room left to vary at *q*=0
— while *q*=1 and *q*=2 (which weight by relative abundance) do pick up
differences between polygons.

### Alpha diversity along a continuous gradient

``` r

alpha_decay_plot(
    table = tse_meta,
    cont_var = "pH",
    x_axis_title = "Soil pH"
)
```

![](metagenomic_files/figure-html/alpha-gradient-1.png)

Diversity at *q*=1 and *q*=2 increases significantly with soil pH; *q*=0
doesn’t, for the same ceiling-effect reason as above.

## Beta diversity

### Ordination of community composition

Here we use **Bray-Curtis** dissimilarity, which takes into account the
abundance of each taxon, with an **NMDS** ordination. NMDS starts from
random configurations, so we use
[`set.seed()`](https://rdrr.io/r/base/Random.html) to get the same plot
every time:

``` r

set.seed(123)
beta_ord_plot(
    table = tse_meta,
    distance = "bray",
    ordination = "NMDS",
    group_col = "Polygon"
)
```

    ## Run 0 stress 0.109415 
    ## Run 1 stress 0.1100308 
    ## Run 2 stress 0.1436787 
    ## Run 3 stress 0.109415 
    ## ... New best solution
    ## ... Procrustes: rmse 4.898679e-05  max resid 0.0002427814 
    ## ... Similar to previous best
    ## Run 4 stress 0.1282595 
    ## Run 5 stress 0.109415 
    ## ... Procrustes: rmse 5.347491e-05  max resid 0.0002695176 
    ## ... Similar to previous best
    ## Run 6 stress 0.1100308 
    ## Run 7 stress 0.1360412 
    ## Run 8 stress 0.1426357 
    ## Run 9 stress 0.1100309 
    ## Run 10 stress 0.1360412 
    ## Run 11 stress 0.1095935 
    ## ... Procrustes: rmse 0.01783814  max resid 0.09869714 
    ## Run 12 stress 0.1095934 
    ## ... Procrustes: rmse 0.01783822  max resid 0.09870617 
    ## Run 13 stress 0.1282595 
    ## Run 14 stress 0.109415 
    ## ... Procrustes: rmse 2.319858e-05  max resid 0.0001086243 
    ## ... Similar to previous best
    ## Run 15 stress 0.1360412 
    ## Run 16 stress 0.109415 
    ## ... New best solution
    ## ... Procrustes: rmse 1.046168e-05  max resid 5.28883e-05 
    ## ... Similar to previous best
    ## Run 17 stress 0.109415 
    ## ... Procrustes: rmse 2.890036e-05  max resid 0.0001565367 
    ## ... Similar to previous best
    ## Run 18 stress 0.109415 
    ## ... Procrustes: rmse 1.762475e-05  max resid 8.27359e-05 
    ## ... Similar to previous best
    ## Run 19 stress 0.1095934 
    ## ... Procrustes: rmse 0.01783515  max resid 0.09870479 
    ## Run 20 stress 0.1100308 
    ## *** Best solution repeated 3 times

![](metagenomic_files/figure-html/ord-1.png)

### Statistical tests for beta diversity

`distance = "bray"` matches the one used for the ordination above, so
the ordination (via the `vegan` package ([Oksanen et al.
2024](#ref-oksanen2024vegan))) and the PERMANOVA significance test
([Anderson 2001](#ref-anderson2001permanova)) are evaluating the same
notion of dissimilarity.

The result is a table figure (a ggplot), so it can be combined with
other plots
(e.g. [`cowplot::plot_grid()`](https://wilkelab.org/cowplot/reference/plot_grid.html))
or saved with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html).
Use `save_table = TRUE` to also get the results as a text file.

``` r

beta_test_table(
    table = tse_meta,
    formula_str = "Polygon*Site",
    distance = "bray",
    test = "permanova",
    permutations = 999,
    output = "plot"
)
```

![](metagenomic_files/figure-html/permanova-1.png)

### Distance-decay of community similarity

[`beta_decay_plot()`](https://steph0522.github.io/MicroBioMeta/reference/beta_decay_plot.md)
tests whether communities that are geographically closer are also more
similar in composition, via a Mantel test ([Mantel
1967](#ref-mantel1967test)):

``` r

beta_decay_plot(
    table    = tse_meta,
    lat_col  = "Latitude",
    lon_col  = "Longitude",
    distance = "bray"
)
```

![](metagenomic_files/figure-html/decay-1.png)

Communities that are geographically closer are significantly more
similar in composition (Mantel *r* ≈ 0.21, *p* ≈ 0.001; the exact
p-value jitters slightly between runs since the Mantel test is
permutation-based), a real distance-decay signal across these forest
soils. The relationship is weak, though: distance explains only about 4
% of the variation in similarity (R² ≈ 0.04). `bray` is used to be
consistent with the ordination above.

## Differential abundance analysis

For the heatmap (ALDEx2 ([Fernandes et al.
2014](#ref-fernandes2014aldex2))) and ANCOM-BC2 ([Lin and Peddada
2024](#ref-lin2024ancombc2)) versions we need a 2-group subset of the
6-level `Polygon`, in this part we will compare Polygon 2 and 5:

``` r

tse_meta_compar <- tse_meta[, tse_meta$Polygon %in% c("Pol2", "Pol5")]
```

``` r

aldex_heatmap_plot(
    table = tse_meta_compar,
    group_col = "Polygon"
)
```

![](metagenomic_files/figure-html/diff-2-1.png)

``` r

ancombc_plot(
    table = tse_meta_compar,
    group_col = "Polygon",
    level = "Genus",
    min_prevalence = 0.05,
    p_adjust_method = "BH"
)
```

![](metagenomic_files/figure-html/diff-3-1.png)

### Identifying important taxa

[`random_forest_lollipop_plot()`](https://steph0522.github.io/MicroBioMeta/reference/random_forest_lollipop_plot.md)
uses a Random Forest model ([Breiman
2001](#ref-breiman2001randomforest)) to find the taxa that best predict
the polygon:

``` r

random_forest_lollipop_plot(
    table = tse_meta,
    top_n = 10,
    variable_to_predict = "Polygon"
)
```

![](metagenomic_files/figure-html/rf-1-1.png)

``` r

ratios_bubble_plot(
    table = tse_meta_compar,
    group_col = "Polygon",
    top_n = 20,
    condition_A = "Pol2",
    condition_B = "Pol5"
)
```

![](metagenomic_files/figure-html/rf-2-1.png)

## Environmental analyses

The metadata already carries the soil physicochemical variables measured
for these samples, so, as in the metabarcoding vignette, the variables
are chosen by name with `env_vars` (no separate environmental table is
needed):

``` r

env_vars_meta <- metadata_meta %>%
    dplyr::select(pH:ARENA, -type, -type2) %>%
    colnames()
```

### Correlation between environmental variables and taxonomic abundance

``` r

corr_env_abund_plot(
    table = tse_meta,
    env_vars = env_vars_meta,
    taxonomy_db = "Kraken2",
    level = "phylum",
    save_table = FALSE
)
```

![](metagenomic_files/figure-html/corr-env-1.png)

### Constrained ordination (CCA)

``` r

cca_rda_biplot(
    table = tse_meta,
    env_vars = c("pH", "MO", "N", "P", "K"),
    analysis = "CCA",
    show_all_env_vectors = TRUE,
    group_col = "Polygon",
    scale_arrows = 3
)
```

![](metagenomic_files/figure-html/cca-1.png)

## References

Anderson, Marti J. 2001. “A New Method for Non-Parametric Multivariate
Analysis of Variance.” *Austral Ecology* 26 (1): 32–46.
<https://doi.org/10.1111/j.1442-9993.2001.01070.pp.x>.

Breiman, Leo. 2001. “Random Forests.” *Machine Learning* 45 (1): 5–32.
<https://doi.org/10.1023/A:1010933404324>.

Fernandes, Andrew D., Jennifer N. S. Reid, Jean M. Macklaim, Thomas A.
McMurrough, David R. Edgell, and Gregory B. Gloor. 2014. “Unifying the
Analysis of High-Throughput Sequencing Datasets: Characterizing RNA-Seq,
16S rRNA Gene Sequencing and Selective Growth Experiments by
Compositional Data Analysis.” *Microbiome* 2: 15.
<https://doi.org/10.1186/2049-2618-2-15>.

Lin, Huang, and Shyamal Das Peddada. 2024. “Multigroup Analysis of
Compositions of Microbiomes with Covariate Adjustments and Repeated
Measures.” *Nature Methods* 21 (1): 83–91.
<https://doi.org/10.1038/s41592-023-02092-7>.

Lu, Jennifer, Florian P. Breitwieser, Peter Thielen, and Steven L.
Salzberg. 2017. “Bracken: Estimating Species Abundance in Metagenomics
Data.” *PeerJ Computer Science* 3: e104.
<https://doi.org/10.7717/peerj-cs.104>.

Mantel, Nathan. 1967. “The Detection of Disease Clustering and a
Generalized Regression Approach.” *Cancer Research* 27 (2): 209–20.

Oksanen, Jari, Gavin L. Simpson, F. Guillaume Blanchet, et al. 2024.
*Vegan: Community Ecology Package*.
<https://CRAN.R-project.org/package=vegan>.

Wood, Derrick E., Jennifer Lu, and Ben Langmead. 2019. “Improved
Metagenomic Analysis with Kraken 2.” *Genome Biology* 20: 257.
<https://doi.org/10.1186/s13059-019-1891-0>.

## Session info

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
    ##  [1] doRNG_1.8.6.3                   rngtools_1.5.2                 
    ##  [3] foreach_1.5.2                   TreeSummarizedExperiment_2.20.0
    ##  [5] Biostrings_2.80.2               XVector_0.52.0                 
    ##  [7] SingleCellExperiment_1.34.0     SummarizedExperiment_1.42.0    
    ##  [9] Biobase_2.72.0                  GenomicRanges_1.64.0           
    ## [11] Seqinfo_1.2.0                   IRanges_2.46.0                 
    ## [13] S4Vectors_0.50.1                BiocGenerics_0.58.1            
    ## [15] generics_0.1.4                  MatrixGenerics_1.24.0          
    ## [17] matrixStats_1.5.0               ggplot2_4.0.5                  
    ## [19] tidyr_1.3.2                     dplyr_1.2.1                    
    ## [21] MicroBioMeta_0.99.4             BiocStyle_2.40.0               
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] splines_4.6.1          tibble_3.3.1           cellranger_1.1.0      
    ##   [4] rpart_4.1.27           lifecycle_1.0.5        Rdpack_2.6.6          
    ##   [7] rstatix_1.1.0          doParallel_1.0.17      lattice_0.22-9        
    ##  [10] MASS_7.3-65            backports_1.5.1        hillR_0.7.0           
    ##  [13] magrittr_2.0.5         Hmisc_5.3-2            sass_0.5.0            
    ##  [16] rmarkdown_2.32         jquerylib_0.1.4        yaml_2.3.12           
    ##  [19] otel_0.3.0             gld_2.6.8              minqa_1.2.8           
    ##  [22] cowplot_1.2.0          RColorBrewer_1.1-3     multcomp_1.4-32       
    ##  [25] abind_1.4-8            quadprog_1.5-8         expm_1.0-1            
    ##  [28] purrr_1.2.2            TH.data_1.1-5          yulab.utils_0.2.7     
    ##  [31] nnet_7.3-21            sandwich_3.1-3         circlize_0.4.18       
    ##  [34] ggrepel_0.9.8          tidytree_0.5.0         vegan_2.7-5           
    ##  [37] pkgdown_2.2.1          permute_0.10-1         codetools_0.2-20      
    ##  [40] DelayedArray_0.38.2    energy_1.7-12          tidyselect_1.2.1      
    ##  [43] shape_1.4.6.1          farver_2.1.2           lme4_2.1-0            
    ##  [46] base64enc_0.1-6        ALDEx2_1.44.0          jsonlite_2.0.0        
    ##  [49] GetoptLong_1.1.1       multtest_2.68.0        e1071_1.7-17          
    ##  [52] Formula_1.2-6          survival_3.8-9         iterators_1.0.14      
    ##  [55] systemfonts_1.3.5      tools_4.6.1            treeio_1.36.1         
    ##  [58] ragg_1.5.2             DescTools_0.99.60      Rcpp_1.1.2            
    ##  [61] glue_1.8.1             gridExtra_2.3.1        SparseArray_1.12.2    
    ##  [64] xfun_0.60              mgcv_1.9-4             numDeriv_2016.8-1.1   
    ##  [67] withr_3.0.3            BiocManager_1.30.27    fastmap_1.2.0         
    ##  [70] ggh4x_0.3.1            latticeExtra_0.6-31    boot_1.3-32           
    ##  [73] digest_0.6.39          truncnorm_1.0-9        R6_2.6.1              
    ##  [76] textshaping_1.1.0      colorspace_2.1-4       Cairo_1.7-0           
    ##  [79] gtools_3.9.5           jpeg_0.1-11            data.table_1.18.6.1   
    ##  [82] class_7.3-24           httr_1.4.9             htmlwidgets_1.6.4     
    ##  [85] S4Arrays_1.12.0        pkgconfig_2.0.3        gtable_0.3.6          
    ##  [88] Exact_3.3              zCompositions_1.6.2    ComplexHeatmap_2.28.0 
    ##  [91] S7_1.0.1               htmltools_0.5.9        carData_3.0-6         
    ##  [94] bookdown_0.48          zigg_0.0.2             clue_0.3-68           
    ##  [97] scales_1.4.0           lmom_3.3               png_0.1-9             
    ## [100] reformulas_0.4.4       ANCOMBC_2.14.0         knitr_1.52            
    ## [103] rstudioapi_0.19.0      geosphere_1.6-8        tzdb_0.5.0            
    ## [106] rjson_0.2.23           nloptr_2.2.1           checkmate_2.3.4       
    ## [109] nlme_3.1-169           zoo_1.9-1              proxy_0.4-29          
    ## [112] cachem_1.1.0           GlobalOptions_0.1.4    stringr_1.6.0         
    ## [115] rootSolve_1.8.2.4      parallel_4.6.1         foreign_0.8-92        
    ## [118] desc_1.4.3             pillar_1.11.1          grid_4.6.1            
    ## [121] vctrs_0.7.3            randomForest_4.7-1.2   ggpubr_1.0.0          
    ## [124] car_3.1-5              cluster_2.1.8.2        htmlTable_2.5.0       
    ## [127] evaluate_1.0.5         readr_2.2.0            magick_2.9.1          
    ## [130] mvtnorm_1.5-0          cli_3.6.6              compiler_4.6.1        
    ## [133] rlang_1.3.0            crayon_1.5.3           ggsignif_0.6.4        
    ## [136] labeling_0.4.3         interp_1.1-6           forcats_1.0.1         
    ## [139] fs_2.1.0               stringi_1.8.9          viridisLite_0.4.3     
    ## [142] deldir_2.0-4           BiocParallel_1.46.0    lmerTest_3.2-1        
    ## [145] gsl_2.1-9              lazyeval_0.2.3         Matrix_1.7-5          
    ## [148] hms_1.1.4              patchwork_1.3.2        NADA_1.6-1.2          
    ## [151] haven_2.6.0            rbibutils_2.4.1        Rfast_2.1.5.2         
    ## [154] broom_1.0.13           RcppParallel_5.1.11-2  bslib_0.12.0          
    ## [157] directlabels_2026.8.27 readxl_1.6.0           ape_5.8-1
