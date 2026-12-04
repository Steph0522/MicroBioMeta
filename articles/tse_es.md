# Usar MicroBioMeta con TreeSummarizedExperiment

MicroBioMeta está pensado para trabajar con tablas simples: la tabla de
features y la metadata que exportan QIIME 2, Kraken2 o cualquier otro
pipeline, leídas con
[`read.delim()`](https://rdrr.io/r/utils/read.table.html). Ese es el
camino de las otras viñetas, y el que recomendamos a quien empieza con
R.

Si tus datos ya están en un `TreeSummarizedExperiment` (TSE), el
contenedor de Bioconductor que usan `mia` y los paquetes relacionados,
no necesitas convertir nada: todas las funciones de MicroBioMeta aceptan
el TSE directamente como primer argumento. Esta viñeta muestra cómo.

## Instalación

``` r

if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("MicroBioMeta")
```

## Qué toma MicroBioMeta de un TSE

| Pieza | Se toma de | Equivalente con tablas |
|----|----|----|
| Conteos | `assay(tse, assay.type)` (por defecto `"counts"`) | `table` |
| Taxonomía | `rowData(tse)`: una columna `taxonomy` o una columna por rango (Kingdom, Phylum, …, Species) | última columna `taxonomy` de `table` |
| Metadata de las muestras | `colData(tse)` | `metadata` |
| Árbol | `rowTree(tse)` | `tree` |

Si además das `metadata` o `tree`, se usan esos en lugar de los del
objeto.

## Construir un TSE con los datos de ejemplo

Usamos el ejemplo de 18S (eucariontes microbianos, sobre todo hongos) y
su árbol. Si trabajas con `mia`, normalmente obtendrías este objeto
directamente con sus funciones de importación.

``` r

library(MicroBioMeta)
library(TreeSummarizedExperiment)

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
tree_fungi <- ape::read.tree(
    system.file("extdata", "tree_fungi.nwk", package = "MicroBioMeta")
)

# muestras con conteos; taxa que están en el árbol (se quitaron tres ASVs Unassigned)
metadata_fungi <- metadata_fungi[metadata_fungi$SAMPLEID %in% colnames(table_fungi), ]
taxa <- intersect(rownames(table_fungi), tree_fungi$tip.label)
counts <- as.matrix(table_fungi[taxa, metadata_fungi$SAMPLEID])

tse <- TreeSummarizedExperiment(
    assays = list(counts = counts),
    rowData = data.frame(
        taxonomy = taxonomy_fungi$Taxon[match(taxa, taxonomy_fungi$Feature.ID)],
        row.names = taxa
    ),
    colData = data.frame(metadata_fungi, row.names = metadata_fungi$SAMPLEID),
    rowTree = tree_fungi
)
tse
```

    ## class: TreeSummarizedExperiment 
    ## dim: 208 65 
    ## metadata(0):
    ## assays(1): counts
    ## rownames(208): 355184669e9397d2c1c8686e3f195b59
    ##   1d9fc82bfd6d0bf19ed9d77ae08b4920 ... 163a0d88a1fe2052b1d944ed95303e68
    ##   49320eac1575e8817c446d673ef7becc
    ## rowData names(1): taxonomy
    ## colnames(65): 2.14RI 2.14RO ... 7.1RO 6.13RI
    ## colData names(29): SAMPLEID BarcodeSequence ... Month Description
    ## reducedDimNames(0):
    ## mainExpName: NULL
    ## altExpNames(0):
    ## rowLinks: a LinkDataFrame (208 rows)
    ## rowTree: 1 phylo tree(s) (208 leaves)
    ## colLinks: NULL
    ## colTree: NULL

## Gráficas y pruebas desde el TSE

Las llamadas son las mismas que con tablas, sin `metadata` ni `tree`:

``` r

alpha_hill_plot(
    tse,
    x_col = "Type_of_soil",
    fill_col = "Type_of_soil",
    facet_by = "Treatment",
    x_axis_title = "Tipo de suelo",
    show_legend = FALSE,
    stat = "kruskal.test",
    diversity = "phylogenetic"
)
```

![](tse_es_files/figure-html/alpha-1.png)

``` r

beta_test_table(
    tse,
    formula_str = "Type_of_soil * Treatment",
    distance = "U",
    q = 1,
    diversity = "phylogenetic"
)
```

    ##                     Term Df SumOfSqs    R2      F Pr(>F)
    ## 1           Type_of_soil  2    0.059 0.335 18.618  0.001
    ## 2              Treatment  2    0.013 0.074  4.129  0.003
    ## 3 Type_of_soil:Treatment  4    0.016 0.088  2.452  0.013
    ## 4               Residual 56    0.089 0.503     NA     NA
    ## 5                  Total 64    0.177 1.000     NA     NA

``` r

abundance_bar_plot(
    tse,
    x_col = "Treatment",
    facet_by = "Type_of_soil",
    add_remained = TRUE,
    label = "Géneros",
    x_label_angle = 45
)
```

![](tse_es_files/figure-html/bar-1.png)

## Funciones que regresan un TSE

[`collapse_table()`](https://steph0522.github.io/MicroBioMeta/reference/collapse_table.md)
y
[`merge_feature_taxonomy()`](https://steph0522.github.io/MicroBioMeta/reference/merge_feature_taxonomy.md)
regresan un objeto de la misma clase que reciben. Con un TSE,
[`collapse_table()`](https://steph0522.github.io/MicroBioMeta/reference/collapse_table.md)
da los conteos aglomerados, con los rangos y la cadena de taxonomía en
`rowData` y el mismo `colData`:

``` r

tse_genus <- collapse_table(tse, level = "genus")
tse_genus
```

    ## class: TreeSummarizedExperiment 
    ## dim: 102 65 
    ## metadata(0):
    ## assays(1): counts
    ## rownames(102): f8c3c2c1a3f0de79f6c2f6428fb0f1d9
    ##   3639f7e2abcff040359a12b014002f1a ... 7bdc2c121b2d2cf91241ad97dc899f47
    ##   4c70f0e0aa2e22b1f77df5d14d0c7b49
    ## rowData names(8): Kingdom Phylum ... Species taxonomy
    ## colnames(65): 2.14RI 2.14RO ... 7.1RO 6.13RI
    ## colData names(29): SAMPLEID BarcodeSequence ... Month Description
    ## reducedDimNames(0):
    ## mainExpName: NULL
    ## altExpNames(0):
    ## rowLinks: NULL
    ## rowTree: NULL
    ## colLinks: NULL
    ## colTree: NULL

``` r

genera <- rowData(tse_genus)
head(genera[!is.na(genera$Genus), c("Phylum", "Family", "Genus")])
```

    ## DataFrame with 6 rows and 3 columns
    ##                                       Phylum         Family        Genus
    ##                                  <character>    <character>  <character>
    ## 184eb7403758a531943a26fdfc9ca29c   Amoebozoa  Centramoebida Acanthamoeba
    ## f0e46b9162cdd2239675ffbbd67f0713   Amoebozoa     Euamoebida   Euamoebida
    ## 0e2aeb75bb15785180360ad933fd0013   Aphelidea      Aphelidea   uncultured
    ## 941edad0ea9b11619970d2a4616f1875 Apicomplexa Piroplasmorida   uncultured
    ## 310cada4528728156da04b7ef3a1db19  Arthropoda     Collembola   Collembola
    ## ba3f418ea907675815ffcf277df7ffe5  Arthropoda    Hymenoptera  Hymenoptera

Con `rel_abun = TRUE` el assay se llama `"relabundance"`. Usa
`assay.type = "relabundance"` para usarlo en otras funciones.

[`merge_feature_taxonomy()`](https://steph0522.github.io/MicroBioMeta/reference/merge_feature_taxonomy.md)
agrega una tabla de taxonomía a un TSE que solo tiene conteos,
emparejando los features por su ID:

``` r

tse_counts <- TreeSummarizedExperiment(assays = list(counts = counts))
taxonomy_table <- data.frame(
    taxonomy = taxonomy_fungi$Taxon,
    row.names = taxonomy_fungi$Feature.ID
)
tse_merged <- suppressWarnings(merge_feature_taxonomy(tse_counts, taxonomy_table))
head(rowData(tse_merged))
```

    ## DataFrame with 6 rows and 1 column
    ##                                                taxonomy
    ##                                             <character>
    ## 355184669e9397d2c1c8686e3f195b59 d__Eukaryota; p__Asc..
    ## 1d9fc82bfd6d0bf19ed9d77ae08b4920 d__Eukaryota; p__Och..
    ## f8c3c2c1a3f0de79f6c2f6428fb0f1d9             Unassigned
    ## 73c92b981759df0702f00abc31bf11da             Unassigned
    ## 34897639337a485366ce9daad736fe78             Unassigned
    ## 9463a25bf48a88d4eac3a1acdfb3451c d__Eukaryota; p__Bre..

## Del TSE a tablas simples

[`from_tse()`](https://steph0522.github.io/MicroBioMeta/reference/from_tse.md)
regresa los dos data frames que usan las otras viñetas, por si quieres
revisarlos o editarlos:

``` r

mbm <- from_tse(tse)
mbm$table[1:3, c(1:3, ncol(mbm$table))]
```

    ##                                  2.14RI 2.14RO 2.15NR
    ## 355184669e9397d2c1c8686e3f195b59      0      0      0
    ## 1d9fc82bfd6d0bf19ed9d77ae08b4920      0      0      0
    ## f8c3c2c1a3f0de79f6c2f6428fb0f1d9      0      0      0
    ##                                                                                                                            taxonomy
    ## 355184669e9397d2c1c8686e3f195b59   d__Eukaryota; p__Ascomycota; c__Eurotiomycetes; o__Eurotiales; f__Aspergillaceae; g__Aspergillus
    ## 1d9fc82bfd6d0bf19ed9d77ae08b4920 d__Eukaryota; p__Ochrophyta; c__Chrysophyceae; o__Ochromonadales; f__Ochromonadales; g__Ochromonas
    ## f8c3c2c1a3f0de79f6c2f6428fb0f1d9                                                                                         Unassigned

``` r

head(mbm$metadata[, 1:4], 3)
```

    ##   SAMPLEID  BarcodeSequence LinkerPrimerSequence Loc
    ## 1   2.14RI GTAGAGGACTCTCTAT TAGCATGGAATAATNNAATA   2
    ## 2   2.14RO AGGCAGAACTCTCTAT TAGCATGGAATAATNNAATA   2
    ## 3   2.15NR CGAGGCTGTAGATCGC TAGCATGGAATAATNNAATA   2

## Información de la sesión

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
    ##  [1] TreeSummarizedExperiment_2.20.0 Biostrings_2.80.1              
    ##  [3] XVector_0.52.0                  SingleCellExperiment_1.34.0    
    ##  [5] SummarizedExperiment_1.42.0     Biobase_2.72.0                 
    ##  [7] GenomicRanges_1.64.0            Seqinfo_1.2.0                  
    ##  [9] IRanges_2.46.0                  S4Vectors_0.50.1               
    ## [11] BiocGenerics_0.58.1             generics_0.1.4                 
    ## [13] MatrixGenerics_1.24.0           matrixStats_1.5.0              
    ## [15] MicroBioMeta_0.99.3             BiocStyle_2.40.0               
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] tidyselect_1.2.1    dplyr_1.2.1         farver_2.1.2       
    ##  [4] S7_0.2.2            fastmap_1.2.0       lazyeval_0.2.3     
    ##  [7] digest_0.6.39       lifecycle_1.0.5     cluster_2.1.8.2    
    ## [10] tidytree_0.4.8      magrittr_2.0.5      compiler_4.6.1     
    ## [13] rlang_1.3.0         sass_0.4.10         tools_4.6.1        
    ## [16] yaml_2.3.12         knitr_1.51          ggsignif_0.6.4     
    ## [19] labeling_0.4.3      S4Arrays_1.12.0     htmlwidgets_1.6.4  
    ## [22] DelayedArray_0.38.2 RColorBrewer_1.1-3  abind_1.4-8        
    ## [25] BiocParallel_1.46.0 withr_3.0.3         purrr_1.2.2        
    ## [28] desc_1.4.3          grid_4.6.1          ggh4x_0.3.1        
    ## [31] ggpubr_1.0.0        ggplot2_4.0.3       MASS_7.3-65        
    ## [34] scales_1.4.0        cli_3.6.6           vegan_2.7-5        
    ## [37] rmarkdown_2.31      crayon_1.5.3        ragg_1.5.2         
    ## [40] treeio_1.36.1       otel_0.2.0          rstudioapi_0.19.0  
    ## [43] ape_5.8-1           cachem_1.1.0        stringr_1.6.0      
    ## [46] splines_4.6.1       parallel_4.6.1      BiocManager_1.30.27
    ## [49] vctrs_0.7.3         yulab.utils_0.2.4   Matrix_1.7-5       
    ## [52] jsonlite_2.0.0      carData_3.0-6       bookdown_0.47      
    ## [55] car_3.1-5           patchwork_1.3.2     rstatix_1.1.0      
    ## [58] Formula_1.2-5       systemfonts_1.3.2   tidyr_1.3.2        
    ## [61] jquerylib_0.1.4     glue_1.8.1          pkgdown_2.2.1      
    ## [64] codetools_0.2-20    stringi_1.8.7       gtable_0.3.6       
    ## [67] tibble_3.3.1        pillar_1.11.1       rappdirs_0.3.4     
    ## [70] htmltools_0.5.9     R6_2.6.1            textshaping_1.0.5  
    ## [73] evaluate_1.0.5      lattice_0.22-9      backports_1.5.1    
    ## [76] hilldiv3_3.2.1      broom_1.0.13        bslib_0.11.0       
    ## [79] Rcpp_1.1.2          permute_0.9-10      SparseArray_1.12.2 
    ## [82] nlme_3.1-169        mgcv_1.9-4          xfun_0.60          
    ## [85] fs_2.1.0            pkgconfig_2.0.3
