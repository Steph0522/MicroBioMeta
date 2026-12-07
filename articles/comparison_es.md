# MicroBioMeta, phyloseq y microbiome: una comparación breve

## Introducción

Esta viñeta hace las mismas dos figuras, una gráfica de barras de
composición y una de diversidad alfa, con MicroBioMeta, `phyloseq` y
`microbiome`. No es un benchmark: muestra en qué cambia el flujo de
trabajo. `phyloseq` y `microbiome` se basan en un objeto `phyloseq` que
el usuario arma y transforma paso a paso; MicroBioMeta se enfoca en
obtener una figura terminada, con su estadística, en una sola llamada.

`mia` y `miaViz` trabajan con el mismo `TreeSummarizedExperiment` que
MicroBioMeta y dan los bloques básicos (transformaciones, índices alfa,
ordenaciones, PERMANOVA, RDA/CCA), que el usuario combina paso a paso.
MicroBioMeta agrega, en una sola llamada, figuras con su estadística que
allí no están disponibles como una sola función: números de Hill
(taxonómicos, filogenéticos y funcionales) por grupo con pruebas,
particiones de recambio y anidamiento, decaimiento con la distancia con
prueba de Mantel, figuras de ALDEx2 y ANCOMBC2, importancia por random
forest, heatmaps de correlación con variables ambientales, y diagramas
de Venn y de Sankey.

## Instalación

``` r

if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install(c("MicroBioMeta", "phyloseq", "microbiome"))
```

## Datos

Usamos el ejemplo de 18S del paquete (eucariontes microbianos, sobre
todo hongos).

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

MicroBioMeta solo necesita agregar la taxonomía a la tabla:

``` r

table_fung <- merge_feature_taxonomy(table = table_fungi,
    taxonomy = taxonomy_fungi)
```

`phyloseq` y `microbiome` necesitan un objeto `phyloseq`, con la
taxonomía separada en una columna por rango:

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

## Gráfica de barras de composición

**MicroBioMeta**: abundancia relativa por filo, promediada por tipo de
suelo y separada por tratamiento.

``` r

abundance_bar_plot(
    table = table_fung,
    metadata = metadata_fungi,
    level = "phylum",
    top_n = 10,
    x_col = "Type_of_soil",
    facet_by = "Treatment",
    add_remained = TRUE,
    label = "Filo",
    x_label_angle = 45
)
```

![](comparison_es_files/figure-html/bar-mbm-1.png)

**phyloseq**: aglomerar, transformar y graficar cada muestra; agrupar y
promediar requiere pasos extra.

``` r

ps_phylum <- tax_glom(ps, "Phylum")
ps_phylum <- transform_sample_counts(ps_phylum, function(x) 100 * x / sum(x))
plot_bar(ps_phylum, fill = "Phylum") +
    facet_wrap(~Type_of_soil, scales = "free_x") +
    theme(axis.text.x = element_blank())
```

![](comparison_es_files/figure-html/bar-ps-1.png)

**microbiome**: agrupar los filos raros y promediar por grupo.

``` r

ps_rel <- aggregate_rare(ps, level = "Phylum", detection = 1 / 100,
    prevalence = 10 / 100)
ps_rel <- microbiome::transform(ps_rel, "compositional")
plot_composition(ps_rel, average_by = "Type_of_soil")
```

![](comparison_es_files/figure-html/bar-microbiome-1.png)

## Diversidad alfa

**MicroBioMeta**: números de Hill de orden 0, 1 y 2 por tipo de suelo,
separados por tratamiento, con una prueba de Kruskal-Wallis en cada
panel.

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

![](comparison_es_files/figure-html/alpha-mbm-1.png)

**phyloseq**: índices clásicos por grupo; las pruebas se hacen aparte.

``` r

plot_richness(ps, x = "Type_of_soil", measures = c("Observed", "Shannon")) +
    geom_boxplot()
```

![](comparison_es_files/figure-html/alpha-ps-1.png)

**microbiome**: una tabla de índices que hay que unir a la metadata y
graficar por separado.

``` r

div <- microbiome::alpha(ps, index = c("observed", "diversity_shannon"))
div$Type_of_soil <- meta(ps)$Type_of_soil
ggplot(div, aes(Type_of_soil, diversity_shannon)) +
    geom_boxplot()
```

![](comparison_es_files/figure-html/alpha-microbiome-1.png)

``` r

kruskal.test(diversity_shannon ~ Type_of_soil, data = div)
```

    ## 
    ##  Kruskal-Wallis rank sum test
    ## 
    ## data:  diversity_shannon by Type_of_soil
    ## Kruskal-Wallis chi-squared = 20.321, df = 2, p-value = 3.866e-05

## Qué agrega MicroBioMeta

- **Entra con tablas simples.** Empieza de las tablas que exportan QIIME
  2 o Kraken2; no hay que construir un objeto antes (también acepta un
  `TreeSummarizedExperiment`, ver la viñeta de Amplicón).
- **Una llamada por figura.** Agrupar, promediar, separar en paneles,
  los colores y la prueba estadística son argumentos de la misma
  función.
- **Números de Hill.** Diversidad alfa y beta como números efectivos,
  taxonómicos, filogenéticos o funcionales, con la misma llamada.
- **Composicional por defecto.** La diversidad beta usa la distancia de
  Aitchison (CLR) a menos que se elija otra.

Los paquetes también se pueden usar juntos:
[`from_phyloseq()`](https://steph0522.github.io/MicroBioMeta/reference/from_phyloseq.md)
convierte un objeto `phyloseq` en tablas de MicroBioMeta, así que los
datos que ya están en `phyloseq` entran directo a cualquier función de
MicroBioMeta.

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
