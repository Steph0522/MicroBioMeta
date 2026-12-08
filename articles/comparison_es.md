# MicroBioMeta y otros paquetes de microbioma

## Introducción

Esta viñeta hace las mismas dos figuras, una gráfica de barras de
composición y una de diversidad alfa, con MicroBioMeta, `phyloseq`,
`microbiome` y `mia`/`miaViz`. No es un benchmark: muestra en qué cambia
el flujo de trabajo. `phyloseq` y `microbiome` se basan en un objeto
`phyloseq` que el usuario arma y transforma paso a paso; MicroBioMeta se
enfoca en obtener una figura terminada, con su estadística, en una sola
llamada.

`mia` y `miaViz` trabajan con el mismo `TreeSummarizedExperiment` que
MicroBioMeta (abajo se usa el mismo objeto para ambos) y dan los bloques
básicos (transformaciones, índices alfa, ordenaciones, PERMANOVA,
RDA/CCA), que el usuario combina paso a paso. MicroBioMeta agrega, en
una sola llamada, figuras con su estadística que allí no están
disponibles como una sola función: números de Hill (taxonómicos,
filogenéticos y funcionales) por grupo con pruebas, particiones de
recambio y anidamiento, decaimiento con la distancia con prueba de
Mantel, figuras de ALDEx2 y ANCOMBC2, importancia por random forest,
heatmaps de correlación con variables ambientales, y diagramas de Venn y
de Sankey.

## Instalación

``` r

if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install(c("MicroBioMeta", "phyloseq", "microbiome", "mia",
    "miaViz"))
```

## Datos

Usamos el ejemplo de 18S del paquete (eucariontes microbianos, sobre
todo hongos).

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

MicroBioMeta, `mia` y `miaViz` trabajan con un
`TreeSummarizedExperiment`, y `phyloseq` y `microbiome` con un objeto
`phyloseq`. Los dos se arman con las mismas tablas. Primero se separa la
taxonomía en una columna por rango:

``` r

ranks <- c("Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species")
tax <- strsplit(sub("^Unassigned$", "", taxonomy_fungi$Taxon), "; ?")
tax <- t(vapply(tax, function(x) {
    x <- sub("^[a-z]__", "", x)
    c(x, rep(NA, 7))[seq_len(7)]
}, character(7)))
dimnames(tax) <- list(taxonomy_fungi$Feature.ID, ranks)
```

El `TreeSummarizedExperiment`, que usan MicroBioMeta, `mia` y `miaViz`,
guarda los conteos en un assay, los rangos y la cadena de taxonomía
original en `rowData` y la metadata en `colData`:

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

El objeto `phyloseq`, que usan `phyloseq` y `microbiome`:

``` r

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
    table = tse_fung,
    level = "phylum",
    top_n = 10,
    palette = "safe",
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

**mia/miaViz**: aglomerar a filo, transformar a abundancia relativa,
quedarse con los filos más abundantes y graficar cada muestra, separada
por tipo de suelo.

``` r

tse_phylum <- agglomerateByRank(tse_fung, rank = "Phylum")
tse_phylum <- transformAssay(tse_phylum, method = "relabundance")
top_phyla <- getTop(tse_phylum, top = 10, assay.type = "relabundance")
plotAbundance(tse_phylum[top_phyla, ], assay.type = "relabundance",
    col.var = "Type_of_soil", facet.cols = TRUE, scales = "free_x",
    ncol = 3)
```

![](comparison_es_files/figure-html/bar-mia-1.png)

MicroBioMeta también acepta las tablas simples: la tabla de features con
su taxonomía y la metadata como un data frame. La gráfica de barras de
arriba, desde tablas:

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

### `collapse_table()` y `agglomerateByRank()`

Las dos funciones suman los conteos de los features que comparten un
taxón en el rango elegido. Se diferencian en lo que hacen, por defecto,
con los features que no tienen asignado ese rango (por ejemplo, un ASV
identificado solo hasta familia):
[`mia::agglomerateByRank()`](https://microbiome.github.io/mia/reference/agglomerate-methods.html)
los elimina, mientras que
[`collapse_table()`](https://steph0522.github.io/MicroBioMeta/reference/collapse_table.md)
los conserva, agrupados en su rango asignado más profundo, así que no se
pierden lecturas. En estos datos la mayoría de los features no tiene
género asignado, y a nivel de género los valores por defecto dan:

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

`agglomerateByRank(empty.rm = FALSE)` también conserva esos features y
da la misma agrupación que
[`collapse_table()`](https://steph0522.github.io/MicroBioMeta/reference/collapse_table.md).
Además,
[`collapse_table()`](https://steph0522.github.io/MicroBioMeta/reference/collapse_table.md)
funciona con tablas simples, sin armar un TSE. Quien trabaje con `mia`
puede aglomerar con
[`agglomerateByRank()`](https://microbiome.github.io/mia/reference/agglomerate-methods.html)
y pasar el resultado a cualquier función de MicroBioMeta.

## Diversidad alfa

**MicroBioMeta**: números de Hill de orden 0, 1 y 2 por tipo de suelo,
separados por tratamiento, con una prueba de Kruskal-Wallis en cada
panel.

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

**mia/miaViz**: agregar los índices a `colData`, graficarlos y hacer la
prueba aparte.

``` r

tse_fung <- addAlpha(tse_fung, index = c("observed", "shannon_diversity"))
plotBoxplot(tse_fung, col.var = "shannon_diversity", x = "Type_of_soil")
```

![](comparison_es_files/figure-html/alpha-mia-1.png)

``` r

kruskal.test(shannon_diversity ~ Type_of_soil,
    data = as.data.frame(colData(tse_fung)))
```

    ## 
    ##  Kruskal-Wallis rank sum test
    ## 
    ## data:  shannon_diversity by Type_of_soil
    ## Kruskal-Wallis chi-squared = 20.321, df = 2, p-value = 3.866e-05

## Personalizar las figuras

La mayoría de las funciones de MicroBioMeta regresan un objeto de
`ggplot2` (un objeto `patchwork` cuando hay varios paneles), así que los
títulos, las etiquetas y el tema se pueden cambiar con las funciones de
siempre de `ggplot2`. Las excepciones son los heatmaps, que regresan un
objeto de grid, y el diagrama de Sankey, que es un widget HTML.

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
    labs(title = "Filos de hongos por tipo de suelo", x = NULL) +
    theme(legend.position = "bottom", text = element_text(size = 14))
```

![](comparison_es_files/figure-html/theme-example-1.png)

## Qué agrega MicroBioMeta

- **Una llamada por figura.** Agrupar, promediar, separar en paneles,
  los colores y la prueba estadística son argumentos de la misma
  función.
- **Números de Hill.** Diversidad alfa y beta como números efectivos,
  taxonómicos, filogenéticos o funcionales, con la misma llamada.
- **Composicional por defecto.** La diversidad beta usa la distancia de
  Aitchison (CLR) a menos que se elija otra.
- **Figuras listas para publicar.** Cada figura sale con su prueba
  estadística, ejes y leyendas con nombre y un tema uniforme, así que
  necesita pocos o ningún paso extra antes de ir a un manuscrito. Con
  `phyloseq`, `microbiome` y `miaViz` la prueba, el promedio y el estilo
  se agregan con más código, como muestran los ejemplos de arriba.
- **Colores aptos para daltonismo.** Los colores de los grupos usan la
  paleta Okabe-Ito por defecto, y también están `palette = "safe"`
  (CARTO Safe) y `"viridis"`; las gráficas de barras de esta viñeta usan
  `palette = "safe"`. Los colores también se pueden dar a mano con
  `group_colors` o `taxa_colors`.
- **Salida de ggplot2.** Las figuras se pueden editar con
  [`theme()`](https://ggplot2.tidyverse.org/reference/theme.html),
  [`labs()`](https://ggplot2.tidyverse.org/reference/labs.html) y las
  demás funciones de `ggplot2` (ver *Personalizar las figuras*).
- **TSE o tablas simples.** Las mismas funciones aceptan un
  `TreeSummarizedExperiment` o las tablas que exportan QIIME 2 o
  Kraken2, con la metadata como un data frame.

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
    ## [1] stats4    stats     graphics  grDevices utils     datasets  methods  
    ## [8] base     
    ## 
    ## other attached packages:
    ##  [1] miaViz_1.20.0                   ggraph_2.2.2                   
    ##  [3] mia_1.20.0                      TreeSummarizedExperiment_2.20.0
    ##  [5] Biostrings_2.80.1               XVector_0.52.0                 
    ##  [7] SingleCellExperiment_1.34.0     MultiAssayExperiment_1.38.0    
    ##  [9] SummarizedExperiment_1.42.0     Biobase_2.72.0                 
    ## [11] GenomicRanges_1.64.0            Seqinfo_1.2.0                  
    ## [13] IRanges_2.46.0                  S4Vectors_0.50.1               
    ## [15] BiocGenerics_0.58.1             generics_0.1.4                 
    ## [17] MatrixGenerics_1.24.0           matrixStats_1.5.0              
    ## [19] microbiome_1.34.0               ggplot2_4.0.3                  
    ## [21] phyloseq_1.56.0                 MicroBioMeta_0.99.4            
    ## [23] BiocStyle_2.40.0               
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] splines_4.6.1               ggplotify_0.1.3            
    ##   [3] tibble_3.3.1                polyclip_1.10-7            
    ##   [5] DirichletMultinomial_1.54.1 lifecycle_1.0.5            
    ##   [7] rstatix_1.1.0               lattice_0.22-9             
    ##   [9] MASS_7.3-65                 backports_1.5.1            
    ##  [11] SnowballC_0.7.1             hillR_0.5.2                
    ##  [13] magrittr_2.0.5              sass_0.4.10                
    ##  [15] rmarkdown_2.31              jquerylib_0.1.4            
    ##  [17] yaml_2.3.12                 otel_0.2.0                 
    ##  [19] DBI_1.3.0                   RColorBrewer_1.1-3         
    ##  [21] ade4_1.7-24                 abind_1.4-8                
    ##  [23] Rtsne_0.17                  purrr_1.2.2                
    ##  [25] yulab.utils_0.2.4           tweenr_2.0.3               
    ##  [27] rappdirs_0.3.4              gdtools_0.5.1              
    ##  [29] ggrepel_0.9.8               irlba_2.3.7                
    ##  [31] tokenizers_0.3.0            tidytree_0.4.8             
    ##  [33] vegan_2.7-5                 pkgdown_2.2.1              
    ##  [35] permute_0.9-10              DelayedMatrixStats_1.34.0  
    ##  [37] codetools_0.2-20            DelayedArray_0.38.2        
    ##  [39] scuttle_1.22.0              ggforce_0.6.0              
    ##  [41] tidyselect_1.2.1            aplot_0.3.1                
    ##  [43] farver_2.1.2                ScaledMatrix_1.20.0        
    ##  [45] viridis_0.6.5               jsonlite_2.0.0             
    ##  [47] BiocNeighbors_2.6.0         multtest_2.68.0            
    ##  [49] Formula_1.2-5               decontam_1.32.0            
    ##  [51] tidygraph_1.3.1             survival_3.8-9             
    ##  [53] scater_1.40.2               iterators_1.0.14           
    ##  [55] systemfonts_1.3.5           foreach_1.5.2              
    ##  [57] tools_4.6.1                 ggnewscale_0.5.2           
    ##  [59] treeio_1.36.1               ragg_1.5.2                 
    ##  [61] Rcpp_1.1.2                  glue_1.8.1                 
    ##  [63] gridExtra_2.3.1             SparseArray_1.12.2         
    ##  [65] xfun_0.60                   mgcv_1.9-4                 
    ##  [67] dplyr_1.2.1                 withr_3.0.3                
    ##  [69] BiocManager_1.30.27         fastmap_1.2.0              
    ##  [71] ggh4x_0.3.1                 bluster_1.22.0             
    ##  [73] digest_0.6.39               rsvd_1.0.5                 
    ##  [75] R6_2.6.1                    gridGraphics_0.5-1         
    ##  [77] textshaping_1.1.0           ecodive_2.3.1              
    ##  [79] tidyr_1.3.2                 fontLiberation_0.1.0       
    ##  [81] data.table_1.18.4           DECIPHER_3.8.1             
    ##  [83] graphlayouts_1.3.0          htmlwidgets_1.6.4          
    ##  [85] S4Arrays_1.12.0             pkgconfig_2.0.3            
    ##  [87] gtable_0.3.6                S7_0.2.2                   
    ##  [89] janeaustenr_1.0.0           htmltools_0.5.9            
    ##  [91] carData_3.0-6               fontBitstreamVera_0.1.1    
    ##  [93] bookdown_0.47               biomformat_1.40.0          
    ##  [95] scales_1.4.0                ggfun_0.2.1                
    ##  [97] knitr_1.51                  rstudioapi_0.19.0          
    ##  [99] reshape2_1.4.5              nlme_3.1-169               
    ## [101] cachem_1.1.0                stringr_1.6.0              
    ## [103] parallel_4.6.1              vipor_0.4.7                
    ## [105] desc_1.4.3                  pillar_1.11.1              
    ## [107] grid_4.6.1                  vctrs_0.7.3                
    ## [109] ggpubr_1.0.0                car_3.1-5                  
    ## [111] BiocSingular_1.28.1         beachmat_2.28.0            
    ## [113] cluster_2.1.8.2             beeswarm_0.4.0             
    ## [115] evaluate_1.0.5              cli_3.6.6                  
    ## [117] compiler_4.6.1              rlang_1.3.0                
    ## [119] crayon_1.5.3                tidytext_0.4.3             
    ## [121] ggsignif_0.6.4              labeling_0.4.3             
    ## [123] plyr_1.8.9                  fs_2.1.0                   
    ## [125] ggbeeswarm_0.7.3            ggiraph_0.9.8              
    ## [127] stringi_1.8.7               viridisLite_0.4.3          
    ## [129] BiocParallel_1.46.0         lazyeval_0.2.3             
    ## [131] fontquiver_0.2.1            Matrix_1.7-5               
    ## [133] patchwork_1.3.2             sparseMatrixStats_1.24.0   
    ## [135] igraph_2.3.3                broom_1.0.13               
    ## [137] memoise_2.0.1               bslib_0.11.0               
    ## [139] ggtree_4.2.1                ape_5.8-1
