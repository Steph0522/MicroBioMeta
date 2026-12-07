# Números de Hill: diversidad taxonómica, filogenética y funcional

## Introducción

`MicroBioMeta` calcula la diversidad y devuelve la figura lista para
publicar. Esta viñeta explica el marco de los números de Hill (qué son,
qué significa el orden *q* y en qué se diferencian los tipos taxonómico,
filogenético y funcional) y cómo usarlo en las funciones que trabajan
con él:
[`alpha_hill_plot()`](https://steph0522.github.io/MicroBioMeta/reference/alpha_hill_plot.md)
y
[`alpha_diversity_plot()`](https://steph0522.github.io/MicroBioMeta/reference/alpha_diversity_plot.md)
para diversidad alfa, y
[`beta_ord_plot()`](https://steph0522.github.io/MicroBioMeta/reference/beta_ord_plot.md)
y
[`beta_test_table()`](https://steph0522.github.io/MicroBioMeta/reference/beta_test_table.md)
para diversidad beta. Los cálculos con árbol o con rasgos vienen de
`hilldiv3` ([Alberdi and Gilbert 2019](#ref-alberdi2019guide)).

**Datos de entrada.** El ejemplo 18S del paquete (eucariontes
microscópicos, sobre todo hongos) en un `TreeSummarizedExperiment`, más
un árbol filogenético enraizado y una tabla de rasgos por feature para
los tipos filogenético y funcional.

## Instalación

Instala `MicroBioMeta` desde Bioconductor con:

``` r

if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("MicroBioMeta")
```

## Por qué números de Hill

Los números de Hill ([Hill 1973](#ref-hill1973diversity); [Jost
2007](#ref-jost2007partitioning)) expresan la diversidad como un
**número efectivo**: cuántos taxones igual de abundantes darían la misma
diversidad que la muestra. Una muestra con valor 10 es el doble de
diversa que una con valor 5, algo que no se cumple con los índices de
Shannon o Simpson.

El orden $`q`$ define cuánto peso reciben las abundancias:

| Orden     | Peso de los taxones          | Equivale a             |
|-----------|------------------------------|------------------------|
| $`q = 0`$ | Todos cuentan igual          | Riqueza                |
| $`q = 1`$ | Proporcional a su abundancia | Exponencial de Shannon |
| $`q = 2`$ | Sobre todo los dominantes    | Inverso de Simpson     |

La misma idea se extiende a otras dos dimensiones de la diversidad
([Chao et al. 2014](#ref-chao2014unifying)). Las tres son números
efectivos, en equivalentes de especies o linajes ([Chao et al.
2021](#ref-chao2021measuring)), pero cuentan cosas distintas: taxones,
linajes o grupos funcionales. Di siempre cuál reportas.

| `diversity` | Qué toma en cuenta | Qué necesitas | Unidad |
|----|----|----|----|
| `"taxonomic"` | Abundancias | La tabla | Número efectivo de features |
| `"phylogenetic"` | Qué tan emparentados están los taxones ([Chao et al. 2010](#ref-chao2010phylogenetic)) | Árbol enraizado | Número efectivo de linajes |
| `"functional"` | Qué tan distintos son sus rasgos ([Chao et al. 2019](#ref-chao2019attribute)) | Rasgos por taxón | Número efectivo de grupos funcionales |

## Preparar los datos

Usamos el ejemplo 18S del paquete (eucariontes microscópicos, sobre todo
hongos).

``` r

library(MicroBioMeta)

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

table_fung <- merge_feature_taxonomy(table = table_fungi,
    taxonomy = taxonomy_fungi)

library(TreeSummarizedExperiment)
tse_fung <- TreeSummarizedExperiment(
    assays = list(
        counts = as.matrix(table_fung[, metadata_fungi$SAMPLEID])
    ),
    rowData = data.frame(
        taxonomy = table_fung$Taxon, row.names = rownames(table_fung)
    ),
    colData = data.frame(metadata_fungi,
        row.names = metadata_fungi$SAMPLEID, check.names = FALSE
    )
)
```

Con las tablas simples, se da `table = table_fung` y
`metadata = metadata_fungi` en su lugar (el resultado es el mismo). El
árbol y los rasgos se dan con `tree` y `traits`; el árbol también se
puede guardar en el `rowTree` del TSE, y entonces no hace falta `tree`.

### El árbol

Las puntas del árbol deben ser los taxones de la tabla. Con QIIME 2
([Bolyen et al. 2019](#ref-bolyen2019qiime2)), el árbol sale de las
secuencias representativas, y `exported-tree/tree.nwk` es lo que lees en
R:

``` bash
qiime phylogeny align-to-tree-mafft-fasttree \
    --i-sequences rep-seqs.qza \
    --output-dir phylogeny
qiime tools export --input-path phylogeny/rooted_tree.qza \
    --output-path exported-tree
```

``` r

tree_fungi <- ape::read.tree(
    system.file("extdata", "tree_fungi.nwk", package = "MicroBioMeta")
)
```

Revisa el árbol antes de usarlo: unas pocas secuencias espurias en una
rama muy larga pueden aplanar $`q = 1`$ y $`q = 2`$, porque esa rama
domina el árbol. En este ejemplo quitamos tres ASVs *Unassigned* (10
lecturas) por esa razón.

### Los rasgos

`traits` es una tabla con taxones en filas y rasgos en columnas. Sirve
cualquier rasgo medido. En comunidades microbianas, una fuente común es
la tabla de familias de genes predichas por ASV con PICRUSt2 ([Douglas
et al. 2020](#ref-douglas2020picrust2)), como `EC_predicted.tsv`. Son
predicciones, no mediciones, así que repórtalas como tales.

``` r

traits_fungi <- read.delim(
    system.file("extdata", "traits_fungi.txt", package = "MicroBioMeta"),
    row.names = 1, check.names = FALSE
)
```

Los taxones que están en la tabla pero no en el árbol o en los rasgos se
descartan con un aviso que dice cuántos son. Aquí pasa con los tres ASVs
de arriba.

## Diversidad alfa con números de Hill

[`alpha_hill_plot()`](https://steph0522.github.io/MicroBioMeta/reference/alpha_hill_plot.md)
usa la misma llamada para los tres tipos. Solo cambian `diversity` y su
insumo, y el título del eje y sigue la unidad de cada tipo.

``` r

alpha_hill_plot(
    table = tse_fung,
    x_col = "Type_of_soil",
    fill_col = "Type_of_soil",
    facet_by = "Treatment",
    x_axis_title = "Type of soil",
    show_legend = FALSE,
    stat = "kruskal.test"
)
```

![](hill_diversity_es_files/figure-html/alpha-tax-1.png)

``` r

alpha_hill_plot(
    table = tse_fung,
    x_col = "Type_of_soil",
    fill_col = "Type_of_soil",
    facet_by = "Treatment",
    x_axis_title = "Type of soil",
    show_legend = FALSE,
    stat = "kruskal.test",
    diversity = "phylogenetic",
    tree = tree_fungi
)
```

![](hill_diversity_es_files/figure-html/alpha-phylo-1.png)

``` r

alpha_hill_plot(
    table = tse_fung,
    x_col = "Type_of_soil",
    fill_col = "Type_of_soil",
    facet_by = "Treatment",
    x_axis_title = "Type of soil",
    show_legend = FALSE,
    stat = "kruskal.test",
    diversity = "functional",
    traits = traits_fungi
)
```

![](hill_diversity_es_files/figure-html/alpha-func-1.png)

Dos detalles de estos valores:

- Los valores filogenéticos se leen a una misma profundidad, la
  profundidad media del árbol en las muestras ([Chiu et al.
  2014](#ref-chiu2014phylogenetic)), para que las muestras sean
  comparables. Por eso una muestra puede quedar apenas por debajo de 1.
  `iNEXT.3D` usa en cambio la edad de la raíz, así que sus valores no
  son iguales.
- Los valores funcionales dependen de un umbral $`\tau`$: los taxones a
  esa distancia o más cuentan como grupos funcionales distintos. Por
  defecto es la distancia media entre dos lecturas de las muestras
  juntas ([Chao et al. 2019](#ref-chao2019attribute)), y puedes
  cambiarlo con `tau`.

## Índices clásicos

[`alpha_diversity_plot()`](https://steph0522.github.io/MicroBioMeta/reference/alpha_diversity_plot.md)
muestra los índices clásicos, también con `diversity`:

| `diversity` | Índice | Significado | Unidad |
|----|----|----|----|
| `"taxonomic"` | Chao1, Shannon, Simpson | Riqueza y equitatividad | Distinta en cada índice |
| `"phylogenetic"` | PD de Faith ([Faith 1992](#ref-faith1992conservation)) | Suma de longitudes de rama hasta la raíz | Longitud de rama |
| `"functional"` | Q de Rao ([Rao 1982](#ref-rao1982diversity)) | Distancia media entre dos lecturas al azar | Distancia (Gower) |

``` r

alpha_diversity_plot(
    table = tse_fung,
    x_col = "Type_of_soil",
    fill_col = "Type_of_soil",
    x_axis_title = "Type of soil",
    show_legend = FALSE,
    stat = "kruskal.test",
    diversity = "phylogenetic",
    tree = tree_fungi
)
```

![](hill_diversity_es_files/figure-html/classic-phylo-1.png)

``` r

alpha_diversity_plot(
    table = tse_fung,
    x_col = "Type_of_soil",
    fill_col = "Type_of_soil",
    x_axis_title = "Type of soil",
    show_legend = FALSE,
    stat = "kruskal.test",
    diversity = "functional",
    traits = traits_fungi
)
```

![](hill_diversity_es_files/figure-html/classic-func-1.png)

Estos índices se relacionan con los números de Hill, pero no son la
misma cantidad. El PD de Faith es el $`q = 0`$ filogenético antes de
dividir entre la profundidad del árbol, y la Q de Rao da el $`q = 2`$
funcional mediante $`1 / (1 - Q / \tau)`$ cuando $`\tau`$ es la mayor
distancia entre dos taxones. Elige el índice clásico si necesitas
comparar con estudios que lo reportan, y el número de Hill si quieres
todos los tipos en un mismo marco.

## Diversidad beta

### Las métricas

[`hilldiv3::hillpair()`](https://alberdilab.github.io/hilldiv3/reference/hillpair.html)
convierte los números de Hill en disimilitudes entre muestras ([Jost
2007](#ref-jost2007partitioning); [Chiu et al.
2014](#ref-chiu2014phylogenetic); [Chao et al.
2023](#ref-chao2023rarefaction)). En `MicroBioMeta` son una opción más
de `distance`, junto a `"jaccard"` o `"aitchison"`, con el orden
definido por `q`. Van de 0 (muestras idénticas) a 1 (nada compartido),
así que no tienen problema de unidades.

| `distance` | Tipo | Taxonómica: $`q = 0`$, $`1`$, $`2`$ | Filogenética: $`q = 0`$, $`1`$, $`2`$ |
|----|----|----|----|
| `"U"` | Tipo Jaccard | Jaccard, Horn, solapamiento regional | Phylo-Jaccard (UniFrac no ponderado), phylo-Horn, phylo-regional-overlap |
| `"C"` | Tipo Sørensen | Sørensen, Horn, Morisita-Horn | Phylo-Sørensen (PhyloSor), phylo-Horn, phylo-Morisita-Horn |
| `"S"` | Recambio tipo Jaccard | Jaccard, sin nombre, Morisita-Horn | Phylo-Jaccard, sin nombre, phylo-Morisita-Horn |
| `"V"` | Recambio tipo Sørensen | Sørensen, sin nombre, sin nombre | Phylo-Sørensen, sin nombre, sin nombre |

Los nombres filogenéticos vienen de Chiu et al.
([2014](#ref-chiu2014phylogenetic)), y PhyloSor de Bryant et al.
([2008](#ref-bryant2008microbes)); UniFrac es de Lozupone and Knight
([2005](#ref-lozupone2005unifrac)). Las versiones funcionales no tienen
nombres propios: Chao et al. ([2019](#ref-chao2019attribute)) las llama
medidas funcionales tipo Sørensen y tipo Jaccard, así que repórtalas
así, con $`q`$ y $`\tau`$. En $`q = 1`$, `"U"` es phylo-Horn, no el
UniFrac ponderado.

Estas métricas describen las diferencias en términos de números de Hill;
no son composicionales. Si tu análisis principal usa CLR/Aitchison,
mantenlo y usa estas como complemento.

### Ordenación

Las métricas de Hill funcionan con `ordination = "PCoA"` o `"NMDS"`,
igual que cualquier distancia que no sea `"compositional"`.
[`beta_ord_plot()`](https://steph0522.github.io/MicroBioMeta/reference/beta_ord_plot.md)
mantiene la misma escala en los dos ejes, así que la gráfica se achata
cuando el primer eje explica casi toda la variación. En el ejemplo
funcional agregamos
[`ggplot2::coord_cartesian()`](https://ggplot2.tidyverse.org/reference/coord_cartesian.html)
para llenar la figura; ten en cuenta que los ejes ya no comparten
escala.

``` r

beta_ord_plot(
    table = tse_fung,
    distance = "U",
    q = 1,
    ordination = "PCoA",
    group_col = "Type_of_soil",
    legend_title = "Type of soil"
)
```

![](hill_diversity_es_files/figure-html/ord-tax-1.png)

``` r

beta_ord_plot(
    table = tse_fung,
    distance = "U",
    q = 1,
    ordination = "PCoA",
    group_col = "Type_of_soil",
    legend_title = "Type of soil",
    diversity = "phylogenetic",
    tree = tree_fungi
)
```

![](hill_diversity_es_files/figure-html/ord-phylo-1.png)

``` r

beta_ord_plot(
    table = tse_fung,
    distance = "U",
    q = 1,
    ordination = "PCoA",
    group_col = "Type_of_soil",
    legend_title = "Type of soil",
    diversity = "functional",
    traits = traits_fungi
) + ggplot2::coord_cartesian()
```

![](hill_diversity_es_files/figure-html/ord-func-1.png)

### PERMANOVA y betadisper

[`beta_test_table()`](https://steph0522.github.io/MicroBioMeta/reference/beta_test_table.md)
recibe los mismos argumentos. Un PERMANOVA ([Anderson
2001](#ref-anderson2001permanova)) prueba si los grupos difieren, y
betadisper ([Anderson 2006](#ref-anderson2006distance)) si difiere su
dispersión. Reporta ambos: un PERMANOVA significativo con dispersiones
desiguales puede reflejar diferencias de dispersión, no de posición.

Usamos $`q = 1`$ y el mismo modelo para los tres tipos. En ese orden el
suelo y el tratamiento difieren en todos, y la interacción solo en el
filogenético.

Taxonómica:

``` r

beta_test_table(
    table = tse_fung,
    formula_str = "Type_of_soil * Treatment",
    distance = "U",
    q = 1
)
```

    ##                     Term Df SumOfSqs    R2      F Pr(>F)
    ## 1           Type_of_soil  2    7.073 0.624 59.553  0.001
    ## 2              Treatment  2    0.432 0.038  3.640  0.017
    ## 3 Type_of_soil:Treatment  4    0.503 0.044  2.119  0.076
    ## 4               Residual 56    3.325 0.293     NA     NA
    ## 5                  Total 64   11.334 1.000     NA     NA

Filogenética:

``` r

beta_test_table(
    table = tse_fung,
    formula_str = "Type_of_soil * Treatment",
    distance = "U",
    q = 1,
    diversity = "phylogenetic",
    tree = tree_fungi
)
```

    ##                     Term Df SumOfSqs    R2      F Pr(>F)
    ## 1           Type_of_soil  2    0.059 0.335 18.618  0.001
    ## 2              Treatment  2    0.013 0.074  4.129  0.004
    ## 3 Type_of_soil:Treatment  4    0.016 0.088  2.452  0.013
    ## 4               Residual 56    0.089 0.503     NA     NA
    ## 5                  Total 64    0.177 1.000     NA     NA

Funcional:

``` r

beta_test_table(
    table = tse_fung,
    formula_str = "Type_of_soil * Treatment",
    distance = "U",
    q = 1,
    diversity = "functional",
    traits = traits_fungi
)
```

    ##                     Term Df SumOfSqs    R2      F Pr(>F)
    ## 1           Type_of_soil  2    6.687 0.631 59.536  0.001
    ## 2              Treatment  2    0.400 0.038  3.559  0.013
    ## 3 Type_of_soil:Treatment  4    0.371 0.035  1.652  0.131
    ## 4               Residual 56    3.145 0.297     NA     NA
    ## 5                  Total 64   10.603 1.000     NA     NA

`test = "betadisper"` funciona igual para los tres tipos. Aquí está el
filogenético. En $`q = 1`$ las dispersiones difieren entre tipos de
suelo en los tres, así que lee el PERMANOVA de `Type_of_soil` con eso en
mente.

``` r

beta_test_table(
    table = tse_fung,
    formula_str = "Type_of_soil",
    distance = "U",
    q = 1,
    test = "betadisper",
    diversity = "phylogenetic",
    tree = tree_fungi
)
```

    ##           Term Df Sum Sq Mean Sq     F N.Perm Pr(>F)
    ## 1 Type_of_soil  2  0.015   0.008 7.841    999  0.001
    ## 2    Residuals 62  0.060   0.001    NA     NA     NA

## Referencias

Alberdi, Antton, and M. Thomas P. Gilbert. 2019. “A Guide to the
Application of Hill Numbers to DNA-Based Diversity Analyses.” *Molecular
Ecology Resources* 19 (4): 804–17.
<https://doi.org/10.1111/1755-0998.13014>.

Anderson, Marti J. 2001. “A New Method for Non-Parametric Multivariate
Analysis of Variance.” *Austral Ecology* 26 (1): 32–46.
<https://doi.org/10.1111/j.1442-9993.2001.01070.pp.x>.

Anderson, Marti J. 2006. “Distance-Based Tests for Homogeneity of
Multivariate Dispersions.” *Biometrics* 62 (1): 245–53.
<https://doi.org/10.1111/j.1541-0420.2005.00440.x>.

Bolyen, Evan, Jai Ram Rideout, Matthew R. Dillon, et al. 2019.
“Reproducible, Interactive, Scalable and Extensible Microbiome Data
Science Using QIIME 2.” *Nature Biotechnology* 37 (8): 852–57.
<https://doi.org/10.1038/s41587-019-0209-9>.

Bryant, Jessica A., Christine Lamanna, Hélène Morlon, Andrew J.
Kerkhoff, Brian J. Enquist, and Jessica L. Green. 2008. “Microbes on
Mountainsides: Contrasting Elevational Patterns of Bacterial and Plant
Diversity.” *Proceedings of the National Academy of Sciences* 105
(supplement_1): 11505–11. <https://doi.org/10.1073/pnas.0801920105>.

Chao, Anne, Chun-Huo Chiu, and Lou Jost. 2010. “Phylogenetic Diversity
Measures Based on Hill Numbers.” *Philosophical Transactions of the
Royal Society B: Biological Sciences* 365 (1558): 3599–609.
<https://doi.org/10.1098/rstb.2010.0272>.

Chao, Anne, Chun-Huo Chiu, and Lou Jost. 2014. “Unifying Species
Diversity, Phylogenetic Diversity, Functional Diversity, and Related
Similarity and Differentiation Measures Through Hill Numbers.” *Annual
Review of Ecology, Evolution, and Systematics* 45 (1): 297–324.
<https://doi.org/10.1146/annurev-ecolsys-120213-091540>.

Chao, Anne, Chun-Huo Chiu, Sébastien Villéger, et al. 2019. “An
Attribute-Diversity Approach to Functional Diversity, Functional Beta
Diversity, and Related (Dis)similarity Measures.” *Ecological
Monographs* 89 (2): e01343. <https://doi.org/10.1002/ecm.1343>.

Chao, Anne, Peter A. Henderson, Chun-Huo Chiu, et al. 2021. “Measuring
Temporal Change in Alpha Diversity: A Framework Integrating Taxonomic,
Phylogenetic and Functional Diversity and the iNEXT.3D Standardization.”
*Methods in Ecology and Evolution* 12 (10): 1926–40.
<https://doi.org/10.1111/2041-210X.13682>.

Chao, Anne, Simon Thorn, Chun-Huo Chiu, et al. 2023. “Rarefaction and
Extrapolation with Beta Diversity Under a Framework of Hill Numbers: The
iNEXT.beta3D Standardization.” *Ecological Monographs* 93 (4): e1588.
<https://doi.org/10.1002/ecm.1588>.

Chiu, Chun-Huo, Lou Jost, and Anne Chao. 2014. “Phylogenetic Beta
Diversity, Similarity, and Differentiation Measures Based on Hill
Numbers.” *Ecological Monographs* 84 (1): 21–44.
<https://doi.org/10.1890/12-0960.1>.

Douglas, Gavin M., Vincent J. Maffei, Jesse R. Zaneveld, et al. 2020.
“PICRUSt2 for Prediction of Metagenome Functions.” *Nature
Biotechnology* 38 (6): 685–88.
<https://doi.org/10.1038/s41587-020-0548-6>.

Faith, Daniel P. 1992. “Conservation Evaluation and Phylogenetic
Diversity.” *Biological Conservation* 61 (1): 1–10.
<https://doi.org/10.1016/0006-3207(92)91201-3>.

Hill, M. O. 1973. “Diversity and Evenness: A Unifying Notation and Its
Consequences.” *Ecology* 54 (2): 427–32.
<https://doi.org/10.2307/1934352>.

Jost, Lou. 2007. “Partitioning Diversity into Independent Alpha and Beta
Components.” *Ecology* 88 (10): 2427–39.
<https://doi.org/10.1890/06-1736.1>.

Lozupone, Catherine, and Rob Knight. 2005. “UniFrac: A New Phylogenetic
Method for Comparing Microbial Communities.” *Applied and Environmental
Microbiology* 71 (12): 8228–35.
<https://doi.org/10.1128/AEM.71.12.8228-8235.2005>.

Rao, C. Radhakrishna. 1982. “Diversity and Dissimilarity Coefficients: A
Unified Approach.” *Theoretical Population Biology* 21 (1): 24–43.
<https://doi.org/10.1016/0040-5809(82)90004-1>.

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
    ## [15] MicroBioMeta_0.99.4             BiocStyle_2.40.0               
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] tidyselect_1.2.1    dplyr_1.2.1         farver_2.1.2       
    ##  [4] S7_0.2.2            fastmap_1.2.0       lazyeval_0.2.3     
    ##  [7] digest_0.6.39       lifecycle_1.0.5     cluster_2.1.8.2    
    ## [10] tidytree_0.4.8      magrittr_2.0.5      hillR_0.5.2        
    ## [13] compiler_4.6.1      rlang_1.3.0         sass_0.4.10        
    ## [16] tools_4.6.1         yaml_2.3.12         knitr_1.51         
    ## [19] ggsignif_0.6.4      labeling_0.4.3      S4Arrays_1.12.0    
    ## [22] htmlwidgets_1.6.4   DelayedArray_0.38.2 RColorBrewer_1.1-3 
    ## [25] abind_1.4-8         BiocParallel_1.46.0 withr_3.0.3        
    ## [28] purrr_1.2.2         desc_1.4.3          grid_4.6.1         
    ## [31] ggh4x_0.3.1         ggpubr_1.0.0        ggplot2_4.0.3      
    ## [34] MASS_7.3-65         scales_1.4.0        cli_3.6.6          
    ## [37] vegan_2.7-5         rmarkdown_2.31      crayon_1.5.3       
    ## [40] ragg_1.5.2          treeio_1.36.1       otel_0.2.0         
    ## [43] rstudioapi_0.19.0   ape_5.8-1           cachem_1.1.0       
    ## [46] stringr_1.6.0       splines_4.6.1       parallel_4.6.1     
    ## [49] BiocManager_1.30.27 vctrs_0.7.3         yulab.utils_0.2.4  
    ## [52] Matrix_1.7-5        jsonlite_2.0.0      carData_3.0-6      
    ## [55] bookdown_0.47       car_3.1-5           patchwork_1.3.2    
    ## [58] ggrepel_0.9.8       rstatix_1.1.0       Formula_1.2-5      
    ## [61] systemfonts_1.3.5   tidyr_1.3.2         jquerylib_0.1.4    
    ## [64] glue_1.8.1          pkgdown_2.2.1       codetools_0.2-20   
    ## [67] stringi_1.8.7       gtable_0.3.6        tibble_3.3.1       
    ## [70] pillar_1.11.1       rappdirs_0.3.4      htmltools_0.5.9    
    ## [73] R6_2.6.1            textshaping_1.1.0   evaluate_1.0.5     
    ## [76] lattice_0.22-9      hilldiv3_3.2.1      backports_1.5.1    
    ## [79] broom_1.0.13        bslib_0.11.0        Rcpp_1.1.2         
    ## [82] permute_0.9-10      SparseArray_1.12.2  nlme_3.1-169       
    ## [85] mgcv_1.9-4          xfun_0.60           fs_2.1.0           
    ## [88] pkgconfig_2.0.3
