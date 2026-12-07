# Collapse table

Collapses an abundance table to a taxonomic level (e.g. genus, family,
phylum), summing the counts of the features that share the same
taxonomy. Features not resolved to that level keep their deepest
assigned rank and are also summed when they share the same taxonomy.
Optionally converts the counts to relative abundance and saves the
collapsed table.

## Usage

``` r
collapse_table(
  table,
  level = "genus",
  rel_abun = FALSE,
  save_table = FALSE,
  table_filename = "collapsed_table.txt",
  assay.type = "counts"
)
```

## Arguments

- table:

  A data frame with taxa in rows and samples in columns, or a
  `(Tree)SummarizedExperiment` (see
  [`from_tse`](https://steph0522.github.io/MicroBioMeta/reference/from_tse.md)).
  The last column must be named `taxonomy`, containing full taxonomic
  strings. All the other columns are taken as samples, in the order of
  the table.

- level:

  Character. Taxonomic level: `"kingdom"`, `"phylum"`, `"class"`,
  `"order"`, `"family"`, `"genus"` (default) or `"species"`.
  Case-insensitive.

- rel_abun:

  Logical. If `TRUE`, converts the counts to relative abundance (%) per
  sample. Default `FALSE`.

- save_table:

  Logical. If `TRUE`, saves the collapsed table as a tab-delimited file.
  Default `FALSE`. Nothing is written to disk unless
  `save_table = TRUE`.

- table_filename:

  Character. Name or path of the saved file (used when
  `save_table = TRUE`). Default `"collapsed_table.txt"`.

- assay.type:

  Character. Name of the assay with the counts, used when the input is a
  `(Tree)SummarizedExperiment`. Default `"counts"`.

## Value

A list with two elements: `collapsed_table` (wide format, one row per
collapsed taxon) and `long_format` (the same data pivoted to one row per
taxon/sample combination). If `table` is a `(Tree)SummarizedExperiment`,
an object of the same class instead, with the collapsed counts (assay
`assay.type`, or `"relabundance"` if `rel_abun = TRUE`), the ranks and
the taxonomy string in `rowData` and the `colData` of the input (the
tree is dropped).

## Details

For a `TreeSummarizedExperiment`,
[`mia::agglomerateByRank()`](https://microbiome.github.io/mia/reference/agglomerate-methods.html)
does a similar job. By default,
[`agglomerateByRank()`](https://microbiome.github.io/mia/reference/agglomerate-methods.html)
removes the features that are not assigned at the requested rank, while
`collapse_table()` keeps them at their deepest assigned rank, so no
reads are lost; `agglomerateByRank(empty.rm = FALSE)` gives the same
grouping. `collapse_table()` also works on plain tables and uses the
same taxonomy parsing as the rest of MicroBioMeta. Users working in mia
can use
[`agglomerateByRank()`](https://microbiome.github.io/mia/reference/agglomerate-methods.html)
and pass the result to any MicroBioMeta function.

## Examples

``` r
table_path <- system.file("extdata", "subset_table_bacteria.txt",
    package = "MicroBioMeta")
table <- read.delim(table_path, row.names = 1, check.names = FALSE)

collapse_table(
    table      = table,
    level      = "genus",
    rel_abun   = FALSE,
    save_table = FALSE
)
#> $collapsed_table
#>                                                                                                                                                              taxonomy
#> 7d3b39e8c0f0fdcb81b0c898a98c38f9                                                                                                                          d__Bacteria
#> 5c31570f706752fa4f7851aca5b5c291                 d__Bacteria; p__Abditibacteriota; c__Abditibacteria; o__Abditibacteriales; f__Abditibacteriaceae; g__Abditibacterium
#> 2877cf981b128a18f788ba5437c1afa6                                                                                   d__Bacteria; p__Acidobacteriota; c__Acidobacteriae
#> 6a5e71c8b86a52ab1dd5e61164103940                             d__Bacteria; p__Acidobacteriota; c__Acidobacteriae; o__Bryobacterales; f__Bryobacteraceae; g__Bryobacter
#> 25641b0b803c7d8493ebc02cb104bf3d                                               d__Bacteria; p__Acidobacteriota; c__Acidobacteriae; o__PAUC26f; f__PAUC26f; g__PAUC26f
#> 8844d70dd1fdb96f2a7faa65bccf78c6                  d__Bacteria; p__Acidobacteriota; c__Acidobacteriae; o__Solibacterales; f__Solibacteraceae; g__Candidatus_Solibacter
#> 371b855afa8bed030e86ec78241b01a3                                                     d__Bacteria; p__Acidobacteriota; c__Blastocatellia; o__11-24; f__11-24; g__11-24
#> 6bbd12b392461134369d835715cd2765                                        d__Bacteria; p__Acidobacteriota; c__Blastocatellia; o__Blastocatellales; f__Blastocatellaceae
#> d0c180a47378d414a1d088ac14db236c                        d__Bacteria; p__Acidobacteriota; c__Blastocatellia; o__Blastocatellales; f__Blastocatellaceae; g__Aridibacter
#> a072a588b3940fab3b227e4901c40f7f                      d__Bacteria; p__Acidobacteriota; c__Blastocatellia; o__Blastocatellales; f__Blastocatellaceae; g__Blastocatella
#> 977a3523051e6b23da6221dbde795b34                         d__Bacteria; p__Acidobacteriota; c__Blastocatellia; o__Blastocatellales; f__Blastocatellaceae; g__uncultured
#> 1c3adc87d2e93b08e576953508eb680d                                                  d__Bacteria; p__Acidobacteriota; c__Blastocatellia; o__DS-100; f__DS-100; g__DS-100
#> 74eb0ddf379b00c5032b18fb9fbf1f32                                 d__Bacteria; p__Acidobacteriota; c__Blastocatellia; o__Pyrinomonadales; f__Pyrinomonadaceae; g__RB41
#> c335b34a15db7d532f511e6c952abe62                                          d__Bacteria; p__Acidobacteriota; c__Holophagae; o__Subgroup_7; f__Subgroup_7; g__Subgroup_7
#> 0c78285397fb853a0e39069213510c54                                      d__Bacteria; p__Acidobacteriota; c__Subgroup_11; o__Subgroup_11; f__Subgroup_11; g__Subgroup_11
#> 779dec6de9c6a8b7df28fc8ec3c75bee                                      d__Bacteria; p__Acidobacteriota; c__Subgroup_18; o__Subgroup_18; f__Subgroup_18; g__Subgroup_18
#> 5526624b473bb1f0541dc6fb95c98678                                      d__Bacteria; p__Acidobacteriota; c__Subgroup_25; o__Subgroup_25; f__Subgroup_25; g__Subgroup_25
#> 649e7fa7b9ce5c5472d34675ed643639                                          d__Bacteria; p__Acidobacteriota; c__Subgroup_5; o__Subgroup_5; f__Subgroup_5; g__Subgroup_5
#> a9c5addeea542953d1bae4d30d599b02         d__Bacteria; p__Acidobacteriota; c__Thermoanaerobaculia; o__Thermoanaerobaculales; f__Thermoanaerobaculaceae; g__Subgroup_10
#> 68291fb3b2558d438da4810961c8d53a d__Bacteria; p__Acidobacteriota; c__Thermoanaerobaculia; o__Thermoanaerobaculales; f__Thermoanaerobaculaceae; g__Thermoanaerobaculum
#> 9c5d92bfefc7a190b93d5b9a6a77697b                                 d__Bacteria; p__Acidobacteriota; c__Vicinamibacteria; o__Subgroup_17; f__Subgroup_17; g__Subgroup_17
#>                                  3.16RI 2.14RO 3.10RO 3.10RI 4.16RI 1.8RO 4.1RI
#> 7d3b39e8c0f0fdcb81b0c898a98c38f9      0      0     24     49      0    10     4
#> 5c31570f706752fa4f7851aca5b5c291      2      3      0      0     15     0     0
#> 2877cf981b128a18f788ba5437c1afa6      0      0      0      0      9     0     5
#> 6a5e71c8b86a52ab1dd5e61164103940     13      0     23     40     71     6     0
#> 25641b0b803c7d8493ebc02cb104bf3d      0      0      0      0      3     0     0
#> 8844d70dd1fdb96f2a7faa65bccf78c6      0      0      0      0      0     0    41
#> 371b855afa8bed030e86ec78241b01a3      6      0      0     11     13     0     4
#> 6bbd12b392461134369d835715cd2765     25      0     39     50    183     8    62
#> d0c180a47378d414a1d088ac14db236c      0      0      0      0     23     0     0
#> a072a588b3940fab3b227e4901c40f7f      0      0      0      0      0     0     0
#> 977a3523051e6b23da6221dbde795b34      0      0      0      0      0     0     0
#> 1c3adc87d2e93b08e576953508eb680d      0      0      0      0      0     0     0
#> 74eb0ddf379b00c5032b18fb9fbf1f32     14      0     28      0     55    11    35
#> c335b34a15db7d532f511e6c952abe62      0      0      0     24     19     7     0
#> 0c78285397fb853a0e39069213510c54      0      0      0      0      0     0     0
#> 779dec6de9c6a8b7df28fc8ec3c75bee      0      0      7     12      0     0     0
#> 5526624b473bb1f0541dc6fb95c98678      0      0      0      0      0     0     2
#> 649e7fa7b9ce5c5472d34675ed643639      0      0      0     18     13     0     0
#> a9c5addeea542953d1bae4d30d599b02      0      0      0     33     67     0    36
#> 68291fb3b2558d438da4810961c8d53a      0      0      0      0      0     2     0
#> 9c5d92bfefc7a190b93d5b9a6a77697b      0      0     28     34     60     0    46
#>                                  4.1RO 2.16RI 1.2RI 1.2RO 2.10RO 4.18RI 2.10RI
#> 7d3b39e8c0f0fdcb81b0c898a98c38f9     0     42     0     0      4      0      4
#> 5c31570f706752fa4f7851aca5b5c291     0      0     0     0      0      0      0
#> 2877cf981b128a18f788ba5437c1afa6     0      0     0     0      0      0      0
#> 6a5e71c8b86a52ab1dd5e61164103940     0     31    21    22      9     30     20
#> 25641b0b803c7d8493ebc02cb104bf3d     0      0     0     0      0      0      0
#> 8844d70dd1fdb96f2a7faa65bccf78c6     0      0     0     0      0      0      0
#> 371b855afa8bed030e86ec78241b01a3     0      4     0     0      0      0      0
#> 6bbd12b392461134369d835715cd2765     0     45    22    33     18     35     31
#> d0c180a47378d414a1d088ac14db236c     0      0     0     0      0      0      0
#> a072a588b3940fab3b227e4901c40f7f     0      0     0     0      0      0      0
#> 977a3523051e6b23da6221dbde795b34     0      0     0     0      0      0      0
#> 1c3adc87d2e93b08e576953508eb680d     0      0     0     0      0      0      0
#> 74eb0ddf379b00c5032b18fb9fbf1f32     0     25    20    15      0     27     16
#> c335b34a15db7d532f511e6c952abe62     0      0     6     4      0      0      5
#> 0c78285397fb853a0e39069213510c54     0      0     0     0      0      0      0
#> 779dec6de9c6a8b7df28fc8ec3c75bee     0      0     0     0      0      0      0
#> 5526624b473bb1f0541dc6fb95c98678     0      0     0     0      0      0      0
#> 649e7fa7b9ce5c5472d34675ed643639     0      6     0     0      0     10      0
#> a9c5addeea542953d1bae4d30d599b02     0     12     0     0      7      0      0
#> 68291fb3b2558d438da4810961c8d53a     0      0     0     0      0      0      0
#> 9c5d92bfefc7a190b93d5b9a6a77697b     0     16     0    10     13     13     23
#>                                  3.7RO 3.7RI 7.9RI 4.12RO 7.1RI 7.23RI 7.23RO
#> 7d3b39e8c0f0fdcb81b0c898a98c38f9     0    22     0      0    25     23      0
#> 5c31570f706752fa4f7851aca5b5c291     0     0    10      0     0      0      0
#> 2877cf981b128a18f788ba5437c1afa6     0     0     0      0     0      0      0
#> 6a5e71c8b86a52ab1dd5e61164103940     0    25    67      0    39     61      0
#> 25641b0b803c7d8493ebc02cb104bf3d     0     0     0      0     0      0      0
#> 8844d70dd1fdb96f2a7faa65bccf78c6     0     0     0      0     7      0      0
#> 371b855afa8bed030e86ec78241b01a3     0     2     2      0     0      0      0
#> 6bbd12b392461134369d835715cd2765    23    44   128     37    85     60     25
#> d0c180a47378d414a1d088ac14db236c     0     0     0      0     0      6      0
#> a072a588b3940fab3b227e4901c40f7f     0     0    20      0     0      0      0
#> 977a3523051e6b23da6221dbde795b34     0     0     0      0     0      0      0
#> 1c3adc87d2e93b08e576953508eb680d     0     0     8      0     0      0      0
#> 74eb0ddf379b00c5032b18fb9fbf1f32     0    26    29      7    19     44     12
#> c335b34a15db7d532f511e6c952abe62     0     5    31      2    26      0      0
#> 0c78285397fb853a0e39069213510c54     0     0     0      0     0      0      0
#> 779dec6de9c6a8b7df28fc8ec3c75bee     0     0     0      0     0      0      0
#> 5526624b473bb1f0541dc6fb95c98678     0     4     0      0     0      0      0
#> 649e7fa7b9ce5c5472d34675ed643639     0     0     0      0     0      8      0
#> a9c5addeea542953d1bae4d30d599b02     6     0    19     20    24     16      0
#> 68291fb3b2558d438da4810961c8d53a     0     0     0      0     0      0      0
#> 9c5d92bfefc7a190b93d5b9a6a77697b     9     0    23      9    22     24      0
#>                                  4.18RO 2.13RI 5.14RI 5.14RO 6.13RO 1.8RI
#> 7d3b39e8c0f0fdcb81b0c898a98c38f9      0     20     36     21     38     0
#> 5c31570f706752fa4f7851aca5b5c291      0      0      0      7      0     5
#> 2877cf981b128a18f788ba5437c1afa6      0      0      8     36      0    23
#> 6a5e71c8b86a52ab1dd5e61164103940      6     28     50      0      0     0
#> 25641b0b803c7d8493ebc02cb104bf3d      0      0      0      0      0     0
#> 8844d70dd1fdb96f2a7faa65bccf78c6      0      0      0      0      0     0
#> 371b855afa8bed030e86ec78241b01a3      0      0      8      0      0     0
#> 6bbd12b392461134369d835715cd2765      9     27     29    104      0    41
#> d0c180a47378d414a1d088ac14db236c      0      0      0      0      0     0
#> a072a588b3940fab3b227e4901c40f7f      0      0      0      0      0     0
#> 977a3523051e6b23da6221dbde795b34      0      0      0      0      0     0
#> 1c3adc87d2e93b08e576953508eb680d      0      0      0      5      0     0
#> 74eb0ddf379b00c5032b18fb9fbf1f32      0     41     50     18      0     0
#> c335b34a15db7d532f511e6c952abe62      0      0     49      0      0     0
#> 0c78285397fb853a0e39069213510c54      0      0      0      8      0     0
#> 779dec6de9c6a8b7df28fc8ec3c75bee      0      0      0      0      0     0
#> 5526624b473bb1f0541dc6fb95c98678      0      0      2      0      0     0
#> 649e7fa7b9ce5c5472d34675ed643639      3      0     35      0      0     0
#> a9c5addeea542953d1bae4d30d599b02      0     12      7     40      0     0
#> 68291fb3b2558d438da4810961c8d53a      0      0      0      0      0     0
#> 9c5d92bfefc7a190b93d5b9a6a77697b      3     18     35     26      0     0
#>                                  3.13RI 5.8RO 3.13RO 5.8RI 2.11RI 2.3RI 6.16RO
#> 7d3b39e8c0f0fdcb81b0c898a98c38f9      0     0      0     5      0     0     11
#> 5c31570f706752fa4f7851aca5b5c291      0     0      0     0      0     0      0
#> 2877cf981b128a18f788ba5437c1afa6      0     0      0     0      0     0      0
#> 6a5e71c8b86a52ab1dd5e61164103940     12     8      0    42      0    20     18
#> 25641b0b803c7d8493ebc02cb104bf3d      0     0      0     0      0     0      0
#> 8844d70dd1fdb96f2a7faa65bccf78c6      0     0      0     0      0     0      0
#> 371b855afa8bed030e86ec78241b01a3      0     0      0     0      3     0      5
#> 6bbd12b392461134369d835715cd2765     27    22      0    35     25    36     21
#> d0c180a47378d414a1d088ac14db236c      0     0      0     0      0     0      0
#> a072a588b3940fab3b227e4901c40f7f      0     0      0     0      0     0      0
#> 977a3523051e6b23da6221dbde795b34      0     0      0     0      0     0      0
#> 1c3adc87d2e93b08e576953508eb680d      0     0      0     2      0     0      0
#> 74eb0ddf379b00c5032b18fb9fbf1f32      0    10      5    19     37    11     23
#> c335b34a15db7d532f511e6c952abe62      0    10      0     0      0     6      0
#> 0c78285397fb853a0e39069213510c54      0     0      0     0      0     0      0
#> 779dec6de9c6a8b7df28fc8ec3c75bee      0     0      0     0      0     0      0
#> 5526624b473bb1f0541dc6fb95c98678      0     0      0     0      0     0      0
#> 649e7fa7b9ce5c5472d34675ed643639      4     0      0     7      0     0      0
#> a9c5addeea542953d1bae4d30d599b02     11    16      0     7      7     0      0
#> 68291fb3b2558d438da4810961c8d53a      0     0      0     0      0     0      0
#> 9c5d92bfefc7a190b93d5b9a6a77697b      9    12      8    27     26     0     10
#>                                  6.16RI 2.7RI 2.11RO 2.7RO 2.15RO 2.15RI 3.14RO
#> 7d3b39e8c0f0fdcb81b0c898a98c38f9      0     5      0     0      0     21      8
#> 5c31570f706752fa4f7851aca5b5c291      0    14      0     0      0      0      0
#> 2877cf981b128a18f788ba5437c1afa6      0     0      0     0      0      5      0
#> 6a5e71c8b86a52ab1dd5e61164103940     26    54      0     8      0     42     11
#> 25641b0b803c7d8493ebc02cb104bf3d      0     0      0     0      0      0      0
#> 8844d70dd1fdb96f2a7faa65bccf78c6      0     0      0     0      0     16      0
#> 371b855afa8bed030e86ec78241b01a3     12     5      0     0      0     10      0
#> 6bbd12b392461134369d835715cd2765    117   121      5     9     15     71      9
#> d0c180a47378d414a1d088ac14db236c      0    22      0     0      0      0      0
#> a072a588b3940fab3b227e4901c40f7f      0     0      0     0      0      0      0
#> 977a3523051e6b23da6221dbde795b34      0     0      0     0      0      0      0
#> 1c3adc87d2e93b08e576953508eb680d      0     6      0     0      0      0      0
#> 74eb0ddf379b00c5032b18fb9fbf1f32      0    34      0    10     10     61      0
#> c335b34a15db7d532f511e6c952abe62     10    25      0     0      0      0      0
#> 0c78285397fb853a0e39069213510c54      0     0      0     0      0      0      0
#> 779dec6de9c6a8b7df28fc8ec3c75bee      0     0      0     0      0      0      0
#> 5526624b473bb1f0541dc6fb95c98678      0     0      0     0      0      7      0
#> 649e7fa7b9ce5c5472d34675ed643639      0     0      0     0      0     17      0
#> a9c5addeea542953d1bae4d30d599b02     13    31      0     0      2      0      4
#> 68291fb3b2558d438da4810961c8d53a      0     0      0     0      0      0      0
#> 9c5d92bfefc7a190b93d5b9a6a77697b     22    28      0    10      5     22      0
#>                                  3.14RI 3.16RO 4.16RO 7.1RO 6.13RI
#> 7d3b39e8c0f0fdcb81b0c898a98c38f9      0     18     28     0     21
#> 5c31570f706752fa4f7851aca5b5c291      0      0      0     0      0
#> 2877cf981b128a18f788ba5437c1afa6      0      0      0     0      0
#> 6a5e71c8b86a52ab1dd5e61164103940      0     35      0     0     22
#> 25641b0b803c7d8493ebc02cb104bf3d      0      0      0     0      0
#> 8844d70dd1fdb96f2a7faa65bccf78c6      0      0      0     0      0
#> 371b855afa8bed030e86ec78241b01a3      7      5      0     0     12
#> 6bbd12b392461134369d835715cd2765     11     73      0     0     42
#> d0c180a47378d414a1d088ac14db236c      0      0      0     0      0
#> a072a588b3940fab3b227e4901c40f7f      0      0      0     0      0
#> 977a3523051e6b23da6221dbde795b34      0      0      0     0      5
#> 1c3adc87d2e93b08e576953508eb680d      0      0      0     0      0
#> 74eb0ddf379b00c5032b18fb9fbf1f32      6     20      6     0     44
#> c335b34a15db7d532f511e6c952abe62      0      0      0     0      9
#> 0c78285397fb853a0e39069213510c54      0      0      0     0      0
#> 779dec6de9c6a8b7df28fc8ec3c75bee      0      0      0     0      0
#> 5526624b473bb1f0541dc6fb95c98678      0      0      0     0      0
#> 649e7fa7b9ce5c5472d34675ed643639      0     15      0     0      0
#> a9c5addeea542953d1bae4d30d599b02      6     28      0     0      0
#> 68291fb3b2558d438da4810961c8d53a      0      0      0     0      0
#> 9c5d92bfefc7a190b93d5b9a6a77697b      6     25      0     0     23
#>  [ reached 'max' / getOption("max.print") -- omitted 452 rows ]
#> 
#> $long_format
#> # A tibble: 21,758 × 3
#>    taxonomy    SAMPLEID Counts
#>    <chr>       <chr>     <int>
#>  1 d__Bacteria 3.16RI        0
#>  2 d__Bacteria 2.14RO        0
#>  3 d__Bacteria 3.10RO       24
#>  4 d__Bacteria 3.10RI       49
#>  5 d__Bacteria 4.16RI        0
#>  6 d__Bacteria 1.8RO        10
#>  7 d__Bacteria 4.1RI         4
#>  8 d__Bacteria 4.1RO         0
#>  9 d__Bacteria 2.16RI       42
#> 10 d__Bacteria 1.2RI         0
#> # ℹ 21,748 more rows
#> 
```
