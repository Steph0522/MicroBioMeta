# (Tree)SummarizedExperiment in -> same results as the data frames;
# collapse_table() and merge_feature_taxonomy() return the same class.
make_toy_tse <- function(tree = NULL) {
    toy <- make_toy_community()
    counts <- as.matrix(toy$table[, setdiff(names(toy$table), "taxonomy")])
    samples <- data.frame(Group = toy$metadata$Group,
        row.names = toy$metadata$SampleID)
    TreeSummarizedExperiment::TreeSummarizedExperiment(
        assays = list(counts = counts),
        rowData = data.frame(taxonomy = toy$table$taxonomy,
            row.names = rownames(counts)),
        colData = samples, rowTree = tree
    )
}

test_that("plot/table functions take a TSE as table, with metadata from colData", {
    toy <- make_toy_community()
    tse <- make_toy_tse()
    set.seed(1)
    from_df <- suppressMessages(beta_test_table(toy$table, toy$metadata,
        "Group"))
    set.seed(1)
    from_tse_obj <- suppressMessages(beta_test_table(tse,
        formula_str = "Group"))
    expect_equal(from_tse_obj, from_df)
    expect_s3_class(suppressMessages(alpha_hill_plot(tse, x_col = "Group",
        fill_col = "Group")), "ggplot")
})

test_that("the rowTree is used for phylogenetic Hill numbers", {
    tree <- ape::rtree(8, tip.label = paste0("OTU", 1:8))
    tse <- make_toy_tse(tree)
    expect_s3_class(
        suppressMessages(alpha_hill_plot(tse, x_col = "Group",
            fill_col = "Group",
            diversity = "phylogenetic")),
        "ggplot"
    )
    expect_error(alpha_hill_plot(make_toy_tse(), x_col = "Group",
        fill_col = "Group",
        diversity = "phylogenetic"), "needs `tree`")
})

test_that("collapse_table() returns a TSE for a TSE", {
    toy <- make_toy_community()
    tse <- make_toy_tse()
    out <- collapse_table(tse, level = "phylum")
    df <- collapse_table(toy$table, level = "phylum")$collapsed_table
    expect_s4_class(out, "TreeSummarizedExperiment")
    expect_equal(unname(SummarizedExperiment::assay(out, "counts")),
        unname(as.matrix(df[, colnames(tse)])))
    expect_equal(SummarizedExperiment::rowData(out)$taxonomy, df$taxonomy)
    expect_equal(SummarizedExperiment::colData(out)$Group, tse$Group)
    rel <- collapse_table(tse, level = "phylum", rel_abun = TRUE)
    expect_equal(SummarizedExperiment::assayNames(rel), "relabundance")
    expect_equal(unname(colSums(SummarizedExperiment::assay(rel))), rep(100, 6))
})

test_that("merge_feature_taxonomy() puts the taxonomy in rowData of a TSE", {
    tse <- make_toy_tse()
    SummarizedExperiment::rowData(tse) <- NULL
    tax <- data.frame(taxonomy = paste0("k__B; p__P", 8:1),
        row.names = paste0("OTU", 8:1))
    out <- merge_feature_taxonomy(tse, tax)
    expect_s4_class(out, "TreeSummarizedExperiment")
    expect_equal(SummarizedExperiment::rowData(out)$taxonomy,
        paste0("k__B; p__P", 1:8))
})
