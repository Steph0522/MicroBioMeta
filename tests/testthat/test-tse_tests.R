# Every exported function that takes `assay.type` gives the same result from a
# TreeSummarizedExperiment as from the equivalent table + metadata.
make_tse_toy <- function() {
    set.seed(2)
    n_feat <- 12
    n_samp <- 8
    counts <- matrix(
        stats::rpois(n_feat * n_samp, lambda = 150),
        nrow = n_feat,
        dimnames = list(
            paste0("ASV", seq_len(n_feat)), paste0("S", seq_len(n_samp))
        )
    )
    counts[1:6, 1:4] <- counts[1:6, 1:4] + 300
    counts[7:12, 5:8] <- counts[7:12, 5:8] + 300
    # some absences, so that the incidence-based partitions are not empty
    counts[cbind(c(2, 3, 5, 8, 10, 11), c(5, 6, 8, 1, 2, 4))] <- 0
    phylum <- rep(c("Firmicutes", "Bacteroidota", "Chloroflexi"), each = 4)
    taxonomy <- paste0(
        "d__Bacteria; p__", phylum, "; c__C", rep(1:6, each = 2),
        "; o__O", rep(1:6, each = 2), "; f__F", rep(1:6, each = 2),
        "; g__Genus", seq_len(n_feat)
    )
    metadata <- data.frame(
        SAMPLEID = colnames(counts),
        Group = rep(c("A", "B"), each = 4),
        Batch = rep(c("B1", "B2"), times = 4),
        pH = c(5.1, 5.4, 5.9, 6.0, 6.8, 7.1, 7.3, 7.9),
        Temp = c(12, 14, 13, 15, 18, 19, 21, 20),
        lat = 19 + seq(0, 0.7, by = 0.1),
        lon = -99 + seq(0, 0.7, by = 0.1)
    )
    table <- as.data.frame(counts)
    table$taxonomy <- taxonomy
    tse <- TreeSummarizedExperiment::TreeSummarizedExperiment(
        assays = list(counts = counts),
        rowData = data.frame(taxonomy = taxonomy, row.names = rownames(counts)),
        colData = data.frame(metadata[, -1], row.names = metadata$SAMPLEID)
    )
    list(table = table, metadata = metadata, tse = tse)
}

# Runs `fun` with the table + metadata and with the TSE (same seed) and
# returns both results.
run_both <- function(fun, ..., with_metadata = TRUE) {
    toy <- make_tse_toy()
    set.seed(10)
    from_df <- if (with_metadata) {
        suppressMessages(suppressWarnings(
            fun(toy$table, metadata = toy$metadata, ...)
        ))
    } else {
        suppressMessages(suppressWarnings(fun(toy$table, ...)))
    }
    set.seed(10)
    from_se <- suppressMessages(suppressWarnings(fun(toy$tse, ...)))
    list(df = from_df, se = from_se)
}

# For the heatmaps (grobs), compare the tables they save.
run_both_saved <- function(fun, ...) {
    files <- c(tempfile(fileext = ".txt"), tempfile(fileext = ".txt"))
    on.exit(unlink(files))
    res <- run_both(fun, ..., save_table = TRUE, table_filename = files[1])
    file.rename(files[1], files[2])
    run_both(fun, ..., save_table = TRUE, table_filename = files[1])
    expect_s3_class(res$se, "mbm_heatmap")
    list(
        df = utils::read.delim(files[2], check.names = FALSE),
        se = utils::read.delim(files[1], check.names = FALSE)
    )
}

expect_same_plot <- function(res) {
    expect_s3_class(res$se, "ggplot")
    expect_equal(res$se$data, res$df$data, ignore_attr = TRUE)
}

test_that("composition plots: same result from a TSE", {
    expect_same_plot(run_both(abundance_bar_plot, x_col = "Group", top_n = 5))
    hm <- run_both_saved(abundance_heatmap_plot,
        condition1 = "Group", top_n = 5, draw = FALSE
    )
    expect_equal(hm$se, hm$df)
    skip_if_not_installed("networkD3")
    sk <- run_both(abundance_sankey_plot,
        taxRanks = c("P", "G"), maxn = 5, with_metadata = FALSE
    )
    expect_equal(sk$se$x, sk$df$x)
})

test_that("alpha diversity plots: same result from a TSE", {
    expect_same_plot(run_both(alpha_diversity_plot,
        x_col = "Group", fill_col = "Group"
    ))
    expect_same_plot(run_both(alpha_decay_plot, cont_var = "pH"))
    expect_same_plot(run_both(alpha_hill_corr_plot, with_metadata = FALSE))
})

test_that("beta diversity plots: same result from a TSE", {
    expect_same_plot(run_both(beta_ord_plot,
        distance = "bray", ordination = "PCoA", group_col = "Group"
    ))
    expect_same_plot(run_both(beta_dissimilarity_plot,
        condition1_col = "Group", partition = "shared", family = "jaccard"
    ))
    expect_same_plot(run_both(beta_turnover_plot,
        comparison_condition1 = c("A_vs_B"), condition1_col = "Group"
    ))
    skip_if_not_installed("geosphere")
    expect_same_plot(run_both(beta_decay_plot,
        lat_col = "lat", lon_col = "lon", permutations = 99
    ))
})

test_that("differential abundance plots: same result from a TSE", {
    expect_same_plot(run_both(aldex_volcano_plot,
        group_col = "Group", type = "effect", cond = "A"
    ))
    ah <- run_both_saved(aldex_heatmap_plot,
        group_col = "Group", effect_threshold = 0.1, pval_threshold = NULL,
        draw = FALSE
    )
    expect_equal(ah$se, ah$df)
    expect_same_plot(run_both(ratios_bubble_plot,
        group_col = "Group", condition_A = "A", condition_B = "B", top_n = 5
    ))
    skip_if_not_installed("randomForest")
    expect_same_plot(run_both(random_forest_lollipop_plot,
        variable_to_predict = "Group", top_n = 5
    ))
})

test_that("environmental plots: same result from a TSE", {
    expect_same_plot(run_both(corr_env_abund_plot,
        env_vars = c("pH", "Temp"), level = "phylum"
    ))
    expect_same_plot(run_both(cca_rda_biplot,
        env_vars = c("pH", "Temp"), analysis = "RDA", group_col = "Group"
    ))
})

test_that("venn_plot() and ancombc_plot(): same result from a TSE", {
    skip_if_not_installed("ggvenn")
    expect_same_plot(run_both(venn_plot, merge_by = "Group"))
    skip_if_not_installed("ANCOMBC")
    expect_same_plot(run_both(ancombc_plot,
        group_col = "Group", level = "phylum", min_prevalence = 0
    ))
})

test_that("beta_partition_ord_plot(): same result from a TSE", {
    toy <- make_beta_toy_community()
    counts <- as.matrix(toy$table[, toy$metadata$SampleID])
    tse <- TreeSummarizedExperiment::TreeSummarizedExperiment(
        assays = list(counts = counts),
        rowData = data.frame(
            taxonomy = toy$table$taxonomy, row.names = rownames(counts)
        ),
        colData = data.frame(
            toy$metadata[, -1],
            row.names = toy$metadata$SampleID
        )
    )
    from_df <- suppressMessages(beta_partition_ord_plot(
        toy$table, toy$metadata,
        family = "jaccard", group_col = "Group"
    ))
    from_se <- suppressMessages(beta_partition_ord_plot(
        tse,
        family = "jaccard", group_col = "Group"
    ))
    expect_s3_class(from_se, "ggplot")
    expect_equal(
        ggplot2::ggplot_build(from_se)$data,
        ggplot2::ggplot_build(from_df)$data
    )
})
