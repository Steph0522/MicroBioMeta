#' ANCOMBC2 differential abundance bar/heatmap plot
#'
#' Runs ANCOMBC2 on a table and metadata, then visualizes differentially
#' abundant taxa.
#'
#' @param table A data frame with taxa in rows and samples in columns, or a
#'   \code{(Tree)SummarizedExperiment} (see \code{\link{from_tse}}).
#' The last column must be named `taxonomy`, containing full taxonomic strings.
#' @param metadata A data frame containing sample metadata.
#' Its first column must hold the sample IDs (the column names of `table`).
#' @param group_col Character. Name of the column in \code{metadata} that
#'   defines the groups. If it is numeric, it is treated as a continuous
#'   covariate.
#' @param level Character or \code{NULL}. Taxonomic level to agglomerate
#'   to before running \code{ancombc2} (e.g. \code{"genus"}, \code{"family"};
#'   case-insensitive). Default \code{"genus"}. Pass \code{NULL} to skip
#'   agglomeration and run ANCOMBC2 directly on the ASV/OTU/species-level table
#'   (rows of \code{table}, as-is).
#' @param min_prevalence Numeric. Prevalence cut-off passed to \code{ancombc2}
#'   (default \code{0.1}). Lower values retain more taxa.
#' @param p_adjust_method Character. Multiple-testing correction for the
#'   ANCOMBC2 p-values of the taxa (passed to \code{ancombc2()}), any method of
#'   \code{stats::p.adjust()}. Default \code{"holm"}; \code{"none"} uses the raw
#'   p-values. Use \code{"BH"} for a less strict correction with few samples.
#' @param formula Character. Right-hand side of the fixed-effects formula
#'   passed to \code{ancombc2} (e.g. \code{"group + age"}). If \code{NULL}
#'   (default) \code{group_col} is used alone.
#' @param rand_formula Character. Random-effects formula passed to
#'   \code{ancombc2} for mixed models (e.g. \code{"~ 1 | subject_id"}).
#'   Default \code{NULL}.
#' @param ref_level Character. Reference level of \code{group_col}, the
#'   baseline of the comparisons. If \code{NULL} (default), the first factor
#'   level is used (e.g. \code{ref_level = "P2"} compares every other group
#'   against P2).
#' @param diverging_palette Character. Colorblind-friendly diverging palette of
#'   the heatmap (3 or more groups): \code{"BuOr"} (blue-orange, default),
#'   \code{"BuVm"} (blue-vermillion), \code{"BuPk"} (blue-pink), \code{"GnPk"}
#'   (green-pink) or \code{"PuYl"} (purple-yellow). Not used by the bar plot,
#'   which uses \code{bar_colors}.
#' @param x_axis_title,y_axis_title Titles for the x- and y-axis. Default
#'   \code{NULL}: the log fold change of the comparison on x of the bar
#'   plots, and no title otherwise.
#' @param bar_colors Character vector of two colors for the bar plot: the first
#'   for the taxa higher in the non-reference group, the second for those higher
#'   in the reference group. Default \code{c("#56B4E9", "#E69F00")}.
#' @param save_table Logical. If \code{TRUE}, saves the ANCOMBC2 results
#'   table (log fold change, standard error, p- and q-values and \code{diff_}
#'   of each term) as a tab-delimited file. Default \code{FALSE}.
#'   Nothing is written to disk unless \code{save_table = TRUE}.
#' @param table_filename Character. Name or path of the saved file (used when
#'   \code{save_table = TRUE}). Default \code{"ancombc_results.txt"}.
#' @return A ggplot object: a bar plot (2 groups) or a heatmap (3 or more
#'   groups).
#' @inheritParams from_tse
#' @export
#'
#' @examples
#' table_path <- system.file("extdata", "subset_table_bacteria.txt",
#'     package = "MicroBioMeta")
#' table <- read.delim(table_path, row.names = 1, check.names = FALSE)
#'
#' metadata_path <- system.file("extdata", "subset_metadata_bacteria.txt",
#'     package = "MicroBioMeta")
#' metadata <- read.delim(metadata_path, check.names = FALSE)
#'
#' if (requireNamespace("ANCOMBC", quietly = TRUE)) {
#'     ancombc_plot(
#'         table = table,
#'         metadata = metadata,
#'         group_col = "Location",
#'         min_prevalence = 0.3,
#'         p_adjust_method = "BH"
#'     )
#' }
ancombc_plot <- function(table,
                         metadata,
                         group_col,
                         level = "genus",
                         min_prevalence = 0.1,
                         p_adjust_method = "holm",
                         formula = NULL,
                         rand_formula = NULL,
                         ref_level = NULL,
                         diverging_palette = "BuOr",
                         x_axis_title = NULL,
                         y_axis_title = NULL,
                         bar_colors = c("#56B4E9", "#E69F00"),
                         save_table = FALSE,
                         table_filename = "ancombc_results.txt",
                         assay.type = "counts") {
    if (methods::is(table, "SummarizedExperiment")) {
        x <- .mbm_input(table, if (!missing(metadata)) metadata, NULL,
            assay.type)
        table <- x$table
        metadata <- x$metadata
    }
    if (length(bar_colors) < 2) {
        stop("`bar_colors` must have at least 2 colors.")
    }
    if (!requireNamespace("ANCOMBC", quietly = TRUE)) {
        stop(
            "Package 'ANCOMBC' is required but not installed.\n",
            "Install it with: BiocManager::install(\"ANCOMBC\")",
            call. = FALSE
        )
    }
    if (!group_col %in% colnames(metadata)) {
        stop("Column ", group_col, " not found in metadata.")
    }

    if (!is.null(ref_level)) {
        if (!ref_level %in% metadata[[group_col]]) {
            stop("ref_level '", ref_level, "' not found in column '", group_col,
                "'.")
        }
        metadata[[group_col]] <- stats::relevel(factor(metadata[[group_col]]),
            ref = ref_level)
    }

    tax_col <- grep("taxonomy|taxon|taxa", names(table), ignore.case = TRUE)
    if (length(tax_col) != 1) {
        stop("Exactly one taxonomy column expected in 'table'.")
    }

    names(table)[tax_col] <- "taxonomy"
    table$taxonomy <- .mbm_update_phyla(table$taxonomy)

    table_counts <- table %>% dplyr::select(-taxonomy)
    otumat <- as.matrix(table_counts)

    taxa_df <- table %>%
        dplyr::select(Taxon = taxonomy) %>%
        tibble::rownames_to_column(var = "Feature.ID")
    taxmat <- .mbm_parse_taxonomy(taxa_df) %>% as.matrix()

    sample_id_col <- colnames(metadata)[1]

    meta_df <- as.data.frame(metadata)
    rownames(meta_df) <- meta_df[[sample_id_col]]
    meta_df[[sample_id_col]] <- NULL

    common <- intersect(colnames(otumat), rownames(meta_df))
    if (length(common) == 0) {
        stop("No matching sample names between table and metadata.")
    }
    otumat <- otumat[, common, drop = FALSE]
    meta_df <- meta_df[common, , drop = FALSE]

    tax_rank <- NULL
    if (!is.null(level)) {
        tax_rank <- colnames(taxmat)[match(tolower(level),
            tolower(colnames(taxmat)))]
        if (is.na(tax_rank)) {
            stop("level '", level, "' is not one of: ",
                paste(tolower(colnames(taxmat)), collapse = ", "),
                call. = FALSE
            )
        }
    }

    keep <- apply(otumat, 1, stats::var) > 0
    otumat <- otumat[keep, , drop = FALSE]
    taxmat <- taxmat[keep, , drop = FALSE]

    agg_mat <- NULL
    if (!is.null(tax_rank)) {
        lineage <- taxmat[, seq_len(match(tax_rank, colnames(taxmat))),
            drop = FALSE]
        lineage[is.na(lineage)] <- "Unknown"
        lineage[lineage[, tax_rank] == "Unknown", ] <- "Unknown"
        lineage_id <- apply(lineage, 1, paste, collapse = "_")
        agg_mat <- rowsum(otumat, lineage_id)
        rank_of <- lineage[match(rownames(agg_mat), lineage_id), tax_rank]
        single <- rank_of %in% names(which(table(rank_of) == 1))
        rownames(agg_mat)[single] <- rank_of[single]
    }

    fix_formula <- if (is.null(formula)) group_col else formula

    is_continuous_cond <- is.numeric(meta_df[[group_col]])
    if (is_continuous_cond) {
        message(
            "`group_col` ('", group_col, "') is numeric; treating it as a ",
            "continuous covariate (group/struc_zero disabled)."
        )
    }

    ancombc_res <- ANCOMBC::ancombc2(
        data = otumat,
        aggregate_data = agg_mat,
        meta_data = meta_df,
        fix_formula = fix_formula,
        rand_formula = rand_formula,
        p_adj_method = p_adjust_method,
        pseudo_sens = FALSE,
        prv_cut = min_prevalence,
        lib_cut = 1000,
        s0_perc = 0.05,
        group = if (is_continuous_cond) NULL else group_col,
        struc_zero = !is_continuous_cond,
        neg_lb = !is_continuous_cond
    )

    res_prim <- ancombc_res$res

    if (save_table) {
        utils::write.table(res_prim,
            file = table_filename, sep = "\t",
            quote = FALSE, row.names = FALSE
        )
        message("Table saved as: ", table_filename)
    }

    fix_formula_str <- if (is.null(formula)) group_col else formula
    simple_terms <- trimws(unlist(strsplit(gsub("\\*", "+", fix_formula_str),
        "\\+")))
    simple_terms <- unique(simple_terms[nchar(simple_terms) > 0])

    all_terms <- simple_terms
    if (grepl("\\*", fix_formula_str)) {
        inter_vars <- trimws(unlist(strsplit(
            grep("\\*", unlist(strsplit(fix_formula_str, "\\+")), value = TRUE),
            "\\*"
        )))
        inter_label <- paste(inter_vars, collapse = ":")
        all_terms <- c(all_terms, inter_label)
    }

    .make_barplot <- function(res, lfc_col, diff_col, se_col, term, meta_df) {
        cmp_group <- sub(paste0("^lfc_", term), "", lfc_col)
        all_groups <- unique(as.character(meta_df[[term]]))
        ref_group <- all_groups[!all_groups %in% cmp_group][1]
        if (is.na(ref_group)) ref_group <- "reference"

        df <- res %>%
            dplyr::select(taxon, dplyr::all_of(c(lfc_col, diff_col,
                se_col))) %>%
            dplyr::filter(.data[[diff_col]] %in% TRUE) %>%
            dplyr::arrange(.data[[lfc_col]]) %>%
            dplyr::mutate(
                taxon = gsub("_", " ", taxon),
                taxon = factor(taxon, levels = taxon),
                direct = factor(
                    ifelse(.data[[lfc_col]] > 0, cmp_group, ref_group),
                    levels = c(cmp_group, ref_group)
                )
            )

        if (nrow(df) == 0) {
            return(NULL)
        }

        fill_colors <- stats::setNames(bar_colors[seq_len(2)], c(cmp_group,
            ref_group))
        legend_labs <- stats::setNames(
            paste0("Higher in ", c(cmp_group, ref_group)),
            c(cmp_group, ref_group)
        )

        df %>%
            ggplot2::ggplot(ggplot2::aes(
                x = .data[[lfc_col]], y = taxon, fill = direct
            )) +
            ggplot2::geom_col(width = 0.7, color = "black", linewidth = 0.3) +
            ggplot2::geom_errorbar(
                ggplot2::aes(
                    xmin = .data[[lfc_col]] - .data[[se_col]],
                    xmax = .data[[lfc_col]] + .data[[se_col]]
                ),
                width = 0.3, color = "black", linewidth = 0.4, orientation = "y"
            ) +
            ggplot2::geom_vline(xintercept = 0, color = "black",
                linewidth = 0.5) +
            ggplot2::scale_fill_manual(values = fill_colors, name = NULL,
                labels = legend_labs) +
            ggplot2::labs(
                x     = if (is.null(x_axis_title)) paste0("Log fold change (",
                    cmp_group, " vs ", ref_group, ")") else x_axis_title,
                y     = y_axis_title,
                title = paste0("Differential taxa by ", term)
            ) +
            .mbm_theme(
                legend_position = "bottom",
                extra = ggplot2::theme(
                    axis.text.y = ggplot2::element_text(
                        size = 12, face = "italic",
                        color = "black"
                    ),
                    panel.grid = ggplot2::element_blank()
                )
            )
    }
    .make_continuous_barplot <- function(res, lfc_col, diff_col, se_col, term) {
        df <- res %>%
            dplyr::select(taxon, dplyr::all_of(c(lfc_col, diff_col,
                se_col))) %>%
            dplyr::filter(.data[[diff_col]] %in% TRUE) %>%
            dplyr::arrange(.data[[lfc_col]]) %>%
            dplyr::mutate(
                taxon = gsub("_", " ", taxon),
                taxon = factor(taxon, levels = taxon),
                direct = factor(
                    ifelse(.data[[lfc_col]] > 0, "Increases", "Decreases"),
                    levels = c("Increases", "Decreases")
                )
            )

        if (nrow(df) == 0) {
            return(NULL)
        }

        fill_colors <- c(Increases = bar_colors[1], Decreases = bar_colors[2])
        legend_labs <- c(
            Increases = paste0("Increases with ", term),
            Decreases = paste0("Decreases with ", term)
        )

        df %>%
            ggplot2::ggplot(ggplot2::aes(
                x = .data[[lfc_col]], y = taxon, fill = direct
            )) +
            ggplot2::geom_col(width = 0.7, color = "black", linewidth = 0.3) +
            ggplot2::geom_errorbar(
                ggplot2::aes(
                    xmin = .data[[lfc_col]] - .data[[se_col]],
                    xmax = .data[[lfc_col]] + .data[[se_col]]
                ),
                width = 0.3, color = "black", linewidth = 0.4, orientation = "y"
            ) +
            ggplot2::geom_vline(xintercept = 0, color = "black",
                linewidth = 0.5) +
            ggplot2::scale_fill_manual(values = fill_colors, name = NULL,
                labels = legend_labs) +
            ggplot2::labs(
                x     = if (is.null(x_axis_title)) paste0("Log fold change (",
                    term, ")") else x_axis_title,
                y     = y_axis_title,
                title = paste0("Differential taxa by ", term)
            ) +
            .mbm_theme(
                legend_position = "bottom",
                extra = ggplot2::theme(
                    axis.text.y = ggplot2::element_text(
                        size = 12, face = "italic",
                        color = "black"
                    ),
                    panel.grid = ggplot2::element_blank()
                )
            )
    }

    .make_heatmap <- function(res, lfc_cols, diff_cols, term) {
        df_cond <- res %>%
            dplyr::select(taxon, dplyr::all_of(c(diff_cols, lfc_cols)))

        df_sig <- df_cond %>%
            dplyr::filter(dplyr::if_any(dplyr::all_of(diff_cols),
                ~ . %in% TRUE))

        if (nrow(df_sig) == 0) {
            return(NULL)
        }

        df_long <- df_sig %>%
            dplyr::select(taxon, dplyr::all_of(lfc_cols)) %>%
            dplyr::mutate(
                taxon = gsub("_", " ", taxon),
                dplyr::across(dplyr::all_of(lfc_cols), ~ round(.x, 2))
            ) %>%
            tidyr::pivot_longer(
                cols      = dplyr::all_of(lfc_cols),
                names_to  = "comparison",
                values_to = "lfc"
            ) %>%
            dplyr::mutate(
                comparison = sub(paste0("^lfc_", term), "", comparison)
            )

        lim <- ceiling(max(abs(df_long$lfc), na.rm = TRUE))

        df_long %>%
            ggplot2::ggplot(ggplot2::aes(x = comparison, y = taxon,
                fill = lfc)) +
            ggplot2::geom_tile(color = "black") +
            ggplot2::scale_fill_gradient2(
                low = .mbm_div_palettes[[diverging_palette]][1],
                mid = "white",
                high = .mbm_div_palettes[[diverging_palette]][3],
                na.value = "white", midpoint = 0, limit = c(-lim,
                    lim), name = "LFC"
            ) +
            ggplot2::geom_text(ggplot2::aes(label = lfc), size = 3.5) +
            ggplot2::labs(
                x     = x_axis_title,
                y     = y_axis_title,
                title = paste("Log fold changes -", term)
            ) +
            .mbm_theme(
                legend_position = "right",
                extra = ggplot2::theme(
                    axis.text.y = ggplot2::element_text(
                        size = 12, face = "italic",
                        color = "black"
                    ),
                    axis.text.x = ggplot2::element_text(
                        angle = 45, hjust = 1,
                        size = 12, color = "black"
                    )
                )
            )
    }
    plots <- list()

    for (term in all_terms) {
        lfc_t <- grep(paste0("^lfc_", term), names(res_prim), value = TRUE)
        diff_t <- grep(paste0("^diff_", term), names(res_prim), value = TRUE)
        se_t <- grep(paste0("^se_", term), names(res_prim), value = TRUE)

        if (length(lfc_t) == 0) next

        if (length(lfc_t) == 1) {
            p <- if (is.numeric(meta_df[[term]])) {
                .make_continuous_barplot(res_prim, lfc_t, diff_t, se_t, term)
            } else {
                .make_barplot(res_prim, lfc_t, diff_t, se_t, term, meta_df)
            }
        } else {
            p <- .make_heatmap(res_prim, lfc_t, diff_t, term)
        }

        if (!is.null(p)) {
            plots[[term]] <- p
            n_sig <- if (length(lfc_t) == 1) {
                sum(res_prim[[diff_t]] %in% TRUE)
            } else {
                sum(apply(
                    res_prim[, diff_t, drop = FALSE], 1,
                    function(r) any(r %in% TRUE)
                ))
            }
            message(sprintf("Term '%s': %d significant taxa", term, n_sig))
        } else {
            message(sprintf("Term '%s': no significant taxa found - skipped",
                term))
        }
    }

    if (length(plots) == 0) {
        stop(
            "No significantly different taxa found for any term.\n",
            "Try p_adjust_method = 'BH' or lower min_prevalence (current = ",
            min_prevalence, ")."
        )
    }

    if (length(plots) == 1) {
        return(plots[[1]])
    }
    return(plots)
}
