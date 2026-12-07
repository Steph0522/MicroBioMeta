#' Hill numbers alpha diversity plot
#'
#' Computes the Hill numbers (q = 0, 1, 2) of each sample and plots them as box
#' plots or bar plots, one panel per order q, optionally faceted by one or two
#' metadata variables and with statistical comparisons between groups.
#'
#' @param table A data frame with taxa in rows and samples in columns, or a
#'   \code{(Tree)SummarizedExperiment} (see \code{\link{from_tse}}).
#' The last column must be named `taxonomy`, containing full taxonomic strings.
#' @param metadata A data frame containing sample metadata.
#' Its first column must hold the sample IDs (the column names of `table`).
#' @param type Type of plot: `"boxplot"` (default) or `"barplot"`.
#'   Case-insensitive.
#' @param stat Character or \code{NULL}. Statistical test to compare the groups
#'   within each panel. \code{"wilcox.test"} or \code{"t.test"} compare every
#'   pair of groups, each with its own bracket and p-value
#'   (\code{ggpubr::stat_pwc()}); \code{"kruskal.test"} or \code{"anova"} give
#'   one global p-value per panel. Default \code{NULL} (no test shown).
#' @param p_adjust_method Character. Multiple-testing correction for the
#'   pairwise tests (\code{stat = "wilcox.test"} or \code{"t.test"}), applied
#'   within each panel, any method of \code{stats::p.adjust()}. Default
#'   \code{"holm"}; \code{"none"} uses the raw p-values.
#' @param x_col Character. Name of the column in \code{metadata} for the
#'   x-axis.
#' @param fill_col Character. Name of the column in \code{metadata} for the
#'   fill color.
#' @param facet_by Character. Name of the column in \code{metadata} to facet
#'   the plot by. Optional; \code{NULL} (default) for no facets.
#' @param facet_by2 Character. Name of a second column in \code{metadata} to
#'   facet by. Optional; \code{NULL} (default) for none.
#' @param facet_orientation Character. \code{"horizontal"} (default) puts the
#'   \code{facet_by} facets in columns; \code{"vertical"} in rows.
#'   Case-insensitive.
#' @param palette Character. Palette name: \code{"colorb"} (default,
#'   colorblind-friendly Okabe-Ito), \code{"safe"} (colorblind-friendly CARTO
#'   "Safe"), \code{"earth"} (CARTO "Earth", brown to teal; best for two or
#'   ordered groups), \code{"grey"}, \code{"viridis"} or \code{"brewer"}.
#'   Case-insensitive.
#' @param group_colors Optional character vector of colors, one per group,
#'   named after the groups or in their order. Overrides \code{palette}.
#' @param n_cols Integer. Number of columns of the facet grid. If \code{NULL}
#'   (default), set automatically.
#' @param n_rows Integer. Number of rows of the facet grid. If \code{NULL}
#'   (default), set automatically.
#' @param strip_color Character. Background color of the facet strips (used
#'   when \code{facet_by} is set). Default \code{"grey"}.
#' @param show_legend Logical. If \code{TRUE} (default), the legend is shown.
#' @param legend_title Character. Title of the legend. If \code{NULL}
#'   (default), the legend has no title.
#' @param legend_position Character. Position of the legend: \code{"bottom"}
#'   (default), \code{"top"}, \code{"right"} or \code{"left"}.
#' @param title Character. Plot title. \code{NULL} (default) shows no title.
#' @param x_axis_title Character. Title of the x-axis. Default \code{NULL} (no
#'   title).
#' @param y_axis_title Character. Title of the y-axis. Default \code{NULL}: the
#'   unit of \code{diversity}: \code{"Effective number of features"},
#'   \code{"Effective number of lineages"} or \code{"Effective number of
#'   functional groups"}.
#' @param free_y Logical. Each order q always has its own y-axis scale (q0
#'   is usually much larger than q2). If \code{FALSE} (default), that scale is
#'   shared by all the panels of the same order, so the groups can be compared
#'   across facets. If \code{TRUE}, every panel gets its own scale.
#' @param panel_label_case Character. Case of the panel tags (added to every
#'   panel): \code{"upper"} (default; A, B, C) or \code{"lower"} (a, b, c).
#'   Ignored if \code{panel_labels} is given.
#' @param panel_labels Optional character vector of custom panel tags, one per
#'   panel, used as-is (e.g. \code{c("(a)", "(b)", "(c)")}). Overrides
#'   \code{panel_label_case}.
#' @param panel_label_bold Logical. If \code{TRUE} (default), panel tags are
#'   bold. Set to \code{FALSE} for journals that require plain (non-bold)
#'   panel tags.
#' @param x_label_angle Numeric. Rotation (degrees) of the x-axis labels.
#'   Default \code{0} (horizontal); use \code{45} or \code{90} if they overlap.
#' @param strip_text_bold Logical. If \code{TRUE}, the facet strip labels are
#'   bold. Default \code{FALSE}.
#' @param aspect_ratio Numeric. Aspect ratio (height/width) of each panel.
#'   Default \code{NULL} (automatic).
#' @param save_table Logical. If \code{TRUE}, saves the Hill numbers table as a
#'   tab-delimited file. Default \code{FALSE}.
#'   Nothing is written to disk unless \code{save_table = TRUE}.
#' @param table_filename Character. Name or path of the saved file (used when
#'   \code{save_table = TRUE}). Default \code{"hill.txt"}.
#' @param diversity Character. \code{"taxonomic"} (default, Hill numbers of the
#'   abundances), \code{"phylogenetic"} (needs \code{tree}) or
#'   \code{"functional"} (needs \code{traits}), computed with
#'   \code{hilldiv3::hilldiv()}. Phylogenetic values are effective numbers of
#'   lineages read at one common tree depth (\code{reference = "pool"}), so a
#'   sample can fall slightly below 1. Functional values are effective numbers
#'   of functional groups at the threshold \code{tau}. Case-insensitive.
#' @param tree A rooted \code{phylo} tree (e.g. from \code{ape::read.tree()})
#'   whose tip labels are the taxa of \code{table}. Used when
#'   \code{diversity = "phylogenetic"}.
#' @param traits A data frame with taxa in rows and traits in columns (e.g. the
#'   EC or KO copy numbers predicted per ASV by PICRUSt2), converted to Gower
#'   distances with \code{hilldiv3::traits2dist()}. Used when
#'   \code{diversity = "functional"}.
#' @param tau Numeric. Threshold of functional distinctiveness: taxa at this
#'   distance or more count as different functional groups. \code{NULL}
#'   (default) uses the mean distance between two reads of the pooled samples
#'   (Chao et al. 2019). Used when \code{diversity = "functional"}.
#'
#' @return A ggplot object.
#' @inheritParams from_tse
#' @export
#' @examples
#' table_path <- system.file("extdata", "subset_table_bacteria.txt",
#'     package = "MicroBioMeta")
#' table <- read.delim(table_path, row.names = 1, check.names = FALSE)
#'
#' metadata_path <- system.file("extdata", "subset_metadata_bacteria.txt",
#'     package = "MicroBioMeta")
#' metadata <- read.delim(metadata_path, check.names = FALSE)
#'
#' # Panel tags (A/B/C) are always added (see panel_label_case and
#' # panel_labels to customize their case/format); stat additionally
#' # overlays p-value annotations on each panel

#' alpha_hill_plot(
#'   table            = table,
#'   metadata         = metadata,
#'   type             = "boxplot",
#'   x_col            = "Location",
#'   fill_col         = "Location",
#'   facet_by         = "Treatment",
#'   legend_position  = "top",
#'   stat             = "kruskal.test",
#'   panel_label_case = "upper"
#' )
alpha_hill_plot <- function(
  table,
  metadata,
  type = "boxplot",
  stat = NULL,
  p_adjust_method = "holm",
  x_col,
  fill_col,
  facet_by = NULL,
  facet_by2 = NULL,
  facet_orientation = "horizontal",
  palette = "colorb",
  group_colors = NULL,
  n_cols = NULL,
  n_rows = NULL,
  strip_color = "grey",
  show_legend = TRUE,
  title = NULL,
  legend_title = NULL,
  legend_position = "bottom",
  x_axis_title = NULL,
  y_axis_title = NULL,
  free_y = FALSE,
  panel_label_case = "upper",
  panel_labels = NULL,
  panel_label_bold = TRUE,
  x_label_angle = 0,
  strip_text_bold = FALSE,
  aspect_ratio = NULL,
  save_table = FALSE,
  table_filename = "hill.txt",
  diversity = "taxonomic",
  tree = NULL,
  traits = NULL,
  tau = NULL,
  assay.type = "counts"
) {
    if (methods::is(table, "SummarizedExperiment")) {
        x <- .mbm_input(table, if (!missing(metadata)) metadata, tree,
            assay.type)
        table <- x$table
        metadata <- x$metadata
        tree <- x$tree
    }
    type <- tolower(type)
    facet_orientation <- tolower(facet_orientation)
    palette <- tolower(palette)
    panel_label_case <- tolower(panel_label_case)
    diversity <- tolower(diversity)
    if (is.null(y_axis_title)) {
        y_axis_title <- switch(diversity,
            "taxonomic" = "Effective number of features",
            "phylogenetic" = "Effective number of lineages",
            "functional" = "Effective number of functional groups",
            stop("Invalid diversity. Use 'taxonomic', 'phylogenetic' or ",
                "'functional'.")
        )
    }

    sample_order <- metadata[[1]]
    common_samples <- intersect(colnames(table), sample_order)
    if (length(common_samples) ==
        0) stop("No matching sample names between table and metadata.")

    table <- table[, common_samples, drop = FALSE]
    metadata <- metadata[match(common_samples, metadata[[1]]), , drop = FALSE]

    hill <- if (diversity == "taxonomic") {
        table <- data.frame(t(table))
        data.frame(
            q0 = hillR::hill_taxa(comm = table, q = 0),
            q1 = hillR::hill_taxa(comm = table, q = 1),
            q2 = hillR::hill_taxa(comm = table, q = 2)
        )
    } else {
        .mbm_hill_weighted(table, diversity, tree, traits, tau)
    }
    results <- data.frame(hill, metadata)

    if (save_table) {
        utils::write.table(
            results,
            file = table_filename,
            sep = "\t",
            quote = FALSE,
            row.names = FALSE
        )
        message("Table saved as: ", table_filename)
    }

    results_largo <- tidyr::pivot_longer(
        results,
        cols = dplyr::starts_with("q"),
        names_to = "q",
        values_to = "value"
    )

    colorb_default <- if (nlevels(results[[fill_col]]) ==
        2) .mbm_colors_2group else .mbm_colors
    fill_scale <- if (!is.null(group_colors)) {
        ggplot2::scale_fill_manual(values = group_colors)
    } else {
        switch(palette,
            "colorb" = ggplot2::scale_fill_manual(values = colorb_default),
            "safe" = ggplot2::scale_fill_manual(values =
                .mbm_safe_colors(length(unique(results[[fill_col]])))),
            "earth" = ggplot2::scale_fill_manual(values =
                .mbm_earth_colors(length(unique(results[[fill_col]])))),
            "grey" = ggplot2::scale_fill_grey(start = 0.9, end = 0.3),
            "viridis" = ggplot2::scale_fill_viridis_d(option = "plasma"),
            "brewer" = ggplot2::scale_fill_brewer(palette = "Set2"),
            ggplot2::scale_fill_grey(start = 0.9, end = 0.3)
        )
    }

    # Each order q always keeps its own y scale. free_y = FALSE shares it among
    # the
    # panels of the same order; free_y = TRUE gives every panel its own scale.
    q_labeller <- .mbm_q_labeller(strip_text_bold)

    use_grid_compose <- is.null(facet_by2) &&
        (identical(facet_orientation, "horizontal") || is.null(facet_by))

    facet_config <- if (!is.null(facet_by) && !is.null(facet_by2)) {
        formula_facet <- if (facet_orientation == "horizontal") {
            stats::as.formula(paste(facet_by2, "~", "q +", facet_by))
        } else {
            stats::as.formula(paste("q +", facet_by, "~", facet_by2))
        }

        ggh4x::facet_nested(
            formula_facet,
            nest_line = ggplot2::element_line(colour = "black"),
            scales = "free_y",
            independent = if (free_y || facet_orientation ==
                "horizontal") "y" else "none",
            labeller = ggplot2::labeller(q = q_labeller),
            axes = "x",
            remove_labels = "x"
        )
    } else if (!is.null(facet_by)) {
        formula_facet <- if (facet_orientation == "horizontal") {
            stats::as.formula(paste(facet_by, "~ q"))
        } else {
            stats::as.formula(paste("q ~", facet_by))
        }

        if (free_y) {
            ggh4x::facet_grid2(
                formula_facet,
                scales = "free_y",
                independent = "y",
                labeller = ggplot2::labeller(q = q_labeller),
                axes = "x",
                remove_labels = "x"
            )
        } else {
            ggh4x::facet_grid2(
                formula_facet,
                scales = "free_y",
                labeller = ggplot2::labeller(q = q_labeller),
                axes = "x",
                remove_labels = "x"
            )
        }
    } else {
        ggplot2::facet_wrap(
            ~q,
            ncol = if (facet_orientation == "horizontal") {
                length(unique(results_largo$q))
            } else {
                NULL
            },
            nrow = if (facet_orientation == "vertical") {
                length(unique(results_largo$q))
            } else {
                NULL
            },
            scales = "free_y",
            labeller = q_labeller
        )
    }

    capa_geom <- if (type == "boxplot") {
        ggplot2::geom_boxplot(
            width = 0.5,
            position = ggplot2::position_dodge(width = 0.9)
        )
    } else if (type == "barplot") {
        ggplot2::geom_bar(
            stat = "summary",
            fun = "mean",
            position = ggplot2::position_dodge(width = 0.9),
            width = 0.5,
            color = "black"
        )
    } else {
        stop("Invalid plot type. Use 'boxplot' or 'barplot'.")
    }

    capa_error <- if (type == "barplot") {
        ggplot2::stat_summary(
            fun.data = "mean_sdl",
            fun.args = list(mult = 1),
            geom = "errorbar",
            width = 0.2,
            position = ggplot2::position_dodge(width = 0.9)
        )
    } else {
        NULL
    }

    aspect_ratio_theme <- if (!is.null(aspect_ratio)) {
        ggplot2::theme(aspect.ratio = aspect_ratio)
    } else if (facet_orientation == "horizontal") {
        ggplot2::theme(aspect.ratio = 1.5)
    } else {
        ggplot2::theme(aspect.ratio = 0.7)
    }

    if (use_grid_compose) {
        q_levels <- intersect(c("q0", "q1", "q2"), unique(results_largo$q))
        has_facet_by <- !is.null(facet_by)
        q_in_rows <- !has_facet_by && identical(facet_orientation, "vertical")
        col_levels <- if (q_in_rows) "__all__" else q_levels
        row_levels <- if (has_facet_by) {
            sort(unique(as.character(results_largo[[facet_by]])))
        } else if (q_in_rows) {
            q_levels
        } else {
            "__all__"
        }
        n_rows_grid <- length(row_levels)
        n_cols_grid <- length(col_levels)
        # free_y = FALSE: one scale per order q, shared by its panels
        y_ranges <- if (!free_y) {
            lapply(stats::setNames(q_levels, q_levels), function(i) {
                # leave room above the data for the p-value label
                y_range <- range(results_largo$value[results_largo$q == i],
                    na.rm = TRUE)
                if (!is.null(stat)) y_range[2] <- y_range[2] +
                    diff(y_range) * 0.2
                y_range
            })
        } else {
            NULL
        }
        y_title_cell <- .mbm_row_axis_title(y_axis_title, n_rows_grid)

        panel_letters <- if (!is.null(panel_labels)) {
            panel_labels
        } else if (identical(panel_label_case, "lower")) {
            letters[seq_len(n_rows_grid * n_cols_grid)]
        } else {
            LETTERS[seq_len(n_rows_grid * n_cols_grid)]
        }

        cell_theme <- .mbm_theme(
            legend_position = legend_position,
            extra = ggplot2::theme(
                panel.grid   = ggplot2::element_blank(),
                axis.text.x  = .mbm_x_text(x_label_angle),
                axis.text.y  = ggplot2::element_text(size = 9, color = "black")
            )
        )

        build_cell <- function(row_idx, col_idx) {
            q_val <- if (q_in_rows) row_levels[row_idx] else col_levels[col_idx]
            fb_val <- if (has_facet_by) row_levels[row_idx] else NULL
            cell_data <- results_largo[results_largo$q == q_val, ]
            if (has_facet_by) cell_data <- cell_data[cell_data[[facet_by]] ==
                fb_val, ]

            p_cell <- ggplot2::ggplot(
                cell_data,
                ggplot2::aes(x = .data[[x_col]], y = value,
                    fill = .data[[fill_col]])
            ) +
                capa_geom +
                capa_error +
                fill_scale +
                {
                    if (!is.null(y_ranges)) ggplot2::coord_cartesian(ylim =
                        y_ranges[[q_val]])
                } +
                ggplot2::labs(
                    x = if (row_idx == n_rows_grid) x_axis_title else NULL,
                    y = if (q_in_rows || col_idx == 1) y_title_cell else NULL,
                    fill = legend_title
                ) +
                cell_theme
            if (!is.null(aspect_ratio)) {
                p_cell <- p_cell + ggplot2::theme(aspect.ratio = aspect_ratio)
            }

            if (!is.null(stat)) {
                data_range <- range(cell_data$value, na.rm = TRUE)
                y_val <- data_range[2] + diff(data_range) * 0.12
                x_lvls <- levels(factor(cell_data[[x_col]]))
                x_numeric <- match(cell_data[[x_col]], x_lvls)
                x_center <- mean(range(x_numeric, na.rm = TRUE))
                p_cell <- p_cell +
                    ggplot2::scale_y_continuous(expand =
                        ggplot2::expansion(mult = c(0.05, 0.18))) +
                    .mbm_stat_layer(stat, p_adjust_method,
                        data = cell_data,
                        label.x = x_center, label.y = y_val
                    )
            }
            show_top_strip <- if (q_in_rows) TRUE else row_idx == 1
            show_right_strip <- has_facet_by && col_idx == n_cols_grid

            if (show_top_strip && show_right_strip) {
                p_cell <- p_cell +
                    ggplot2::facet_grid(
                        rows     = ggplot2::vars(.data[[facet_by]]),
                        cols     = ggplot2::vars(q),
                        labeller = ggplot2::labeller(q = q_labeller)
                    ) +
                    ggplot2::theme(
                        strip.background = ggplot2::element_rect(fill =
                            strip_color, color = "black"),
                        strip.text.x = .mbm_strip_text(strip_text_bold,
                            size = 12),
                        strip.text.y = .mbm_strip_text(strip_text_bold,
                            size = 11, angle = -90)
                    )
            } else if (show_top_strip) {
                p_cell <- p_cell +
                    ggplot2::facet_wrap(~q, labeller = q_labeller) +
                    ggplot2::theme(
                        strip.background = ggplot2::element_rect(fill =
                            strip_color, color = "black"),
                        strip.text = .mbm_strip_text(strip_text_bold, size = 12)
                    )
            } else if (show_right_strip) {
                p_cell <- p_cell +
                    ggplot2::facet_grid(rows =
                        ggplot2::vars(.data[[facet_by]])) +
                    ggplot2::theme(
                        strip.background.y = ggplot2::element_rect(fill =
                            strip_color, color = "black"),
                        strip.text.y = .mbm_strip_text(strip_text_bold,
                            size = 11, angle = -90)
                    )
            }

            # every column is a different order q (and scale), so all keep their
            # y-axis labels
            if (row_idx != n_rows_grid) {
                p_cell <- p_cell + ggplot2::theme(
                    axis.text.x  = .mbm_x_text(x_label_angle, colour = NA),
                    axis.ticks.x = ggplot2::element_line(colour = NA)
                )
            }
            p_cell
        }

        plots <- list()
        for (row_idx in seq_len(n_rows_grid)) {
            for (col_idx in seq_len(n_cols_grid)) {
                plots[[length(plots) + 1L]] <- build_cell(row_idx, col_idx)
            }
        }

        p <- .mbm_patchwork_grid(plots,
            ncol = n_cols_grid, tags = panel_letters,
            title = title, show_legend = show_legend,
            legend_position = legend_position,
            tag_bold = panel_label_bold
        )

        return(p)
    }

    p <- ggplot2::ggplot(
        results_largo,
        ggplot2::aes(x = .data[[x_col]], y = value, fill = .data[[fill_col]])
    ) +
        capa_geom +
        capa_error +
        fill_scale +
        facet_config +
        ggplot2::labs(
            title = title,
            x = x_axis_title,
            y = y_axis_title,
            fill = legend_title
        ) +
        .mbm_theme(
            legend_position = if (show_legend) legend_position else "none",
            extra = ggplot2::theme(
                panel.grid       = ggplot2::element_blank(),
                panel.spacing    = grid::unit(0.5, "lines"),
                axis.text.x      = .mbm_x_text(x_label_angle),
                strip.text       = .mbm_strip_text(strip_text_bold),
                strip.background = ggplot2::element_rect(fill = strip_color,
                    color = "black")
            )
        ) +
        aspect_ratio_theme

    if (!is.null(stat)) {
        split_vars <- if (!is.null(facet_by)) c("q", facet_by) else "q"
        p_vals_layers <- results_largo %>%
            dplyr::group_split(dplyr::across(dplyr::all_of(split_vars))) %>%
            lapply(function(.x) {
                data_range <- range(.x$value, na.rm = TRUE)
                y_val <- data_range[2] + diff(data_range) * 0.12

                x_levels <- levels(factor(.x[[x_col]]))
                x_numeric <- match(.x[[x_col]], x_levels)
                x_center <- mean(range(x_numeric, na.rm = TRUE))

                .mbm_stat_layer(stat, p_adjust_method,
                    data = .x,
                    label.x = x_center, label.y = y_val
                )
            })

        p <- p +
            ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult =
                c(0.05, 0.18))) +
            p_vals_layers
    }

    panel_letters <- if (!is.null(panel_labels)) {
        panel_labels
    } else if (identical(panel_label_case, "lower")) {
        letters
    } else {
        LETTERS
    }
    p <- .mbm_facet_tags(p, panel_letters, bold = panel_label_bold)

    return(p)
}
