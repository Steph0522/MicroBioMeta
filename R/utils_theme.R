# Internal helpers: ggplot2 theme, facet labels and figure layout.

.mbm_patchwork_grid <- function(plots, ncol, tags = NULL, title = NULL,
                                show_legend = TRUE, legend_position = "bottom",
                                tag_bold = TRUE, nrow = NULL, widths = NULL,
                                heights = NULL) {
    p <- patchwork::wrap_plots(plots,
        ncol = ncol, nrow = nrow,
        widths = widths, heights = heights
    ) +
        patchwork::plot_layout(guides = "collect") +
        patchwork::plot_annotation(
            title = title,
            tag_levels = if (!is.null(tags)) {
                list(tags[seq_along(plots)])
            } else {
                NULL
            },
            theme = ggplot2::theme(
                plot.title = ggplot2::element_text(
                    face = "bold", family = "serif",
                    size = 14, hjust = 0.5
                )
            )
        )
    p & ggplot2::theme(
        legend.position = if (show_legend) legend_position else "none",
        plot.tag = ggplot2::element_text(
            family = "serif", size = 14,
            face = if (tag_bold) "bold" else "plain"
        )
    )
}

.mbm_row_axis_title <- function(title, n_rows, width = 18) {
    if (n_rows > 1 && is.character(title) && length(title) == 1 &&
        nchar(title) > width) {
        paste(strwrap(title, width = width), collapse = "\n")
    } else {
        title
    }
}

.mbm_facet_tags <- function(p, tags, bold = TRUE) {
    layout <- ggplot2::ggplot_build(p)$layout$layout
    layout <- layout[order(layout$ROW, layout$COL), , drop = FALSE]
    facet_vars <- setdiff(names(layout), c(
        "PANEL", "ROW", "COL", "SCALE_X", "SCALE_Y",
        "AXIS_X", "AXIS_Y", "COORD"
    ))
    tag_df <- layout[, facet_vars, drop = FALSE]
    tag_df$.tag <- tags[seq_len(nrow(tag_df))]
    p + ggplot2::geom_text(
        data = tag_df,
        mapping = ggplot2::aes(x = -Inf, y = Inf, label = .tag),
        inherit.aes = FALSE, hjust = -0.4, vjust = 1.4,
        family = "serif", size = 4.5, fontface = if (bold) "bold" else "plain"
    )
}

.mbm_theme <- function(legend_position = "bottom", extra = NULL) {
    base <- .mbm_base_theme() +
        ggplot2::theme(legend.position = legend_position)
    if (!is.null(extra)) base <- base + extra
    base
}

.mbm_cache <- new.env(parent = emptyenv())

.mbm_base_theme <- function() {
    if (is.null(.mbm_cache$theme)) .mbm_cache$theme <- .mbm_build_theme()
    .mbm_cache$theme
}

.mbm_build_theme <- function() {
    ggplot2::theme_bw(base_family = "serif") +
        ggplot2::theme(
            plot.title = ggplot2::element_text(
                hjust = 0.5, face = "bold",
                size = 14, color = "black"
            ),
            plot.subtitle = ggplot2::element_text(
                hjust = 0.5, size = 12,
                color = "black"
            ),
            axis.text.x = ggplot2::element_text(size = 12, color = "black"),
            axis.text.y = ggplot2::element_text(size = 12, color = "black"),
            axis.title.x = ggplot2::element_text(size = 14, color = "black",
                margin = ggplot2::margin(t = 8)),
            axis.title.y = ggplot2::element_text(size = 14, color = "black"),
            legend.title = ggplot2::element_text(
                size = 14, face = "bold",
                color = "black"
            ),
            legend.text = ggplot2::element_text(size = 12, color = "black"),
            strip.text = ggplot2::element_text(
                size = 12, face = "bold",
                color = "black"
            ),
            strip.background = ggplot2::element_rect(
                fill = "white",
                color = "black"
            ),
            panel.grid.minor = ggplot2::element_blank()
        )
}

.mbm_x_text <- function(angle = 0, colour = "black", size = 12) {
    ggplot2::element_text(
        angle = angle,
        hjust = if (angle == 0) 0.5 else 1,
        vjust = if (angle == 0) 0.5 else 1,
        size  = size,
        color = colour
    )
}

.mbm_strip_text <- function(bold = FALSE, size = 12, angle = NULL,
    colour = "black") {
    ggplot2::element_text(
        size   = size,
        face   = if (bold) "bold" else "plain",
        family = "serif",
        color  = colour,
        angle  = angle
    )
}

.mbm_q_labels <- c(
    q0 = 'bolditalic(q)*bold("=0")',
    q1 = 'bolditalic(q)*bold("=1")',
    q2 = 'bolditalic(q)*bold("=2")'
)

.mbm_q_labels_plain <- c(
    q0 = 'italic(q)*"=0"',
    q1 = 'italic(q)*"=1"',
    q2 = 'italic(q)*"=2"'
)

.mbm_q_labeller <- function(bold = FALSE) {
    ggplot2::as_labeller(
        if (bold) .mbm_q_labels else .mbm_q_labels_plain,
        default = ggplot2::label_parsed
    )
}
