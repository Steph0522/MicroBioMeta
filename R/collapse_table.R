#' Collapse table
#'
#' Collapses an abundance table to a taxonomic level (e.g. genus, family,
#' phylum), summing the counts of the features that share the same taxonomy.
#' Features not resolved to that level keep their deepest assigned rank and are
#' also summed when they share the same taxonomy. Optionally
#' converts the counts to relative abundance and saves the collapsed table.
#'
#' @param table A data frame with taxa in rows and samples in columns, or a
#'   \code{(Tree)SummarizedExperiment} (see \code{\link{from_tse}}).
#' The last column must be named `taxonomy`, containing full taxonomic strings.
#' All the other columns are taken as samples, in the order of the table.
#' @param level Character. Taxonomic level: \code{"kingdom"}, \code{"phylum"},
#'   \code{"class"}, \code{"order"}, \code{"family"}, \code{"genus"} (default)
#'   or \code{"species"}. Case-insensitive.
#' @param rel_abun Logical. If \code{TRUE}, converts the counts to relative
#'   abundance (%) per sample. Default \code{FALSE}.
#' @param save_table Logical. If \code{TRUE}, saves the collapsed table as a
#'   tab-delimited file. Default \code{FALSE}.
#'   Nothing is written to disk unless \code{save_table = TRUE}.
#' @param table_filename Character. Name or path of the saved file (used when
#'   \code{save_table = TRUE}). Default \code{"collapsed_table.txt"}.
#' @return A list with two elements: \code{collapsed_table} (wide format,
#'   one row per collapsed taxon) and \code{long_format} (the same data
#'   pivoted to one row per taxon/sample combination). If \code{table} is a
#'   \code{(Tree)SummarizedExperiment}, an object of the same class instead,
#'   with the collapsed counts (assay \code{assay.type}, or
#'   \code{"relabundance"} if \code{rel_abun = TRUE}), the ranks and the
#'   taxonomy string in \code{rowData} and the \code{colData} of the input
#'   (the tree is dropped).
#' @details For a \code{TreeSummarizedExperiment},
#'   \code{mia::agglomerateByRank()} does a similar job. By default,
#'   \code{agglomerateByRank()} removes the
#'   features that are not assigned at the requested rank, while
#'   \code{collapse_table()} keeps them at their deepest assigned rank, so no
#'   reads are lost; \code{agglomerateByRank(empty.rm = FALSE)} gives the same
#'   grouping. \code{collapse_table()} also works on plain tables and uses the
#'   same taxonomy parsing as the rest of MicroBioMeta. Users working in
#'   \pkg{mia} can use \code{agglomerateByRank()} and pass the result to any
#'   MicroBioMeta function.
#' @inheritParams from_tse
#' @export
#' @examples
#' table_path <- system.file("extdata", "subset_table_bacteria.txt",
#'     package = "MicroBioMeta")
#' table <- read.delim(table_path, row.names = 1, check.names = FALSE)
#'
#' collapse_table(
#'     table      = table,
#'     level      = "genus",
#'     rel_abun   = FALSE,
#'     save_table = FALSE
#' )
collapse_table <- function(table,
                           level = "genus",
                           rel_abun = FALSE,
                           save_table = FALSE,
                           table_filename = "collapsed_table.txt",
                           assay.type = "counts") {
    input_se <- NULL
    if (methods::is(table, "SummarizedExperiment")) {
        input_se <- table
        table <- from_tse(table, assay.type)$table
    }
    if (is.data.frame(level)) {
        stop("collapse_table() no longer takes `metadata`: call it as ",
            "collapse_table(table, level = ...).",
            call. = FALSE
        )
    }
    level <- .mbm_check_level(level)

    ordered_samples <- setdiff(names(table), "taxonomy")
    table <- table[, c("taxonomy", ordered_samples)]

    if (!is.null(rownames(table))) {
        table <- tibble::rownames_to_column(table, var = "OTU_ID")
    } else {
        table$OTU_ID <- paste0("OTU_", seq_len(nrow(table)))
    }

    table$taxonomy <- gsub("(;__)+$", "", table$taxonomy)
    table$taxonomy <- .mbm_update_phyla(table$taxonomy)

    level_idx <- switch(level,
        kingdom = 1,
        phylum = 2,
        class = 3,
        order = 4,
        family = 5,
        genus = 6,
        species = 7
    )

    get_depth <- function(tax) {
        levels <- unlist(strsplit(tax, ";"))
        sum(grepl("__", levels))
    }
    table$depth <- vapply(table$taxonomy, get_depth, integer(1))

    lowres <-
        table[table$depth < level_idx, ]
    highres <-
        table[table$depth >= level_idx, ]

    highres$taxonomy <- vapply(highres$taxonomy, function(tax) {
        levels <- unlist(strsplit(tax, ";"))
        paste(levels[seq_len(level_idx)], collapse = ";")
    }, character(1))

    # features not resolved to `level` are also summed when they share taxonomy
    table_final <- dplyr::bind_rows(
        lowres[, c("OTU_ID", "taxonomy", ordered_samples)],
        highres[, c("OTU_ID", "taxonomy", ordered_samples)]
    ) %>%
        dplyr::group_by(taxonomy) %>%
        dplyr::summarise(
            OTU_ID = dplyr::first(OTU_ID),
            dplyr::across(dplyr::all_of(ordered_samples), \(x) sum(x,
                na.rm = TRUE)),
            .groups = "drop"
        )

    table_final <-
        table_final[, c("OTU_ID", "taxonomy", ordered_samples)]
    table_final <- tibble::column_to_rownames(table_final, "OTU_ID")

    if (rel_abun) {
        table_final[, ordered_samples] <- sweep(table_final[, ordered_samples,
            drop = FALSE],
            2,
            colSums(table_final[, ordered_samples, drop = FALSE], na.rm = TRUE),
            FUN = "/"
        ) * 100
    }

    table_long <- table_final %>%
        tidyr::pivot_longer(
            cols = dplyr::all_of(ordered_samples),
            names_to = "SAMPLEID",
            values_to = ifelse(rel_abun, "RelativeAbundance", "Counts")
        )

    if (save_table) {
        utils::write.table(
            table_final,
            file = table_filename,
            sep = "\t",
            quote = FALSE,
            col.names = NA
        )
        message("Table saved as: ", table_filename)
    }

    if (!is.null(input_se)) {
        assay_out <- if (rel_abun) "relabundance" else assay.type
        return(.mbm_as_se(table_final, input_se, assay_out))
    }

    return(list(
        collapsed_table = table_final,
        long_format = table_long
    ))
}
