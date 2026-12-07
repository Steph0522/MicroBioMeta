# Internal helpers: checking inputs and matching tables with metadata.

.mbm_check_table <- function(table, arg = "table") {
    if (!is.data.frame(table) && !is.matrix(table)) {
        what <- if (is.function(table)) {
            "a function"
        } else {
            sprintf("of class '%s'", class(table)[1])
        }
        stop("`", arg,
            "` must be a data frame with taxa in rows and samples in ",
            "columns, but it is ", what,
            ". Check the name of the object you passed.",
            call. = FALSE
        )
    }
    invisible(TRUE)
}

.mbm_align_metadata <- function(sample_ids, metadata) {
    sample_ids <- trimws(as.character(sample_ids))
    meta_ids <- trimws(as.character(metadata[[1]]))

    if (anyDuplicated(meta_ids)) {
        stop("Duplicated sample IDs in the first column of metadata: ",
            paste(head(unique(meta_ids[duplicated(meta_ids)])),
                collapse = ", "),
            call. = FALSE
        )
    }
    keep <- sample_ids[sample_ids %in% meta_ids]
    if (length(keep) == 0) {
        stop("None of the samples of the table are in the first column of ",
            "metadata, which must hold the sample IDs.\n",
            "Table samples (first 6): ", paste(head(sample_ids),
                collapse = ", "), "\n",
            "Metadata IDs (first 6): ", paste(head(meta_ids), collapse = ", "),
            call. = FALSE
        )
    }
    missing_ids <- setdiff(sample_ids, keep)
    if (length(missing_ids) > 0) {
        message(
            length(missing_ids), " sample(s) of the table are not in metadata ",
            "and were left out: ", paste(head(missing_ids), collapse = ", "),
            if (length(missing_ids) > 6) ", ..." else ""
        )
    }

    if (!identical(meta_ids[meta_ids %in% keep], keep)) {
        message("metadata rows were reordered to match the sample order of ",
            "the table.")
    }
    aligned <- metadata[match(keep, meta_ids), , drop = FALSE]
    aligned[[1]] <- keep

    if (!identical(as.character(aligned[[1]]), keep)) {
        stop("Metadata could not be aligned with the table (internal problem).",
            call. = FALSE)
    }
    aligned
}

.mbm_env_data <- function(env_data, metadata, env_vars) {
    if (!is.null(env_data)) {
        return(env_data)
    }

    if (is.null(metadata)) {
        stop("Give `metadata` (with the environmental variables as columns) ",
            "or a separate `env_data` table.",
            call. = FALSE
        )
    }
    if (is.null(env_vars) || length(env_vars) == 0) {
        stop("`env_vars` is required when the environmental variables are ",
            "taken from `metadata` (env_data = NULL): name the columns to ",
            "use.",
            call. = FALSE
        )
    }
    metadata <- as.data.frame(metadata)
    missing_vars <- setdiff(env_vars, colnames(metadata))
    if (length(missing_vars) > 0) {
        stop("Variables of `env_vars` not found in metadata: ",
            paste(missing_vars, collapse = ", "),
            call. = FALSE
        )
    }
    ids <- trimws(as.character(metadata[[1]]))
    if (anyDuplicated(ids)) {
        stop("Duplicated sample IDs in the first column of metadata: ",
            paste(head(unique(ids[duplicated(ids)])), collapse = ", "),
            call. = FALSE
        )
    }
    env <- metadata[, env_vars, drop = FALSE]
    rownames(env) <- ids
    env
}

.mbm_from_parts <- function(counts, tax, samples) {
    table <- as.data.frame(counts, check.names = FALSE)
    table$taxonomy <- .mbm_taxonomy_string(tax, rownames(counts))

    if (is.null(samples)) {
        metadata <- data.frame(SAMPLEID = colnames(counts))
    } else {
        samples <- samples[colnames(counts), , drop = FALSE]
        samples$SAMPLEID <- NULL
        metadata <- data.frame(
            SAMPLEID = colnames(counts), samples,
            check.names = FALSE, row.names = NULL
        )
    }
    list(table = table, metadata = metadata)
}

# (Tree)SummarizedExperiment input: explicit metadata/tree win over the
# object's colData/rowTree.
.mbm_input <- function(se, metadata = NULL, tree = NULL,
    assay.type = "counts") {
    x <- from_tse(se, assay.type)
    if (!is.null(metadata)) x$metadata <- metadata
    if (is.null(tree) && methods::is(se, "TreeSummarizedExperiment")) {
        tree <- TreeSummarizedExperiment::rowTree(se)
    }
    x$tree <- tree
    x
}

# Rebuilds a container of the input's class from a table with a `taxonomy`
# column; rowData gets the rank columns plus the taxonomy string.
.mbm_as_se <- function(table, se, assay.type = "counts") {
    samples <- setdiff(colnames(table), "taxonomy")
    tax <- .mbm_parse_taxonomy(data.frame(
        Feature.ID = rownames(table), Taxon = table$taxonomy
    ))
    tax$taxonomy <- table$taxonomy
    args <- list(
        assays = stats::setNames(list(as.matrix(table[, samples,
            drop = FALSE])), assay.type),
        rowData = S4Vectors::DataFrame(tax, check.names = FALSE),
        colData = SummarizedExperiment::colData(se)[samples, , drop = FALSE]
    )
    if (methods::is(se, "TreeSummarizedExperiment")) {
        do.call(TreeSummarizedExperiment::TreeSummarizedExperiment, args)
    } else {
        do.call(SummarizedExperiment::SummarizedExperiment, args)
    }
}
