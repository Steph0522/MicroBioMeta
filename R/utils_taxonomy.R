# Internal helpers: parsing, cleaning and labelling taxonomy strings.

# Adapted from qiime2R::parse_taxonomy() (https://github.com/jbisanz/qiime2R).
# Copyright (c) 2018 Jordan Bisanz. MIT License:
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to
# deal in the Software without restriction, including without limitation the
# rights to use, copy, modify, merge, publish, distribute, sublicense, and/or
# sell copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions: The above
# copyright notice and this permission notice shall be included in all copies
# or substantial portions of the Software. THE SOFTWARE IS PROVIDED "AS IS",
# WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED
# TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
# NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE
# FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
# TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR
# THE USE OR OTHER DEALINGS IN THE SOFTWARE.
.mbm_parse_taxonomy <- function(taxonomy, tax_sep = "; |;", trim_extra = TRUE) {
    if (sum(colnames(taxonomy) %in% c("Feature.ID", "Taxon")) != 2) {
        stop("Table does not match expected format, i.e. does not have ",
            "columns Feature.ID and Taxon.")
    }

    taxonomy <- taxonomy[, c("Feature.ID", "Taxon")]
    if (trim_extra) {
        taxonomy$Taxon <- gsub("[kdpcofgs]__", "", taxonomy$Taxon)
        taxonomy$Taxon <- gsub("D_\\d__", "", taxonomy$Taxon)
    }
    taxonomy <- tidyr::separate(taxonomy, Taxon,
        c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"),
        sep = tax_sep, fill = "right", extra = "merge"
    )
    taxonomy <- apply(taxonomy, 2, function(x) ifelse(x == "", NA_character_,
        x))
    taxonomy <- as.data.frame(taxonomy)
    rownames(taxonomy) <- taxonomy$Feature.ID
    taxonomy$Feature.ID <- NULL
    taxonomy
}

.mbm_composite_genus <- function(x) {
    gsub("(?<![A-Za-z-])(?:[A-Z][a-z]+-){2,}([A-Z][a-z]+)(?![A-Za-z-])",
        "\\1 group", x,
        perl = TRUE
    )
}

.mbm_phylum_names <- c(
    Acidobacteria = "Acidobacteriota",
    Actinobacteria = "Actinomycetota",
    Actinobacteriota = "Actinomycetota",
    Aquificae = "Aquificota",
    Armatimonadetes = "Armatimonadota",
    Bacteroidetes = "Bacteroidota",
    Balneolaeota = "Balneolota",
    Caldiserica = "Caldisericota",
    Calditrichaeota = "Calditrichota",
    Campilobacterota = "Campylobacterota",
    Chlamydiae = "Chlamydiota",
    Chlorobi = "Chlorobiota",
    Chloroflexi = "Chloroflexota",
    Chrysiogenetes = "Chrysiogenota",
    Cyanobacteria = "Cyanobacteriota",
    Deferribacteres = "Deferribacterota",
    "Deinococcus-Thermus" = "Deinococcota",
    Dictyoglomi = "Dictyoglomota",
    Elusimicrobia = "Elusimicrobiota",
    Fibrobacteres = "Fibrobacterota",
    Firmicutes = "Bacillota",
    Fusobacteria = "Fusobacteriota",
    Gemmatimonadetes = "Gemmatimonadota",
    Ignavibacteriae = "Ignavibacteriota",
    Kiritimatiellaeota = "Kiritimatiellota",
    Lentisphaerae = "Lentisphaerota",
    Nitrospirae = "Nitrospirota",
    Planctomycetes = "Planctomycetota",
    Proteobacteria = "Pseudomonadota",
    Rhodothermaeota = "Rhodothermota",
    Spirochaetes = "Spirochaetota",
    Synergistetes = "Synergistota",
    Tenericutes = "Mycoplasmatota",
    Thermodesulfobacteria = "Thermodesulfobacteriota",
    Thermotogae = "Thermotogota",
    Verrucomicrobia = "Verrucomicrobiota"
)

.mbm_env <- new.env(parent = emptyenv())

.mbm_update_phyla <- function(taxonomy) {
    taxonomy <- as.character(taxonomy)
    values <- unique(taxonomy[!is.na(taxonomy)])
    if (length(values) == 0) {
        return(taxonomy)
    }
    updated <- values
    changed <- character(0)
    for (old in names(.mbm_phylum_names)) {
        pattern <- paste0(
            "^([^;]*;\\s*(?:p__|D_1__)?)", gsub("-", "\\-", old, fixed = TRUE),
            "(?=\\s*(?:;|$))"
        )
        hit <- grepl(pattern, updated, perl = TRUE)
        if (any(hit)) {
            updated[hit] <- sub(pattern, paste0("\\1",
                .mbm_phylum_names[[old]]),
                updated[hit],
                perl = TRUE
            )
            changed <- c(changed, old)
        }
    }
    if (length(changed) == 0) {
        return(taxonomy)
    }
    shown <- if (is.null(.mbm_env$phyla_shown)) {
        character(0)
    } else {
        .mbm_env$phyla_shown
    }
    new_msg <- setdiff(changed, shown)
    if (length(new_msg) > 0) {
        message(
            "Phylum names were updated to their validly published names ",
            "(Oren & Garrity 2021, used by NCBI Taxonomy): ",
            paste(sprintf("%s -> %s", new_msg, .mbm_phylum_names[new_msg]),
                collapse = ", "
            ),
            " (shown once per session)."
        )
        .mbm_env$phyla_shown <- c(shown, new_msg)
    }
    updated[match(taxonomy, values)]
}

.mbm_shorten_labels <- function(x, max_length = 35, composite = TRUE) {
    if (composite) x <- .mbm_composite_genus(x)
    if (!is.null(max_length)) {
        long <- nchar(x) > max_length
        x[long] <- paste0(substr(x[long], 1, max_length - 1), "\u2026")
    }
    make.unique(x, sep = "_")
}

.mbm_taxonomy_string <- function(tax, feature_ids) {
    if (is.null(tax)) {
        warning("No taxonomy found: the `taxonomy` column is left empty.",
            call. = FALSE)
        return(rep("", length(feature_ids)))
    }
    tax <- as.data.frame(tax, check.names = FALSE)
    tax_col <- grep("^taxonomy$", names(tax), ignore.case = TRUE)
    if (length(tax_col) == 1) {
        return(as.character(tax[[tax_col]]))
    }

    ranks <- c(
        "kingdom|domain|superkingdom", "phylum", "class", "order",
        "family", "genus", "species"
    )
    prefixes <- c("k", "p", "c", "o", "f", "g", "s")
    cols <- vapply(ranks, function(r) {
        hit <- grep(paste0("^(", r, ")$"), names(tax), ignore.case = TRUE)
        if (length(hit) == 0) NA_integer_ else hit[1]
    }, integer(1))
    if (all(is.na(cols))) {
        stop("No taxonomic rank columns (Kingdom/Domain, Phylum, ..., ",
            "Species) ",
            "found in the taxonomy.",
            call. = FALSE
        )
    }
    prefixes <- prefixes[!is.na(cols)]
    tax <- tax[, cols[!is.na(cols)], drop = FALSE]

    vapply(seq_len(nrow(tax)), function(i) {
        values <- trimws(sub("^([kdpcofgs]__|D_[0-9]+__)", "",
            as.character(unlist(tax[i, ]))))
        missing <- is.na(values) | values == ""
        n <- if (any(missing)) which(missing)[1] - 1 else length(values)
        if (n == 0) {
            return("Unassigned")
        }
        paste0(prefixes[seq_len(n)], "__", values[seq_len(n)], collapse = "; ")
    }, character(1))
}

.mbm_taxonomy_db <- function(taxonomy_db) {
    switch(tolower(taxonomy_db),
        "silva" = "silva",
        "gg" = ,
        "gg2" = ,
        "greengenes2" = "gg2",
        "unite" = "unite",
        "kraken" = ,
        "kraken2" = "Kraken2",
        stop("Invalid `taxonomy_db`: '", taxonomy_db,
            "'. Choose one of: \"silva\", \"gg2\", \"unite\", \"Kraken2\" ",
            "(case-insensitive).",
            call. = FALSE
        )
    )
}

.mbm_check_level <- function(level) {
    level <- tolower(level)
    valid <- c("kingdom", "phylum", "class", "order", "family", "genus",
        "species")
    if (length(level) != 1 || !level %in% valid) {
        stop("Invalid `level`: '", paste(level, collapse = ", "),
            "'. Choose one of: ",
            paste0('"', valid, '"', collapse = ", "), " (case-insensitive).",
            call. = FALSE
        )
    }
    level
}

.mbm_truncate_taxonomy <- function(table, level, taxonomy_db) {
    if (taxonomy_db %in% c("silva", "Kraken2", "gg2")) {
        if (level == "kingdom") {
            table$taxonomy <- sub(";.*", "", table$taxonomy)
        }
        if (level == "phylum") {
            table$taxonomy <- sub(";\\s?c__.*", "", table$taxonomy)
        }
        if (level == "class") {
            table$taxonomy <- sub(";\\s?o__.*", "", table$taxonomy)
        }
        if (level == "order") {
            table$taxonomy <- sub(";\\s?f__.*", "", table$taxonomy)
        }
        if (level == "family") {
            table$taxonomy <- sub(";\\s?g__.*", "", table$taxonomy)
        }
        if (level == "genus") {
            table$taxonomy <- sub(";\\s?s__.*", "", table$taxonomy)
        }
        if (level == "species") {
            table$taxonomy <- table$taxonomy
        }
    }

    if (taxonomy_db == "unite") {
        if (level == "kingdom") {
            table$taxonomy <- sub(";.*", "", table$taxonomy)
        }
        if (level == "phylum") {
            table$taxonomy <- sub(";\\s?c__.*", "", table$taxonomy)
        }
        if (level == "class") {
            table$taxonomy <- sub(";\\s?o__.*", "", table$taxonomy)
        }
        if (level == "order") {
            table$taxonomy <- sub(";\\s?f__.*", "", table$taxonomy)
        }
        if (level == "family") {
            table$taxonomy <- sub(";\\s?g__.*", "", table$taxonomy)
        }
        if (level == "genus") {
            table$taxonomy <- sub(";\\s?s__.*", "", table$taxonomy)
        }
        if (level == "species") {
            table$taxonomy <- sub(";\\s?sh__.*", "", table$taxonomy)
        }
    }
    table
}

.mbm_label_taxa <- function(df, level, taxonomy_db) {
    if (taxonomy_db %in% c("unite", "silva", "gg2") && level == "species") {
        df <- df %>%
            dplyr::mutate(
                taxonomy = dplyr::case_when(
                    taxonomy == "Other" ~ "Other",
                    grepl("g__[^;]*;.*s__[^;]*", taxonomy) &
                        !grepl("g__uncultured|g__$|s__uncultured|s__$",
                            taxonomy) ~
                        paste0(
                            stringr::str_extract(taxonomy,
                                "s__[^;]*") %>% sub("s__", "", .)
                        ),
                    grepl("g__[^;]*", taxonomy) & !grepl("g__uncultured|g__$",
                        taxonomy) ~
                        paste0("other ", stringr::str_extract(taxonomy,
                            "g__[^;]*") %>% sub("g__", "", .)),
                    grepl("f__[^;]*", taxonomy) & !grepl("f__uncultured|f__$",
                        taxonomy) ~
                        paste0("other ", stringr::str_extract(taxonomy,
                            "f__[^;]*") %>% sub("f__", "", .)),
                    grepl("o__[^;]*", taxonomy) & !grepl("o__uncultured|o__$",
                        taxonomy) ~
                        paste0("other ", stringr::str_extract(taxonomy,
                            "o__[^;]*") %>% sub("o__", "", .)),
                    grepl("c__[^;]*", taxonomy) & !grepl("c__uncultured|c__$",
                        taxonomy) ~
                        paste0("other ", stringr::str_extract(taxonomy,
                            "c__[^;]*") %>% sub("c__", "", .)),
                    grepl("p__[^;]*", taxonomy) & !grepl("p__uncultured|p__$",
                        taxonomy) ~
                        paste0("other ", stringr::str_extract(taxonomy,
                            "p__[^;]*") %>% sub("p__", "", .)),
                    TRUE ~ "Unclassified"
                )
            )
    }
    if (taxonomy_db == "Kraken2" && level == "species") {
        df <- df %>%
            dplyr::mutate(
                taxonomy = dplyr::case_when(
                    taxonomy == "Other" ~ "Other",
                    grepl("g__[^;]*;.*s__[^;]*", taxonomy) &
                        !grepl("g__uncultured|g__$|s__uncultured|s__$",
                            taxonomy) ~
                        paste0(
                            stringr::str_extract(taxonomy,
                                "g__[^;]*") %>% sub("g__", "", .), " ",
                            stringr::str_extract(taxonomy,
                                "s__[^;]*") %>% sub("s__", "", .)
                        ),
                    grepl("g__[^;]*", taxonomy) & !grepl("g__uncultured|g__$",
                        taxonomy) ~
                        paste0("other ", stringr::str_extract(taxonomy,
                            "g__[^;]*") %>% sub("g__", "", .)),
                    grepl("f__[^;]*", taxonomy) & !grepl("f__uncultured|f__$",
                        taxonomy) ~
                        paste0("other ", stringr::str_extract(taxonomy,
                            "f__[^;]*") %>% sub("f__", "", .)),
                    grepl("o__[^;]*", taxonomy) & !grepl("o__uncultured|o__$",
                        taxonomy) ~
                        paste0("other ", stringr::str_extract(taxonomy,
                            "o__[^;]*") %>% sub("o__", "", .)),
                    grepl("c__[^;]*", taxonomy) & !grepl("c__uncultured|c__$",
                        taxonomy) ~
                        paste0("other ", stringr::str_extract(taxonomy,
                            "c__[^;]*") %>% sub("c__", "", .)),
                    grepl("p__[^;]*", taxonomy) & !grepl("p__uncultured|p__$",
                        taxonomy) ~
                        paste0("other ", stringr::str_extract(taxonomy,
                            "p__[^;]*") %>% sub("p__", "", .)),
                    TRUE ~ "Unclassified"
                )
            )
    }

    if (taxonomy_db %in% c("silva") && level == "genus") {
        df <- df %>%
            dplyr::mutate(
                taxonomy = dplyr::case_when(
                    taxonomy == "Other" ~ "Other",
                    grepl("g__[^;]*",
                        taxonomy) &
                            !grepl("g__uncultured|g__$|g__Incertae_Sedis",
                                taxonomy) ~
                                    sub(".*g__([^;]*).*", "\\1", taxonomy),
                    grepl("f__[^;]*",
                        taxonomy) &
                            !grepl("f__uncultured|f__$|f__Incertae_Sedis",
                                taxonomy) ~
                                    paste0("other ",
                                        stringr::str_extract(taxonomy,
                                            "f__[^;]*") %>% sub("f__", "", .)),
                    grepl("o__[^;]*",
                        taxonomy) &
                            !grepl("o__uncultured|o__$|o__Incertae_Sedis",
                                taxonomy) ~
                                    paste0("other ",
                                        stringr::str_extract(taxonomy,
                                            "o__[^;]*") %>% sub("o__", "", .)),
                    grepl("c__[^;]*",
                        taxonomy) &
                            !grepl("c__uncultured|c__$|c__Incertae_Sedis",
                                taxonomy) ~
                                    paste0("other ",
                                        stringr::str_extract(taxonomy,
                                            "c__[^;]*") %>% sub("c__", "", .)),
                    grepl("p__[^;]*",
                        taxonomy) &
                            !grepl("p__uncultured|p__$|p__Incertae_Sedis",
                                taxonomy) ~
                                    paste0("other ",
                                        stringr::str_extract(taxonomy,
                                            "p__[^;]*") %>% sub("p__", "", .)),
                    TRUE ~ "Unclassified"
                )
            )
    }

    if (taxonomy_db %in% c("unite", "Kraken2", "gg2") && level == "genus") {
        df <- df %>%
            dplyr::mutate(
                taxonomy = dplyr::case_when(
                    taxonomy == "Other" ~ "Other",
                    grepl("g__[^;]*", taxonomy) & !grepl("g__uncultured|g__$",
                        taxonomy) ~ sub(".*g__([^;]*).*", "\\1", taxonomy),
                    grepl("f__[^;]*", taxonomy) & !grepl("f__uncultured|f__$",
                        taxonomy) ~
                            paste0("other ", stringr::str_extract(taxonomy,
                                "f__[^;]*") %>% sub("f__", "", .)),
                    grepl("o__[^;]*", taxonomy) & !grepl("o__uncultured|o__$",
                        taxonomy) ~
                            paste0("other ", stringr::str_extract(taxonomy,
                                "o__[^;]*") %>% sub("o__", "", .)),
                    grepl("c__[^;]*", taxonomy) & !grepl("c__uncultured|c__$",
                        taxonomy) ~
                            paste0("other ", stringr::str_extract(taxonomy,
                                "c__[^;]*") %>% sub("c__", "", .)),
                    grepl("p__[^;]*", taxonomy) & !grepl("p__uncultured|p__$",
                        taxonomy) ~
                            paste0("other ", stringr::str_extract(taxonomy,
                                "p__[^;]*") %>% sub("p__", "", .)),
                    TRUE ~ "Unclassified"
                )
            )
    }
    if (taxonomy_db %in% c("unite", "silva", "Kraken2",
        "gg2") && level == "family") {
        df <- df %>%
            dplyr::mutate(
                taxonomy = dplyr::case_when(
                    taxonomy == "Other" ~ "Other",
                    grepl("f__[^;]*",
                        taxonomy) &
                            !grepl("f__uncultured|f__$|f__Incertae_Sedis",
                                taxonomy) ~
                                    sub(".*f__([^;]*).*", "\\1", taxonomy),
                    grepl("o__[^;]*",
                        taxonomy) &
                            !grepl("o__uncultured|o__$|o__Incertae_Sedis",
                                taxonomy) ~
                                    paste0("other ",
                                        stringr::str_extract(taxonomy,
                                            "o__[^;]*") %>% sub("o__", "", .)),
                    grepl("c__[^;]*",
                        taxonomy) &
                            !grepl("c__uncultured|c__$|c__Incertae_Sedis",
                                taxonomy) ~
                                    paste0("other ",
                                        stringr::str_extract(taxonomy,
                                            "c__[^;]*") %>% sub("c__", "", .)),
                    grepl("p__[^;]*",
                        taxonomy) &
                            !grepl("p__uncultured|p__$|p__Incertae_Sedis",
                                taxonomy) ~
                                    paste0("other ",
                                        stringr::str_extract(taxonomy,
                                            "p__[^;]*") %>% sub("p__", "", .)),
                    TRUE ~ "Unclassified"
                )
            )
    }

    if (taxonomy_db %in% c("unite", "silva", "Kraken2",
        "gg2") && level == "order") {
        df <- df %>%
            dplyr::mutate(
                taxonomy = dplyr::case_when(
                    taxonomy == "Other" ~ "Other",
                    grepl("o__[^;]*",
                        taxonomy) &
                            !grepl("o__uncultured|o__$|o__Incertae_Sedis",
                                taxonomy) ~
                                    sub(".*o__([^;]*).*", "\\1", taxonomy),
                    grepl("c__[^;]*",
                        taxonomy) &
                            !grepl("c__uncultured|c__$|c__Incertae_Sedis",
                                taxonomy) ~
                                    paste0("other ",
                                        stringr::str_extract(taxonomy,
                                            "c__[^;]*") %>% sub("c__", "", .)),
                    grepl("p__[^;]*",
                        taxonomy) &
                            !grepl("p__uncultured|p__$|p__Incertae_Sedis",
                                taxonomy) ~
                                    paste0("other ",
                                        stringr::str_extract(taxonomy,
                                            "p__[^;]*") %>% sub("p__", "", .)),
                    TRUE ~ "Unclassified"
                )
            )
    }

    if (taxonomy_db %in% c("unite", "silva", "Kraken2",
        "gg2") && level == "class") {
        df <- df %>%
            dplyr::mutate(
                taxonomy = dplyr::case_when(
                    taxonomy == "Other" ~ "Other",
                    grepl("c__[^;]*",
                        taxonomy) &
                            !grepl("c__uncultured|c__$|c__Incertae_Sedis",
                                taxonomy) ~
                                    sub(".*c__([^;]*).*", "\\1", taxonomy),
                    grepl("p__[^;]*",
                        taxonomy) &
                            !grepl("p__uncultured|p__$|p__Incertae_Sedis",
                                taxonomy) ~
                                    paste0("other ",
                                        stringr::str_extract(taxonomy,
                                            "p__[^;]*") %>% sub("p__", "", .)),
                    TRUE ~ "Unclassified"
                )
            )
    }
    if (taxonomy_db %in% c("unite", "silva", "Kraken2",
        "gg2") && level == "phylum") {
        df <- df %>%
            dplyr::mutate(
                taxonomy = dplyr::case_when(
                    taxonomy == "Other" ~ "Other",
                    grepl("p__[^;]*", taxonomy) ~ stringr::str_extract(taxonomy,
                        "p__[^;]*") %>% sub("p__", "", .),
                    TRUE ~ "Unclassified"
                )
            )
    }
    df
}
