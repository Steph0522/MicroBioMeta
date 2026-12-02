# Internal helpers: statistics shared by several functions.

.mbm_betadisper <- function(d, groups) {
    # Jaccard and Sorensen dissimilarities are not Euclidean, so the PCoA
    # inside betadisper() has some negative eigenvalues and warns "some
    # squared distances are negative and changed to zero". That is expected
    # (Anderson 2006) and is the only warning muffled here.
    withCallingHandlers(
        vegan::betadisper(d, groups),
        warning = function(w) {
            if (grepl("squared distances are negative", conditionMessage(w))) {
                invokeRestart("muffleWarning")
            }
        }
    )
}

.mbm_aldex_clr <- function(counts, mc_samples = 1) {
    if (!is.numeric(mc_samples) || length(mc_samples) != 1 || mc_samples < 1) {
        stop("`mc_samples` must be a single number >= 1 (e.g. 1 or 128).", call. = FALSE)
    }
    aldex_obj <- withCallingHandlers(
        ALDEx2::aldex.clr(counts,
            mc.samples = mc_samples,
            denom = "all", verbose = FALSE, useMC = FALSE
        ),
        warning = function(w) {
            if (grepl("so few MC smps", conditionMessage(w))) invokeRestart("muffleWarning")
        }
    )
    if (mc_samples == 1) {
        return(t(ALDEx2::getMonteCarloSample(aldex_obj, 1)))
    }
    instances <- ALDEx2::getMonteCarloInstances(aldex_obj)
    clr_mean <- vapply(instances, rowMeans, numeric(nrow(instances[[1]])))
    rownames(clr_mean) <- rownames(instances[[1]])
    t(clr_mean)
}

.mbm_betadisper_spider_df <- function(betadisper_obj, groups) {
    groups <- factor(groups)

    n_axes <- length(vegan::eigenvals(betadisper_obj))
    if (n_axes < 2) {
        stop(
            "This dissimilarity partition only has ", n_axes, " usable ordination axis, ",
            "so a 2D spider plot can't be drawn for it. This happens when one component ",
            "of the beta-diversity partition (often nestedness) is close to zero across ",
            "the whole dataset - i.e. it's a property of this data, not a fixable bug.",
            call. = FALSE
        )
    }

    df_ord <- vegan::scores(betadisper_obj, display = "sites", choices = c(1, 2))
    df_ord <- data.frame(x = df_ord[, 1], y = df_ord[, 2], Group = groups)

    df_mean.ord <- stats::aggregate(df_ord[, c("x", "y")], by = list(Group = df_ord$Group), mean)

    df_spiders <- df_ord
    df_spiders$cntr.x <- df_mean.ord$x[match(df_spiders$Group, df_mean.ord$Group)]
    df_spiders$cntr.y <- df_mean.ord$y[match(df_spiders$Group, df_mean.ord$Group)]

    eig <- vegan::eigenvals(betadisper_obj)
    pos_sum <- sum(eig[eig > 0])
    axis_label <- function(i) {
        if (is.na(pos_sum) || pos_sum <= 0 || is.na(eig[i]) || eig[i] <= 0) {
            paste0("PCoA", i)
        } else {
            sprintf("PCoA%d (%.1f%%)", i, 100 * eig[i] / pos_sum)
        }
    }

    list(
        df_ord      = df_ord,
        df_mean.ord = df_mean.ord,
        df_spiders  = df_spiders,
        xlab        = axis_label(1),
        ylab        = axis_label(2)
    )
}

.mbm_format_pval <- function(p, accuracy = 0.001) {
    scales::label_pvalue(accuracy = accuracy)(p)
}

.mbm_p_label <- function(p, accuracy = 0.001) {
    scales::pvalue(p, accuracy = accuracy, add_p = TRUE)
}

.mbm_stat_layer <- function(stat, p_adjust_method = "holm",
                            data = NULL, label.x = NULL, label.y = NULL) {
    if (stat %in% c("wilcox.test", "t.test")) {
        p_col <- if (p_adjust_method == "none") "p" else "p.adj"
        ggpubr::stat_pwc(
            data            = data,
            method          = stat,
            p.adjust.method = p_adjust_method,
            p.adjust.by     = "panel",
            label           = paste0("{scales::pvalue(", p_col, ", 0.001, add_p = TRUE)}"),
            hide.ns         = p_col,
            size            = 0.4,
            label.size      = 3,
            family          = "serif",
            tip.length      = 0.01,
            step.increase   = 0.14,
            vjust           = -0.2
        )
    } else {
        ggpubr::stat_compare_means(
            method = stat,
            mapping = ggplot2::aes(
                label = scales::pvalue(after_stat(p), 0.001, add_p = TRUE)
            ),
            size = 3.5, family = "serif", hide.ns = TRUE,
            data = data, label.x = label.x, label.y = label.y
        )
    }
}

.mbm_normalize_pair <- function(x) {
    parts <- strsplit(x, "_vs_", fixed = TRUE)
    vapply(parts, function(p) paste0(pmin(p[1], p[2]), "_vs_", pmax(p[1], p[2])), character(1))
}
