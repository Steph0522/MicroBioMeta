# Internal helpers: Hill numbers (taxonomic, phylogenetic, functional).

# Taxa shared by the table and the tree/traits: hilldiv3 requires them to match
# exactly.
.mbm_hill_align <- function(table, diversity, tree, traits, tau = NULL) {
    diversity <- tolower(diversity)
    if (!diversity %in% c("taxonomic", "phylogenetic", "functional")) {
        stop("Invalid diversity. Use 'taxonomic', 'phylogenetic' or ",
            "'functional'.")
    }
    if (diversity == "taxonomic") {
        return(list(counts = as.matrix(table), type = "neutral", tree = NULL,
            dist = NULL))
    }
    phylogenetic <- diversity == "phylogenetic"
    if (phylogenetic && !inherits(tree, "phylo")) {
        stop("diversity = 'phylogenetic' needs `tree`, a phylo object.")
    }
    if (!phylogenetic && is.null(traits)) {
        stop("diversity = 'functional' needs `traits`.")
    }
    source_name <- if (phylogenetic) "tree." else "traits."
    shared <- intersect(rownames(table),
        if (phylogenetic) tree$tip.label else rownames(traits))
    if (length(shared) == 0) stop("No matching taxa between table and ",
        source_name)
    if (length(shared) < nrow(table)) {
        warning(nrow(table) - length(shared), " of ", nrow(table),
            " taxa dropped: not found in ", source_name)
    }
    counts <- as.matrix(table[shared, , drop = FALSE])
    if (phylogenetic) {
        return(list(counts = counts, type = diversity,
            tree = ape::keep.tip(tree, shared)))
    }
    d <- as.matrix(hilldiv3::traits2dist(traits[shared, , drop = FALSE]))
    if (is.null(tau)) {
        # mean distance between two reads of the pooled samples, the default of
        # Chao et al. (2019)
        p <- rowSums(counts) / sum(counts)
        tau <- sum(p %*% d %*% p)
    }
    list(counts = counts, type = diversity, dist = d, tau = tau)
}

# Phylogenetic or functional Hill numbers (q0-q2), one row per sample.
.mbm_hill_weighted <- function(table, diversity, tree, traits, tau = NULL) {
    x <- .mbm_hill_align(table, diversity, tree, traits, tau)
    hill <- hilldiv3::hilldiv(x$counts,
        tree = x$tree, dist = x$dist, tau = x$tau, type = x$type,
        out = "matrix"
    )
    as.data.frame(hill[colnames(x$counts), , drop = FALSE])
}

# Hill-number dissimilarity (metric U, C, V or S) between the columns of a taxa
# x samples table.
.mbm_hill_dist <- function(table, metric, q, diversity, tree, traits,
    tau = NULL) {
    if (length(q) != 1) stop("`q` must be a single order, e.g. 0, 1 or 2.")
    x <- .mbm_hill_align(table, diversity, tree, traits, tau)
    hilldiv3::hillpair(x$counts,
        q = q, metric = toupper(metric),
        tree = x$tree, dist = x$dist, tau = x$tau, type = x$type
    )
}

# Faith's PD (root included) or Rao's Q of each column of a taxa x samples
# table.
.mbm_classic_weighted <- function(table, diversity, tree, traits) {
    x <- .mbm_hill_align(table, diversity, tree, traits)
    counts <- x$counts
    if (x$type == "phylogenetic") {
        edge_length <- numeric(max(x$tree$edge))
        edge_length[x$tree$edge[, 2]] <- x$tree$edge.length
        paths <- ape::nodepath(x$tree)[match(rownames(counts),
            x$tree$tip.label)]
        faith <- apply(counts > 0, 2,
            function(present) sum(edge_length[unique(unlist(paths[present]))]))
        return(data.frame("Faith PD" = faith, check.names = FALSE))
    }
    d <- x$dist
    rao <- apply(counts, 2, function(n) {
        p <- n / sum(n)
        sum(p %*% d %*% p)
    })
    data.frame("Rao Q" = rao, check.names = FALSE)
}

.mbm_hill_pairwise <- function(comm, q) {
    comm <- as.matrix(comm)
    sites <- rownames(comm)
    n <- nrow(comm)
    P <- comm / rowSums(comm)

    if (q == 0) {
        a_site <- rowSums(P > 0)
    } else if (q == 1) {
        a_site <- rowSums((P / 2) * log(P / 2), na.rm = TRUE)
    } else {
        a_site <- rowSums((P / 2)^q)
    }

    idx <- which(upper.tri(diag(n)), arr.ind = TRUE)
    idx <- idx[order(idx[, "col"], idx[, "row"]), , drop = FALSE]
    i <- idx[, "row"]
    j <- idx[, "col"]

    gamma <- numeric(nrow(idx))
    for (s1 in unique(i)) {
        k <- which(i == s1)
        G <- (P[s1, ] + t(P[j[k], , drop = FALSE])) / 2
        G <- sweep(G, 2, colSums(G), "/")
        gamma[k] <- if (q == 0) {
            colSums(G > 0)
        } else if (q == 1) {
            exp(colSums(-G * log(G), na.rm = TRUE))
        } else {
            colSums(G^q)^(1 / (1 - q))
        }
    }

    alpha <- if (q == 0) {
        (a_site[i] + a_site[j]) / 2
    } else if (q == 1) {
        exp(-(a_site[i] + a_site[j])) / 2
    } else {
        (1 / 2) * (a_site[i] + a_site[j])^(1 / (1 - q))
    }
    beta <- gamma / alpha
    if (q == 1) {
        local <- (log(2) - log(gamma) + log(alpha)) / log(2)
        region <- local
    } else {
        local <- (2^(1 - q) - beta^(1 - q)) / (2^(1 - q) - 1)
        region <- ((1 / beta)^(1 - q) - (1 / 2)^(1 - q)) / (1 - (1 / 2)^(1 - q))
    }
    tibble::tibble(
        q = q, site1 = sites[i], site2 = sites[j],
        TD_gamma = gamma, TD_alpha = unname(alpha), TD_beta = unname(beta),
        local_similarity = unname(local), region_similarity = unname(region)
    )
}
