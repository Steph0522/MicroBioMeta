# Stop with an install hint when a package listed in Suggests is missing.
.mbm_require <- function(pkg) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        stop(
            "Package '", pkg, "' is required for this function but is not ",
            "installed.\nInstall it with: BiocManager::install(\"", pkg,
            "\")",
            call. = FALSE
        )
    }
    invisible(TRUE)
}
