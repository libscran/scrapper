#' @importFrom methods is
.checkSEX <- function(x, alt) {
    if (is(x, "SummarizedExperiment")) {
        stop("SummarizedExperiment inputs are not supported, use '", alt, "()' or extract the relevant 'assay()' instead")
    }
}

.sanitizeAltexpAssays <- function(altexps, all.altexps, default.assay.type) {
    if (!is.null(names(altexps))) {
        altexps[!duplicated(names(altexps))]
    } else {
        altexps <- unique(altexps)
        output <- rep(default.assay.type, length(altexps))
        if (is.numeric(altexps)) {
            names(output) <- all.altexps[altexps]
        } else {
            names(output) <- altexps
        }
        output
    }
}

#' @importFrom BiocGenerics t
#' @importFrom DelayedArray DelayedArray
.addTransposedReddim <- function(x, name, mat, delayed) {
    if (delayed) {
        mat <- DelayedArray(mat)
    }
    SingleCellExperiment::reducedDim(x, name) <- t(mat)
    x
}

#' @importFrom BiocGenerics t
#' @importFrom methods is
#' @importClassesFrom DelayedArray DelayedArray
.getTransposedReddim <- function(x, name) {
    if (is.null(names(name))) {
        mat <- SingleCellExperiment::reducedDim(x, name, withDimnames=FALSE)
    } else {
        mat <- SingleCellExperiment::reducedDim(SingleCellExperiment::altExp(x, names(name), withDimnames=FALSE), name, withDimnames=FALSE)
    }

    mat <- t(mat)

    if (is.matrix(mat)) {
        colnames(mat) <- colnames(x)
        return(mat)
    } else if (is(mat, "DelayedArray")) {
        # Possibly a no-op if .add_transposed_reddim was set with delayed=TRUE.
        if (is.matrix(mat@seed)) {
            out <- mat@seed
            colnames(out) <- colnames(x)
            return(out)
        }
    }

    colnames(mat) <- colnames(x)
    return(as.matrix(mat))
}

.cbindOverwrite <- function(x, y) {
    for (n in colnames(y)) {
        x[[n]] <- y[[n]]
    }
    x
}
