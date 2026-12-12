.simplifyQcMetrics <- function(df) {
    metrics <- as.list(df)
    metrics$subsets <- as.list(metrics$subsets)
    metrics
}

.checkThresholdNames <- function(thresholds, regular.fields, subset.field, subset.names) {
    if (!is.null(subset.field)) {
        if (!identical(names(thresholds[[subset.field]]), subset.names)) {
            stop("expected identical names for 'thresholds$", subset.field, "' and 'metrics$", subset.field, "'")
        }
    }

    if (!is.null(thresholds$block.ids)) {
        block.names <- as.character(thresholds$block.ids)
        for (r in regular.fields) {
            if (!identical(names(thresholds[[r]]), block.names)) {
                stop("expected names for 'thresholds$", r, "' to be identical to 'thresholds$block.ids'")
            }
        }

        if (!is.null(subset.field)) {
            for (s in subset.names) {
                if (!identical(names(thresholds[[subset.field]][[s]]), block.names)) {
                    stop("expected names for each entry of 'thresholds$", subset.field, "' to be identical to 'thresholds$block.ids'")
                }
            }
        }
    }
}

.subsetToLogical <- function(x, n, names) {
    if (is.logical(x)) {
        if (length(x) != n) {
            stop("length of a 'subsets' entry must be equal to the number of rows")
        }
    } else if (is.numeric(x)) {
        if (length(x)) {
            if (anyNA(x) || min(x) < 1 || max(x) > n) {
                stop("'subsets' entry contains out-of-range indices")
            }
        }
        tmp <- logical(n)
        tmp[x] <- TRUE
        x <- tmp
    } else if (is.character(x)) {
        if (is.null(names)) {
            stop("no row names available for matching a 'subsets' entry")
        }
        x <- names %in% x
    }
    x
}

.matchBlockThresholds <- function(block, levels) {
    if (is.null(block) && is.null(levels)) {
        return(NULL)
    } else if (is.null(block)) {
        stop("expected 'block=' to be supplied for blocked 'thresholds'")
    } else if (is.null(levels)) {
        stop("'block=' should be set to NULL for unblocked 'thresholds'")
    }

    m <- match(block, levels)
    if (anyNA(m)) {
        stop("entries of 'block' are not present in 'thresholds'")
    }

    m - 1L
}

.listifySubsets <- function(thresholds) {
    if (!is.list(thresholds$subsets)) {
        .Deprecated(msg="'thresholds$subsets' should be a list when 'block=NULL'")
        thresholds$subsets <- as.list(thresholds$subsets)
    }
    thresholds
}

.substituteThresholds <- function(oldt, newt, exclude = "block.ids", sofar = NULL) {
    if (is.null(newt)) {
        return(oldt)
    }

    to.replace <- setdiff(intersect(names(oldt), names(newt)), exclude)
    for (f in to.replace) {
        oldx <- oldt[[f]]
        newx <- newt[[f]]

        if (is.list(oldx)) {
            oldx <- .substituteThresholds(oldx, newx, exclude=NULL, sofar=f)
        } else if (is.null(names(newx))) {
            if (length(newx) != 1) {
                stop("expected a scalar for unnamed '", paste(c(sofar, f), collapse="$"), "' threshold")
            }
            oldx[] <- newx
        } else {
            m <- match(names(oldx), names(newx))
            keep <- !is.na(m)
            oldx[keep] <- newx[m[keep]]
        }

        oldt[[f]] <- oldx
    }
    oldt
}

#' @importFrom S4Vectors DataFrame I
.reformatQcMetrics <- function(res, subfield, subsets, mat) {
    if (length(res$subsets) > 0) {
        names(res$subsets) <- names(subsets)
        subdf <- DataFrame(res$subsets, row.names=colnames(mat))
    } else {
        subdf <- make_zero_col_DFrame(ncol(mat))
        rownames(subdf) <- colnames(mat)
    }
    res$subsets <- I(subdf)
    DataFrame(res, row.names=colnames(mat))
}
