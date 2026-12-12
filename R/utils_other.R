.transformFactor <- function(f, arg = "block") {
    if (is.null(f)) {
        return(list(index=NULL, names=NULL))
    }

    if (is.factor(f)) {
        # Preserve ordering and number of levels, even if some of them are unused.
        lev <- factor(levels(f), levels(f), ordered = is.ordered(f))
        m <- as.integer(f)
    } else {
        # Don't use 'factor', to preserve the type of 'f' in the 'names'.
        lev <- sort(unique(f))
        m <- match(f, lev)
    }

    if (anyNA(m)) {
        stop("NA values in the provided '", arg, "'")
    }

    list(index=m - 1L, names=lev)
}

# We keep arguments that are explicitly named in 'more.args' for back-compatibility,
# in case some of these are promoted into top-level arguments at a later date.
.call <- function(FUN, essential.args, named.args, more.args) {
    all.args <- c(
        essential.args,
        named.args[!(names(named.args) %in% names(more.args))],
        more.args
    )
    do.call(FUN, all.args)
}

.checkNeighborResults <- function(index, distance) {
    stopifnot(length(dim(index)) == 2L)
    r <- range(index)
    if (!is.finite(r[1]) || r[1] < 1L) {
        stop("'index' should contain finite positive integers")
    }
    if (!is.finite(r[2]) || r[2] > ncol(index)) {
        stop("'index' should contain finite integers no greater than 'ncol(index)'")
    }
    if (!is.null(distance) && !identical(dim(index), dim(distance))) {
        stop("'index' and 'distance' should have the same dimensions")
    }
}
