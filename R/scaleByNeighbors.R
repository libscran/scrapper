#' Scale and combine multiple embeddings 
#'
#' Scale multiple embeddings (usually derived from different modalities for the same cells) so that their within-population variances are comparable,
#' and then combine them into a single embedding matrix for further analyses like clustering, t-SNE, etc.
#' The aim is to equalize uninteresting variance across modalities so that high technical variance in one modality does not drown out interesting biology in another modality.
#'
#' @param x List of numeric matrices of principal components or other embeddings, one for each modality.
#' For each entry, rows are dimensions and columns are cells.
#' All entries should have the same number of columns but may have different numbers of rows.
#' @param block Factor specifying the block of origin (e.g., batch, sample) for each cell in \code{x}.
#' If provided, the scaling factor is computed as a weighted average across blocks to ensure that block effects do not inflate the within-population variance.
#' Alternatively \code{NULL}, if all cells are from the same block.
#' @param block.weight.policy String specifying the policy to use for weighting different blocks when computing the average scaling factor.
#' See the argument of the same name in \code{\link{computeBlockWeights}} for more detail.
#'
#' If \code{NULL}, the default value in \code{\link{scaleByNeighborsDefaults}} is used.
#'
#' This argument is only used if \code{block} is not \code{NULL}.
#' @param variable.block.weight Numeric vector of length 2, specifying the parameters for variable block weighting.
#' See the argument of the same name in \code{\link{computeBlockWeights}} for more detail.
#'
#' If \code{NULL}, the default value in \code{\link{scaleByNeighborsDefaults}} is used.
#'
#' This argument is only used if \code{block} is not \code{NULL} and \code{block.weight.policy = "variable"}.
#' @param num.neighbors Integer scalar specifying the number of neighbors to use to define the scaling factor.
#'
#' If \code{NULL}, the default value in \code{\link{scaleByNeighborsDefaults}} is used.
#' @param BNPARAM A \link[BiocNeighbors]{BiocNeighborParam} object specifying how to perform the neighbor search.
#' @param num.threads Integer scalar specifying the number of threads to use.
#'
#' If \code{NULL}, the default value in \code{\link{scaleByNeighborsDefaults}} is used.
#' @param modality.weights Numeric vector of length equal to that of \code{x}, specifying the weights to apply to each modality.
#' Each value represents a multiplier of the within-population variance of its modality, i.e., larger values increase the contribution of that modality in the combined output matrix.
#' \code{NULL} is equivalent to an all-1 vector, i.e., all modalities are scaled to have the same within-population variance.
#' @param weights Deprecated, use \code{modality.weights} instead.
#'
#' @return List containing \code{scaling}, a vector of scaling factors to be aplied to each embedding;
#' and \code{combined}, a numeric matrix creating by scaling each entry of \code{x} by \code{scaling} and then \code{rbind}ing them together.
#'
#' @seealso
#' \url{https://libscran.github.io/mumosa/}, for the basis and caveats of this approach.
#'
#' \code{\link{scaleByNeighbors.se}}, to combine embeddings in a \link[SingleCellExperiment]{SingleCellExperiment}.
#'
#' @examples
#' pcs <- list(
#'     gene = matrix(rnorm(10000), ncol=200),
#'     protein = matrix(rnorm(1000, sd=3), ncol=200),
#'     guide = matrix(rnorm(2000, sd=5), ncol=200)
#' )
#'
#' out <- scaleByNeighbors(pcs)
#' out$scaling
#' dim(out$combined)
#' @author Aaron Lun
#' @export
#' @importFrom BiocNeighbors defineBuilder AnnoyParam
scaleByNeighbors <- function(
    x,
    num.neighbors = NULL,
    block = NULL,
    block.weight.policy = NULL,
    variable.block.weight = NULL,
    num.threads = NULL,
    modality.weights= NULL,
    weights = modality.weights,
    BNPARAM = AnnoyParam()
) {
    .checkSEX(x, "scaleByNeighbors.se")

    x <- as.list(x)
    nmod <- length(x)
    ref.ncol <- ncol(x[[1]])
    for (i in seq_along(x)) {
        x[[i]] <- as.matrix(x[[i]])
        if (ncol(x[[i]]) != ref.ncol) {
            stop("all entries of 'x' should have the same number of columns")
        }
    }

    block <- .transformFactor(block)

    scaling <- scale_by_neighbors(
        num_cells = ref.ncol,
        embedding = x,
        num_neighbors = num.neighbors,
        block = block$index,
        num_blocks = length(block$names),
        block_weight_policy = block.weight.policy,
        variable_block_weight = variable.block.weight,
        nn_builder = defineBuilder(BNPARAM)$builder,
        num_threads = num.threads
    )

    if (!is.null(weights)) {
        scaling <- scaling * sqrt(weights)
    }

    names(scaling) <- names(x)
    for (i in seq_along(x)) {
        x[[i]] <- x[[i]] * scaling[i]
    }

    list(
         scaling = scaling,
         combined = do.call(rbind, x)
    )
}

#' Default parameters for \code{\link{scaleByNeighbors}}
#' @description Default parameters from the underlying C++ library.
#' These may be overridden by defaults in the \code{\link{scaleByNeighbors}} function signature.
#' @param block See the argument of the same name in \code{\link{scaleByNeighbors}}.
#' @return Named list containing default values for various function arguments.
#' These values may change depending on whether \code{block} is supplied.
#' @author Aaron Lun
#' @examples
#' scaleByNeighborsDefaults()
#' @export
scaleByNeighborsDefaults <- function(block=NULL) scale_by_neighbors_defaults(!is.null(block))
