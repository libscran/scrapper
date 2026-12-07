#' Sanitize size factors
#'
#' Replace invalid size factors, i.e., zero, negative, infinite or NaN values.
#' Such size factors can occasionally arise if, e.g., insufficient quality control was performed upstream.
#' Removing them ensures that the normalized values from \code{\link{normalizeCounts}} remain finite for sensible downstream processing.
#'
#' @param size.factors Numeric vector of size factors across cells.
#' @param handle.zero String specifying how to handle replace size factors of zero.
#' If \code{"sanitize"}, zero size factors are replaced with the lowest positive factor in \code{size.factors}.
#' This ensures that the normalized values will be large to reflect the extremity of the scaling, but still finite for sensible downstream processing. 
#' If \code{"error"}, an error is raised upon encountering a size factor of zero.
#' If \code{"ignore"}, no action is taken.
#' 
#' If \code{NULL}, the default value in \code{\link{sanitizeSizeFactorsDefaults}} is used.
#' @param handle.negative String specifying how to handle negative size factors.
#' If \code{"sanitize"}, negative size factors are replaced with the lowest positive factor in \code{size.factors}.
#' This ensures that the normalized values will be large to reflect the extremity of the scaling, but still finite for sensible downstream processing. 
#' If \code{"error"}, an error is raised upon encountering a negative size factor. 
#' If \code{"ignore"}, no action is taken.
#' 
#' If \code{NULL}, the default value in \code{\link{sanitizeSizeFactorsDefaults}} is used.
#' @param handle.infinite String specifying how to handle infinite size factors.
#' If \code{"sanitize"}, infinite size factors are replaced with the largest positive factor in \code{size.factors}.
#' This ensures that any normalized values will be, at least, finite; the choice of a relatively large replacement value reflects the extremity of the scaling.
#' If \code{"error"}, an error is raised upon encountering an infinite size factor. 
#' If \code{"ignore"}, no action is taken.
#'
#' If \code{NULL}, the default value in \code{\link{sanitizeSizeFactorsDefaults}} is used.
#' @param handle.nan String specifying how to handle NaN size factors.
#' If \code{"sanitize"}, NaN size factors are replaced with unity, e.g., scaling normalization is a no-op.
#' If \code{"error"}, an error is raised upon encountering an NaN size factor. 
#' If \code{"ignore"}, no action is taken.
#' 
#' If \code{NULL}, the default value in \code{\link{sanitizeSizeFactorsDefaults}} is used.
#' 
#' @return Numeric vector of length equal to \code{size.factors}, containing the sanitized size factors.
#'
#' @author Aaron Lun
#'
#' @examples
#' sf <- 2^rnorm(100)
#' sf[1] <- 0
#' sf[2] <- -1
#' sf[3] <- Inf
#' sf[4] <- NaN
#' sanitizeSizeFactors(sf)
#'
#' @seealso
#' The \code{sanitize_size_factors} function in \url{https://libscran.github.io/scran_norm/}. 
#'
#' @export
sanitizeSizeFactors <- function(
    size.factors,
    handle.zero = NULL,
    handle.negative = NULL,
    handle.infinite = NULL, 
    handle.nan = NULL
) {
    sanitize_size_factors(
        size.factors,
        handle_zero = handle.zero,
        handle_negative = handle.negative,
        handle_infinite = handle.infinite,
        handle_nan = handle.nan
    )
}

#' Default parameters for \code{\link{sanitizeSizeFactors}}
#' @description Default parameters from the underlying C++ library.
#' These may be overridden by defaults in the \code{\link{sanitizeSizeFactors}} function signature.
#' @return Named list containing default values for various function arguments.
#' @author Aaron Lun
#' @examples
#' sanitizeSizeFactorsDefaults()
#' @export
sanitizeSizeFactorsDefaults <- function() sanitize_size_factors_defaults()
