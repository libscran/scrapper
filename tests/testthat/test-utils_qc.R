# library(testthat); library(scrapper); source("test-utils_qc.R")

test_that("substituteThresholds works for unblocked", {
    ref <- list(A = 1, B = 2, C = list(D = 3, E = 4))

    out <- scrapper:::.substituteThresholds(ref, list(A = 10, C = list(E = 40)))
    expect_identical(out, list(A = 10, B = 2, C = list(D = 3, E = 40)))

    # block.ids doesn't get replaced.
    combined <- c(ref, list(block.ids = TRUE))
    out <- scrapper:::.substituteThresholds(combined, list(block.ids = FALSE, B = 40))
    expect_identical(out, list(A = 1, B = 40, C = list(D = 3, E = 4), block.ids = TRUE))

    # full replacement.
    alt <- list(C = list(E = 30, D = 40), B = 20, A = 10)
    out <- scrapper:::.substituteThresholds(ref, alt)
    expect_identical(out, list(A = 10, B = 20, C = list(D = 40, E = 30)))

    # no-op
    out <- scrapper:::.substituteThresholds(ref, NULL)
    expect_identical(out, ref)

    expect_error(scrapper:::.substituteThresholds(ref, list(A = 1:10)), "expected a scalar")
    expect_error(scrapper:::.substituteThresholds(ref, list(C = list(D = 10:20))), "C\\$D")
})

test_that("substituteThresholds works with blocks", {
    ref <- list(A = c(alpha = 1, bravo = 2), B = c(alpha = 3, bravo = 4), C = list(D = c(alpha = 5, bravo = 6), E = c(alpha = 7, bravo = 8)))

    # Partial replacement 
    out <- scrapper:::.substituteThresholds(ref, list(A = 10, C = list(E = 40)))
    expected <- ref
    expected$A[] <- 10
    expected$C$E[] <- 40
    expect_identical(out, expected)

    out <- scrapper:::.substituteThresholds(ref, list(B = c(alpha = 10), C = list(D = c(charlie = 40, bravo = 50))))
    expected <- ref
    expected$B["alpha"] <- 10
    expected$C$D["bravo"] <- 50
    expect_identical(out, expected)

    out <- scrapper:::.substituteThresholds(ref, list(B = c(bravo = 30, alpha = 10)))
    expected <- ref
    expected$B <- c(alpha = 10, bravo = 30)
    expect_identical(out, expected)

    # full replacement.
    alt <- list(B = c(bravo = 40, alpha = 30), C = list(E = c(bravo = 60, alpha = 50), D = c(alpha = 70, bravo = 80)), A = c(alpha = 10, bravo = 20))
    expected <- list(A = c(alpha = 10, bravo = 20), B = c(alpha = 30, bravo = 40), C = list(D = c(alpha = 70, bravo = 80), E = c(alpha = 50, bravo = 60)))
    out <- scrapper:::.substituteThresholds(ref, alt)
    expect_identical(out, expected)
})
