#' Generate individual record keys
#'
#' Adds random decimal keys to microdata for Cell Key Method implementation.
#'
#' @param microdata data.frame. Input microdata
#' @param nb_decim Integer. Key precision (auto-calculated if NULL)
#' @param bits Integer between 1 and 32. Key precision in bits
#'
#' @return data.table with added 'rkey' column
#' @export
#' @examples
#' data("dtest")
#' set.seed(123)
#' dtest_with_keys <- build_individual_keys(dtest)
#'
#' @importFrom stats runif
#' @importFrom data.table as.data.table
build_individual_keys <- function(microdata, bits=32L, nb_decim = NULL){

  assertthat::assert_that(
    is.data.frame(microdata),
    msg = "The input data must be a data frame."
  )

  N <- nrow(microdata)

  assertthat::assert_that(
    N > 0,
    msg = "The input data must contain at least one row."
  )
  assertthat::assert_that(
    is.numeric(bits), length(bits) == 1, bits == round(bits), bits >= 1, bits <= 32,
    msg = "bits must be an integer between 1 and 32."
  )

  if (!is.null(nb_decim)) {
    warning("`nb_decim` is deprecated and ignored: decimal rounding of the keys ",
            "Use `bits` instead (default 32 = full runif() precision).", call. = FALSE)
  }

  rk <- floor(stats::runif(N) * 2^bits) / 2^bits

  mdata <- data.table::as.data.table(microdata)
  mdata[ , rkey := rk]

  return(mdata)
}
