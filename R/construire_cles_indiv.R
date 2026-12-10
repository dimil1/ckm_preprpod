#' Generate individual record keys
#'
#' Adds random decimal keys to microdata for Cell Key Method implementation.
#'
#' @param microdata data.frame. Input microdata
#' @param name Character. Name of the key column (default: "rkey").
#' @param nb_decim Integer Minimal resolution of the keys,
#'   in decimal digits (10^-nb_decim). If NULL (default), the finest
#'   resolution that keeps sums of keys exact for nrow(microdata) records
#'  @param int_key bolean. if `TRUE` draw integer keys instead of float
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
build_individual_keys <- function(microdata, name="rkey" ,nb_decim = NULL,
                                  int_key=F
                                  ){


  assertthat::assert_that(
    is.data.frame(microdata),
    msg = "The input data must be a data frame."
  )

  if(name%in%names(microdata)) warning(sprintf("A collumn named '%s' is alredy present in the data and will be replaced by the individuals keys",name))

  N <- nrow(microdata)

  assertthat::assert_that(
    N > 0,
    msg = "The input data must contain at least one row."
  )

  bits_max <- min(32, floor(53 - log2(N)))

  if (is.null(nb_decim)) {
    bits <- bits_max
  } else{
    assertthat::assert_that(
      is.numeric(nb_decim), length(nb_decim) == 1, nb_decim == round(nb_decim),
      msg = "nb_decim must be an integer"
    )

    bits <- min(ceiling(nb_decim * log2(10)),32)
  }
  message(sprintf("record keys drawn on %s bits",bits))
  if(int_key)
    {rk<- sample.int(2^bits,N,replace = T)#en constrution

    }else rk <- floor(stats::runif(N) * 2^bits) / 2^bits

  mdata <- data.table::as.data.table(microdata)
  mdata[ , (name) := rk]

  return(mdata)
}
