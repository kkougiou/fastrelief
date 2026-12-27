#' @section Reproducibility evidence:
#' Compiled C++17 / OpenMP cartographic kernels were verified on Windows
#' x86-64 (GCC 14.3.0) to produce bit-identical numerical outputs across
#' requested thread counts on recorded fixture inputs. Cross-platform
#' bit-identity across Linux GCC/clang and macOS remains pending continuous
#' integration.
#' @keywords internal
"_PACKAGE"

#' @useDynLib fastrelief, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom terra terraOptions
#' @importFrom sf st_crs
#' @importFrom ggplot2 ggplot
NULL

#' Query OpenMP Support in `fastrelief`
#'
#' Reports whether the installed `fastrelief` shared library was compiled with
#' OpenMP multithreading support enabled.
#'
#' @return A length-1 logical value (`TRUE` if compiled with OpenMP, `FALSE`
#'   otherwise).
#' @examples
#' fastrelief_has_openmp()
#' @export
fastrelief_has_openmp <- function() {
  fastrelief_has_openmp_cpp()
}
