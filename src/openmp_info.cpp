#include <Rcpp.h>

// [[Rcpp::export(rng = false)]]
bool fastrelief_has_openmp_cpp() {
#ifdef _OPENMP
  return true;
#else
  return false;
#endif
}
