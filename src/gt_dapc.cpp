/******************************************************************************/

#include <Rcpp.h>
#include <cfloat>
#include <cmath>
using namespace Rcpp;

/******************************************************************************/

/**
 * @brief The contributions of the loci to the discriminant functions of
 *   gt_dapc() (var.contr), from their loadings (var.load).
 *
 * @details For each column x of var_load, x^2 / sum(x^2), where the sum
 *   leaves out NA (and NaN); if the sum is below 1e-12, 0 for every locus
 *   (NA for NA). These are the values that gt_dapc() computed in R, column by
 *   column with apply() (the function f1() of adegenet's dapc()):
 *     x2 <- x * x; temp <- sum(x2, na.rm = TRUE); x2 / temp
 *   (or ifelse(is.na(x), NA_real_, 0)), bit for bit: the squares and the
 *   quotients are the same double operations, and the sum is accumulated in
 *   the order of the loci in long double, skipping NaN, as R's sum() does
 *   (rsum() in R's summary.c), or in double if R does not use long doubles
 *   (use_long_double, from capabilities("long.double")). Here each column
 *   takes one pass to sum and one to write, without the vectors of the
 *   loci that R allocated (on 17.3M loci and 3 functions, about 3 s in R).
 *
 * @param var_load the m x K loadings of the loci on the discriminant
 *   functions
 * @param use_long_double whether R's sum() accumulates in long double
 * @return the m x K contributions, with the dimnames of var_load
 */
// [[Rcpp::export]]
NumericMatrix dapc_var_contr_cpp(const NumericMatrix& var_load,
                                 bool use_long_double) {
  const R_xlen_t m = var_load.nrow();
  const R_xlen_t K = var_load.ncol();
  NumericMatrix contr(Rcpp::no_init(var_load.nrow(), var_load.ncol()));
  const double* p_load = var_load.begin();
  double* p_contr = contr.begin();
  for (R_xlen_t k = 0; k < K; k++) {
    const double* x = p_load + k * m;
    double* out = p_contr + k * m;
    // the sum of the squares of the loadings that are not NA, in the order
    // of the loci (as rsum(), including its overflow to Inf)
    double temp;
    if (use_long_double) {
      long double s = 0.0;
      for (R_xlen_t i = 0; i < m; i++) {
        const double x2 = x[i] * x[i];
        if (!std::isnan(x2)) s += x2;
      }
      temp = (s > DBL_MAX) ? R_PosInf : static_cast<double>(s);
    } else {
      double s = 0.0;
      for (R_xlen_t i = 0; i < m; i++) {
        const double x2 = x[i] * x[i];
        if (!std::isnan(x2)) s += x2;
      }
      temp = s;
    }
    if (temp < 1e-12) {
      // no contribution, except for the loci without loadings (NA)
      for (R_xlen_t i = 0; i < m; i++) {
        out[i] = std::isnan(x[i]) ? NA_REAL : 0.0;
      }
    } else {
      for (R_xlen_t i = 0; i < m; i++) {
        const double x2 = x[i] * x[i];
        out[i] = x2 / temp;
      }
    }
  }
  // (as var.contr <- var.load did in R)
  contr.attr("dimnames") = var_load.attr("dimnames");
  return contr;
}
