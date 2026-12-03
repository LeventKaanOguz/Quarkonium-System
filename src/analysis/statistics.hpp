#pragma once
// Model-selection and model-averaging statistics: information criteria and
// Laplace evidence, predictive scores and weights, model averaging, multiple
// testing, residual tests, rank agreement and the severity of failed checks.
// (aic, bic, chi2_sf, chi2_quantile: stats/stats.hpp.)
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "core/types.hpp"

namespace qgem::analysis {

// ---- distributions
double normal_sf(double z);   ///< P(Z > z)
double normal_isf(double q);  ///< the z with P(Z > z) = q, 0 < q < 1
/// The regularized incomplete beta function I_x(a, b).
double incomplete_beta(double a, double b, double x);
/// P(|T| < k) for T ~ t_nu; the normal coverage for nu = infinity.
double student_coverage(double k, double nu);
/// Two-sided p-value of F = (chi2_1/nu1)/(chi2_2/nu2) ~ F(nu1, nu2).
double variance_ratio_test(double F, double nu1, double nu2);

// ---- information criteria
/// AIC with the small-sample correction; infinity if n <= p + 1.
double aicc(double chi2, int p, int n);
/// ln Z (up to a model-independent constant) of a Gaussian likelihood
/// exp(-chi2/2) with flat priors: `decades` decades in every log-parameter,
/// `c_range` GeV in the parameter called "c". `sigma` and `corr` are the
/// physical errors and correlations. NaN if the covariance is not positive
/// definite or the posterior is not inside the prior.
double laplace_log_evidence(double chi2, const std::vector<std::string>& names,
                            const Vec& values, const Vec& sigma,
                            const Mat& corr, double decades = 1.0,
                            double c_range = 1.0);
/// exp(-Delta/2) weights of a criterion on the -2 ln scale; 0 for non-finite.
Vec ic_weights(const Vec& criterion);
/// Posterior model probabilities from ln Z at equal prior odds (also the
/// pseudo-BMA weights of elpd_loo, Yao et al. 2018).
Vec evidence_weights(const Vec& lnz);

// ---- predictive scores
/// Pointwise ln N(miss; 0, sd^2).
Vec log_predictive_density(const Vec& miss, const Vec& sd);
/// Stacking of predictive distributions: maximise sum_i ln sum_k w_k p_ik over
/// the simplex (EM). `logdens`: models x points; a model with a non-finite
/// entry gets weight 0.
Vec stacking_weights(const Mat& logdens, int iterations = 5000,
                     double tol = 1e-12);

// ---- model averaging (Burnham and Anderson)
struct Average {
  double mean = 0;
  double unconditional = 0;  ///< sum w sqrt(sigma^2 + (x - mean)^2)
  double spread = 0;         ///< sqrt(sum w (x - mean)^2)
};
Average model_average(const Vec& x, const Vec& sigma, const Vec& w);

// ---- multiple testing
Vec holm(const Vec& p);
Vec benjamini_hochberg(const Vec& p);

// ---- residual structure
struct RunsTest {
  double p = 0;  ///< NaN if all signs are equal
  int runs = 0;
};
/// Exact two-sided Wald-Wolfowitz runs test on the signs (zeros dropped).
RunsTest runs_test(std::span<const double> signs);
/// Shapiro-Wilk p-value (Royston's algorithm AS R94); NaN for fewer than 3
/// finite values or a constant sample. Non-finite values are dropped.
double shapiro_wilk_p(std::span<const double> x);

// ---- rank agreement
/// Kendall's tau-b; non-finite pairs dropped; NaN for fewer than 3.
double kendall_tau(std::span<const double> a, std::span<const double> b);

// ---- severity of a failed check
/// Standard deviations equivalent to a two-sided p-value; p <= 0 gives inf.
double exceedance_z(double p);
/// Distance beyond the nearest edge of [lo, hi] in units of sigma.
double window_z(double value, double lo, double hi, double sigma);

struct Grade {
  double severity = 0;  ///< the largest exceedance among the failed checks
  int n_fail = 0;
  double aic = 0;
};
/// Index of the model whose worst failed check is the mildest (ties: fewer
/// failed checks, then the lower AIC, then the first); -1 if empty.
int best_compromise(std::span<const Grade> grades);

}  // namespace qgem::analysis
