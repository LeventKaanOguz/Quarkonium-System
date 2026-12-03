#include "analysis/statistics.hpp"

#include <Eigen/LU>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>

namespace qgem::analysis {

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

// continued fraction of the incomplete beta function (modified Lentz)
double beta_fraction(double a, double b, double x) {
  const double tiny = 1e-300;
  const double qab = a + b, qap = a + 1.0, qam = a - 1.0;
  double c = 1.0, d = 1.0 - qab * x / qap;
  if (std::fabs(d) < tiny) d = tiny;
  d = 1.0 / d;
  double h = d;
  for (int m = 1; m <= 100000; ++m) {
    const int m2 = 2 * m;
    double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
    d = 1.0 + aa * d;
    if (std::fabs(d) < tiny) d = tiny;
    c = 1.0 + aa / c;
    if (std::fabs(c) < tiny) c = tiny;
    d = 1.0 / d;
    h *= d * c;
    aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
    d = 1.0 + aa * d;
    if (std::fabs(d) < tiny) d = tiny;
    c = 1.0 + aa / c;
    if (std::fabs(c) < tiny) c = tiny;
    d = 1.0 / d;
    const double del = d * c;
    h *= del;
    if (std::fabs(del - 1.0) < 3e-16) return h;
  }
  throw std::runtime_error("incomplete_beta: no convergence");
}

double polynomial(std::span<const double> c, double x) {
  double s = 0;
  for (auto it = c.rbegin(); it != c.rend(); ++it) s = s * x + *it;
  return s;
}

double log_choose(int n, int k) {
  return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0);
}
double choose(int n, int k) {
  if (k < 0 || k > n) return 0.0;
  return std::round(std::exp(log_choose(n, k)));
}

}  // namespace

double normal_sf(double z) { return 0.5 * std::erfc(z / std::numbers::sqrt2); }

double normal_isf(double q) {
  if (!(q > 0.0)) return kInf;
  if (!(q < 1.0)) return -kInf;
  if (q > 0.5) return -normal_isf(1.0 - q);
  double lo = 0.0, hi = 40.0;
  for (int i = 0; i < 200; ++i) {
    const double mid = 0.5 * (lo + hi);
    if (mid <= lo || mid >= hi) break;
    (normal_sf(mid) > q ? lo : hi) = mid;
  }
  return 0.5 * (lo + hi);
}

double incomplete_beta(double a, double b, double x) {
  if (!(a > 0) || !(b > 0))
    throw std::invalid_argument("incomplete_beta: a, b > 0");
  if (x <= 0) return 0.0;
  if (x >= 1) return 1.0;
  const double front =
      std::exp(std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) +
               a * std::log(x) + b * std::log1p(-x));
  if (x < (a + 1.0) / (a + b + 2.0)) return front * beta_fraction(a, b, x) / a;
  return 1.0 - front * beta_fraction(b, a, 1.0 - x) / b;
}

double student_coverage(double k, double nu) {
  if (!std::isfinite(nu)) return 1.0 - 2.0 * normal_sf(k);
  return 1.0 - incomplete_beta(0.5 * nu, 0.5, nu / (nu + k * k));
}

double variance_ratio_test(double F, double nu1, double nu2) {
  const double c =
      incomplete_beta(0.5 * nu1, 0.5 * nu2, nu1 * F / (nu1 * F + nu2));
  return 2.0 * std::min(c, 1.0 - c);
}

double aicc(double chi2, int p, int n) {
  if (n <= p + 1) return kInf;
  return chi2 + 2.0 * p + 2.0 * p * (p + 1) / (n - p - 1);
}

double laplace_log_evidence(double chi2, const std::vector<std::string>& names,
                            const Vec& values, const Vec& sigma,
                            const Mat& corr, double decades, double c_range) {
  const int p = static_cast<int>(names.size());
  if (values.size() != p || sigma.size() != p || corr.rows() != p ||
      corr.cols() != p)
    throw std::invalid_argument("laplace_log_evidence: sizes differ");
  Vec su(p), width(p);
  for (int i = 0; i < p; ++i) {
    const bool linear = names[i] == "c";
    su(i) = linear ? sigma(i) : sigma(i) / values(i);
    width(i) = linear ? c_range : decades * std::numbers::ln10;
  }
  const Mat C = (su * su.transpose()).cwiseProduct(corr);
  const Eigen::PartialPivLU<Mat> lu(C);
  double sign = lu.permutationP().determinant(), logdet = 0;
  for (int i = 0; i < p; ++i) {
    const double u = lu.matrixLU()(i, i);
    if (u == 0) return kNaN;
    if (u < 0) sign = -sign;
    logdet += std::log(std::fabs(u));
  }
  if (!(sign > 0) || !std::isfinite(logdet)) return kNaN;
  double lnW = 0;
  for (int i = 0; i < p; ++i) {
    // Laplace needs the posterior well inside the prior
    if (2.0 * std::sqrt(C(i, i)) > width(i)) return kNaN;
    lnW += std::log(width(i));
  }
  return -0.5 * chi2 + 0.5 * p * std::log(2.0 * std::numbers::pi) +
         0.5 * logdet - lnW;
}

namespace {
Vec weights_of(const Vec& log_weight) {
  double top = -kInf;
  for (double x : log_weight)
    if (std::isfinite(x)) top = std::max(top, x);
  Vec w = Vec::Zero(log_weight.size());
  for (Eigen::Index i = 0; i < w.size(); ++i)
    if (std::isfinite(log_weight(i))) w(i) = std::exp(log_weight(i) - top);
  const double s = w.sum();
  if (s > 0) w /= s;
  return w;
}
}  // namespace

Vec ic_weights(const Vec& criterion) { return weights_of(-0.5 * criterion); }
Vec evidence_weights(const Vec& lnz) { return weights_of(lnz); }

Vec log_predictive_density(const Vec& miss, const Vec& sd) {
  const Eigen::ArrayXd s2 = sd.array().square();
  return (-0.5 *
          ((2.0 * std::numbers::pi * s2).log() + miss.array().square() / s2))
      .matrix();
}

Vec stacking_weights(const Mat& logdens, int iterations, double tol) {
  std::vector<Eigen::Index> ok;
  for (Eigen::Index k = 0; k < logdens.rows(); ++k)
    if (logdens.row(k).allFinite()) ok.push_back(k);
  Vec out = Vec::Zero(logdens.rows());
  if (ok.empty()) return out;
  const Eigen::Index K = static_cast<Eigen::Index>(ok.size()),
                     N = logdens.cols();
  Mat P(K, N);
  for (Eigen::Index k = 0; k < K; ++k) P.row(k) = logdens.row(ok[k]);
  // a common shift leaves the argmax unchanged
  P = (P.array() - P.maxCoeff()).exp().matrix();
  Vec w = Vec::Constant(K, 1.0 / K);
  for (int it = 0; it < iterations; ++it) {
    const Vec mix = P.transpose() * w;
    const Vec next =
        w.cwiseProduct(P * mix.cwiseInverse() / static_cast<double>(N));
    const double step = (next - w).cwiseAbs().maxCoeff();
    w = next;
    if (step < tol) break;
  }
  for (Eigen::Index k = 0; k < K; ++k) out(ok[k]) = w(k);
  return out;
}

Average model_average(const Vec& x, const Vec& sigma, const Vec& w) {
  double total = 0;
  const auto use = [&](Eigen::Index i) {
    return std::isfinite(x(i)) && std::isfinite(sigma(i)) && w(i) > 0;
  };
  for (Eigen::Index i = 0; i < x.size(); ++i)
    if (use(i)) total += w(i);
  if (!(total > 0)) return {kNaN, kNaN, kNaN};
  Average a;
  for (Eigen::Index i = 0; i < x.size(); ++i)
    if (use(i)) a.mean += w(i) / total * x(i);
  double var = 0;
  for (Eigen::Index i = 0; i < x.size(); ++i)
    if (use(i)) {
      const double d = x(i) - a.mean;
      a.unconditional += w(i) / total * std::sqrt(sigma(i) * sigma(i) + d * d);
      var += w(i) / total * d * d;
    }
  a.spread = std::sqrt(var);
  return a;
}

namespace {
std::vector<Eigen::Index> order_of(const Vec& p) {
  std::vector<Eigen::Index> o(p.size());
  std::iota(o.begin(), o.end(), 0);
  std::stable_sort(o.begin(), o.end(),
                   [&](auto i, auto j) { return p(i) < p(j); });
  return o;
}
}  // namespace

Vec holm(const Vec& p) {
  const auto o = order_of(p);
  const auto m = p.size();
  Vec adj(m);
  double run = 0;
  for (Eigen::Index rank = 0; rank < m; ++rank) {
    run = std::max(run, std::min(1.0, (m - rank) * p(o[rank])));
    adj(o[rank]) = run;
  }
  return adj;
}

Vec benjamini_hochberg(const Vec& p) {
  const auto o = order_of(p);
  const auto m = p.size();
  Vec adj(m);
  double run = 1;
  for (Eigen::Index rank = m; rank >= 1; --rank) {
    const auto i = o[rank - 1];
    run = std::min(run, p(i) * m / rank);
    adj(i) = run;
  }
  return adj;
}

RunsTest runs_test(std::span<const double> signs) {
  std::vector<int> x;
  for (double v : signs)
    if (v > 0)
      x.push_back(1);
    else if (v < 0)
      x.push_back(0);
  const int n = static_cast<int>(x.size());
  const int n1 = static_cast<int>(std::count(x.begin(), x.end(), 1));
  const int n0 = n - n1;
  if (n1 == 0 || n0 == 0) return {kNaN, 1};
  if (n > 50) throw std::invalid_argument("runs_test: at most 50 signs");
  int observed = 1;
  for (int i = 1; i < n; ++i) observed += x[i] != x[i - 1];
  const double mean = 1.0 + 2.0 * n1 * n0 / n;
  double total = 0, hit = 0;
  for (int r = 2; r <= n; ++r) {  // arrangements with r runs
    const int k = r / 2;
    const double count =
        r % 2 == 0 ? 2.0 * choose(n1 - 1, k - 1) * choose(n0 - 1, k - 1)
                   : choose(n1 - 1, k - 1) * choose(n0 - 1, k) +
                         choose(n1 - 1, k) * choose(n0 - 1, k - 1);
    total += count;
    if (std::fabs(r - mean) >= std::fabs(observed - mean) - 1e-12) hit += count;
  }
  return {hit / total, observed};
}

double shapiro_wilk_p(std::span<const double> data) {
  std::vector<double> x;
  for (double v : data)
    if (std::isfinite(v)) x.push_back(v);
  const int n = static_cast<int>(x.size());
  if (n < 3) return kNaN;
  std::sort(x.begin(), x.end());
  if (!(x.back() > x.front())) return kNaN;
  const int half = n / 2;
  std::vector<double> a(half + 1, 0.0);  // 1-based, as in AS R94
  if (n == 3) {
    a[1] = std::numbers::sqrt2 / 2.0;
  } else {
    double summ2 = 0;
    for (int i = 1; i <= half; ++i) {
      a[i] = -normal_isf((i - 0.375) / (n + 0.25));  // negative
      summ2 += a[i] * a[i];
    }
    summ2 *= 2;
    const double ssumm2 = std::sqrt(summ2), rsn = 1.0 / std::sqrt(double(n));
    const double c1[] = {0.0,      0.221157, -0.147981,
                         -2.07119, 4.434685, -2.706056};
    const double c2[] = {0.0,       0.042981, -0.293762,
                         -1.752461, 5.682633, -3.582633};
    const double a1 = polynomial(c1, rsn) - a[1] / ssumm2;
    int first;
    double fac;
    if (n > 5) {
      const double a2 = polynomial(c2, rsn) - a[2] / ssumm2;
      fac = std::sqrt((summ2 - 2 * a[1] * a[1] - 2 * a[2] * a[2]) /
                      (1 - 2 * a1 * a1 - 2 * a2 * a2));
      a[2] = a2;
      first = 3;
    } else {
      fac = std::sqrt((summ2 - 2 * a[1] * a[1]) / (1 - 2 * a1 * a1));
      first = 2;
    }
    a[1] = a1;
    for (int i = first; i <= half; ++i) a[i] /= -fac;
  }
  const double mean = std::accumulate(x.begin(), x.end(), 0.0) / n;
  double ss = 0, b = 0;
  for (double v : x) ss += (v - mean) * (v - mean);
  for (int i = 1; i <= half; ++i) b += a[i] * (x[n - i] - x[i - 1]);
  const double W = std::min(1.0, b * b / ss);
  if (n == 3) {
    const double p = 6.0 / std::numbers::pi *
                     (std::asin(std::sqrt(W)) - std::numbers::pi / 3.0);
    return std::max(0.0, p);
  }
  double y = std::log(1.0 - W), m, s;
  if (n <= 11) {
    const double g[] = {-2.273, 0.459};
    const double c3[] = {0.544, -0.39978, 0.025054, -6.714e-4};
    const double c4[] = {1.3822, -0.77857, 0.062767, -0.0020322};
    const double gamma = polynomial(g, n);
    if (y >= gamma) return 1e-99;
    y = -std::log(gamma - y);
    m = polynomial(c3, n);
    s = std::exp(polynomial(c4, n));
  } else {
    const double c5[] = {-1.5861, -0.31082, -0.083751, 0.0038915};
    const double c6[] = {-0.4803, -0.082676, 0.0030302};
    const double ln = std::log(double(n));
    m = polynomial(c5, ln);
    s = std::exp(polynomial(c6, ln));
  }
  return normal_sf((y - m) / s);
}

double kendall_tau(std::span<const double> a, std::span<const double> b) {
  if (a.size() != b.size())
    throw std::invalid_argument("kendall_tau: sizes differ");
  std::vector<std::pair<double, double>> p;
  for (std::size_t i = 0; i < a.size(); ++i)
    if (std::isfinite(a[i]) && std::isfinite(b[i])) p.emplace_back(a[i], b[i]);
  if (p.size() < 3) return kNaN;
  double s = 0, na = 0, nb = 0;
  for (std::size_t i = 0; i < p.size(); ++i)
    for (std::size_t j = i + 1; j < p.size(); ++j) {
      const int sa = (p[i].first > p[j].first) - (p[i].first < p[j].first);
      const int sb = (p[i].second > p[j].second) - (p[i].second < p[j].second);
      s += sa * sb;
      na += sa * sa;
      nb += sb * sb;
    }
  return na > 0 && nb > 0 ? s / std::sqrt(na * nb) : kNaN;
}

double exceedance_z(double p) {
  if (!(p > 0)) return kInf;
  return normal_isf(std::min(p, 1.0) / 2.0);
}

double window_z(double value, double lo, double hi, double sigma) {
  return std::max({lo - value, value - hi, 0.0}) / sigma;
}

int best_compromise(std::span<const Grade> grades) {
  int best = -1;
  for (int i = 0; i < static_cast<int>(grades.size()); ++i) {
    if (best < 0) {
      best = i;
      continue;
    }
    const Grade &g = grades[i], &b = grades[best];
    if (std::tie(g.severity, g.n_fail, g.aic) <
        std::tie(b.severity, b.n_fail, b.aic))
      best = i;
  }
  return best;
}

}  // namespace qgem::analysis
