#include "few/cg.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "math/special.hpp"

namespace qgem::few {

namespace {
constexpr double kPi = std::numbers::pi;

// Gauss-Legendre nodes on [-1, 1] (Newton on P_n), cached per size.
struct GL {
  std::vector<double> x, w;
};
const GL& gauss_legendre(int n) {
  static thread_local std::vector<GL> cache(1025);
  if (n < 2 || n > 1024) throw std::invalid_argument("gauss_legendre: 2..1024");
  GL& g = cache[n];
  if (!g.x.empty()) return g;
  g.x.resize(n);
  g.w.resize(n);
  for (int i = 0; i < n; ++i) {
    double z = std::cos(kPi * (i + 0.75) / (n + 0.5)), dp = 0;
    for (int it = 0; it < 100; ++it) {
      double p0 = 1, p1 = 0;
      for (int k = 1; k <= n; ++k) {
        const double p2 = p1;
        p1 = p0;
        p0 = ((2.0 * k - 1) * z * p1 - (k - 1.0) * p2) / k;
      }
      dp = n * (z * p0 - p1) / (z * z - 1);
      const double dz = p0 / dp;
      z -= dz;
      if (std::abs(dz) < 1e-16) break;
    }
    g.x[i] = z;
    g.w[i] = 2 / ((1 - z * z) * dp * dp);
  }
  return g;
}

// Int_0^inf t^2 h(t) e^{-t^2/2} dt by Gauss-Legendre on [0, tmax], tmax = 12
// (the weight is below 1e-30 beyond), substitution t = tmax (1+x)/2.
template <class F>
double radial_integral(F&& h, int nq) {
  const GL& g = gauss_legendre(nq);
  constexpr double tmax = 12.0;
  double s = 0;
  for (int i = 0; i < nq; ++i) {
    const double t = 0.5 * tmax * (1 + g.x[i]);
    s += g.w[i] * t * t * h(t) * std::exp(-0.5 * t * t);
  }
  return 0.5 * tmax * s;
}
}  // namespace

double overlap(const SMat& A, const SMat& B) {
  const SMat C = A + B;
  const int n = static_cast<int>(C.rows());
  return std::pow(std::pow(2 * kPi, n) / C.determinant(), 1.5);
}

double norm_factor(const SMat& A) { return 1.0 / std::sqrt(overlap(A, A)); }

// --8<-- [start:kernel]
PairKernel kernel(const SMat& A, const SMat& B, const SVec& inv_mu) {
  PairKernel k;
  const SMat C = A + B;
  const int n = static_cast<int>(C.rows());
  const double det = C.determinant();
  if (!(det > 0)) throw std::runtime_error("few::kernel: A + B not positive");
  k.Cinv = C.inverse();
  k.ov = std::pow(std::pow(2 * kPi, n) / det, 1.5);
  k.ACB = A * k.Cinv * B;
  // (3/2) tr(A Lambda^-1 B C^-1) = (3/2) sum_k (1/mu_k) (B C^-1 A)_kk
  //                              = (3/2) sum_k (1/mu_k) ACB_kk  (ACB symmetric)
  double t = 0;
  for (int i = 0; i < n; ++i) t += inv_mu(i) * k.ACB(i, i);
  k.kinetic = 1.5 * t;
  return k;
}
// --8<-- [end:kernel]

double avg_power(double c, double k) {
  if (!(k > -3)) throw std::invalid_argument("avg_power: k > -3");
  return std::pow(2 / c, 0.5 * k) *
         std::exp(std::lgamma(0.5 * (k + 3)) - std::lgamma(1.5));
}
double avg_coulomb(double c) { return std::sqrt(2 * c / kPi); }
double avg_erf_over_r(double c, double tau) {
  return 2 * tau / std::sqrt(kPi) * std::sqrt(c / (c + 2 * tau * tau));
}
double avg_gauss(double c, double beta) {
  return std::pow(c / (c + 2 * beta), 1.5);
}
double avg_exp(double c, double mu) {
  const double x = mu / std::sqrt(2 * c);
  if (x <= 1.0) return (1 + 2 * x * x) * erfcx(x) - 2 * x / std::sqrt(kPi);
  // For large x the two terms cancel to ~1/(sqrt(pi) x^3): relative loss ~x^4.
  // Use the stable moment recursion of the two-body code instead:
  // <e^{-mu r}> = 4 pi (c/2pi)^{3/2} Int r^2 e^{-c r^2/2 - mu r} dr.
  double Q[3];
  screened_moments(2, 0.5 * c, mu, Q);
  return 4 * kPi * std::pow(c / (2 * kPi), 1.5) * Q[2];
}

double avg_numeric(double c, double (*f)(double, const void*), const void* ctx,
                   int nq) {
  // r = t / sqrt(c): <f> = sqrt(2/pi) Int t^2 f(t/sqrt c) e^{-t^2/2} dt
  const double sc = 1 / std::sqrt(c);
  return std::sqrt(2 / kPi) *
         radial_integral([&](double t) { return f(t * sc, ctx); }, nq);
}

double momentum_average(double s2, double (*g)(double, const void*),
                        const void* ctx, int nq) {
  const double s = std::sqrt(s2);
  return std::sqrt(2 / kPi) *
         radial_integral([&](double t) { return g(t * s, ctx); }, nq);
}

}  // namespace qgem::few
