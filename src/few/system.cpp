#include "few/system.hpp"

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <functional>
#include <numbers>
#include <numeric>
#include <random>
#include <stdexcept>

#include "few/assembly.hpp"
#include "few/cg.hpp"
#include "few/colourspin.hpp"
#include "linalg/gep.hpp"
#include "math/special.hpp"

namespace qgem::few {

namespace {

// sqrt(2/pi) Int_0^12 s^2 f(s) e^{-s^2/2} ds, Gauss-Legendre with 400 nodes
template <class F>
cplx gaussian_weight_average(F&& f) {
  constexpr int nq = 400;
  static thread_local std::vector<double> x, w;
  if (x.empty()) {
    x.resize(nq);
    w.resize(nq);
    for (int i = 0; i < nq; ++i) {
      double z = std::cos(std::numbers::pi * (i + 0.75) / (nq + 0.5)), dp = 0;
      for (int it = 0; it < 100; ++it) {
        double p0 = 1, p1 = 0;
        for (int k = 1; k <= nq; ++k) {
          const double p2 = p1;
          p1 = p0;
          p0 = ((2.0 * k - 1) * z * p1 - (k - 1.0) * p2) / k;
        }
        dp = nq * (z * p0 - p1) / (z * z - 1);
        const double dz = p0 / dp;
        z -= dz;
        if (std::abs(dz) < 1e-16) break;
      }
      x[i] = z;
      w[i] = 2 / ((1 - z * z) * dp * dp);
    }
  }
  cplx sum = 0;
  for (int i = 0; i < nq; ++i) {
    const double sv = 6.0 * (1 + x[i]);
    sum += w[i] * sv * sv * std::exp(-0.5 * sv * sv) * f(sv);
  }
  return std::sqrt(2 / std::numbers::pi) * 6.0 * sum;
}

}  // namespace

double radial_average(const RadialTerm& t, double c) {
  switch (t.kind) {
    case RadialKind::Power:
      return avg_power(c, t.p);
    case RadialKind::Coulomb:
      return avg_coulomb(c);
    case RadialKind::ErfOverR:
      return avg_erf_over_r(c, t.p);
    case RadialKind::Gauss:
      return avg_gauss(c, t.p);
    case RadialKind::Exp:
      return avg_exp(c, t.p);
    case RadialKind::Const:
      return 1.0;
    case RadialKind::Yukawa: {
      // 4 pi (c/2pi)^{3/2} Int r e^{-c r^2/2 - p r} dr
      double Q[2];
      screened_moments(1, 0.5 * c, t.p, Q);
      return 4 * std::numbers::pi * std::pow(c / (2 * std::numbers::pi), 1.5) *
             Q[1];
    }
    case RadialKind::GaussExp:
      return std::pow(c / (c + 2 * t.p), 1.5) * avg_exp(c + 2 * t.p, t.q);
  }
  return 0.0;
}

// <f(r e^{i theta})>_c: the closed forms of radial_average continued
// analytically (principal branches; valid for theta < pi/4), the screened
// exponential by Gauss-Legendre quadrature on the real axis
cplx radial_average_scaled(const RadialTerm& t, double c, double th) {
  const cplx e1 = std::polar(1.0, th), e2 = std::polar(1.0, 2 * th);
  switch (t.kind) {
    case RadialKind::Power:
      return std::polar(1.0, t.p * th) * avg_power(c, t.p);
    case RadialKind::Coulomb:
      return avg_coulomb(c) / e1;
    case RadialKind::ErfOverR:
      return 2 * t.p / std::sqrt(std::numbers::pi) *
             std::sqrt(c / (c + 2 * t.p * t.p * e2));
    case RadialKind::Gauss:
      return std::pow(c / (c + 2 * t.p * e2), 1.5);
    case RadialKind::Exp:
      return gaussian_weight_average(
          [&](double s) { return std::exp(-t.p * e1 * s / std::sqrt(c)); });
    case RadialKind::Yukawa:
      return gaussian_weight_average([&](double s) {
        const cplx r = e1 * s / std::sqrt(c);
        return std::exp(-t.p * r) / r;
      });
    case RadialKind::GaussExp:
      return gaussian_weight_average([&](double s) {
        const cplx r = e1 * s / std::sqrt(c);
        return std::exp(-t.p * r * r - t.q * r);
      });
    case RadialKind::Const:
      return 1.0;
  }
  return 0.0;
}

std::vector<Mat> channel_functions(const FewBodyProblem& p) {
  const int N = static_cast<int>(p.m.size());
  std::vector<int> id(N);
  std::iota(id.begin(), id.end(), 0);
  const Coordinates ref = make_coordinates(p.m, id);
  const int n = N - 1;
  std::vector<Mat> out;
  for (const ChannelSpec& ch : p.channels) {
    if (static_cast<int>(ch.n.size()) != n ||
        static_cast<int>(ch.r1.size()) != n ||
        static_cast<int>(ch.rmax.size()) != n)
      throw std::invalid_argument(
          "channel_functions: one range set per coordinate");
    const Coordinates cc = make_coordinates(p.m, ch.order, ch.topo);
    const Mat T = transform(ref, cc);
    std::vector<std::vector<double>> nu(n);
    for (int k = 0; k < n; ++k) {
      const int nk = ch.n[k];
      if (nk < 1) throw std::invalid_argument("channel_functions: n >= 1");
      double r1 = ch.r1[k], rmax = ch.rmax[k];
      if (p.mass_scale_ref > 0) {
        const double x = p.mass_scale_ref / cc.mu(k);
        r1 *= std::sqrt(x);
        rmax *= std::cbrt(x);
      }
      const double q = nk > 1 ? std::pow(rmax / r1, 1.0 / (nk - 1)) : 1.0;
      for (int a = 0; a < nk; ++a) {
        const double r = r1 * std::pow(q, a);
        nu[k].push_back(1.0 / (r * r));
      }
    }
    std::vector<int> idx(n, 0);
    while (true) {
      Vec d(n);
      for (int k = 0; k < n; ++k) d(k) = 2 * nu[k][idx[k]];
      out.push_back(T.transpose() * d.asDiagonal() * T);
      int k = n - 1;
      while (k >= 0 && ++idx[k] == ch.n[k]) idx[k] = 0, --k;
      if (k < 0) break;
    }
  }
  if (p.random.n > 0) {
    std::mt19937_64 gen(p.random.seed);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    std::vector<Vec> w;
    std::vector<double> lo, hi;
    for (int i = 0; i < N; ++i)
      for (int j = i + 1; j < N; ++j) {
        w.push_back(pair_vector(ref, i, j));
        double r1 = p.random.r1, rmax = p.random.rmax;
        if (p.mass_scale_ref > 0) {
          const double x =
              p.mass_scale_ref / (p.m[i] * p.m[j] / (p.m[i] + p.m[j]));
          r1 *= std::sqrt(x);
          rmax *= std::cbrt(x);
        }
        lo.push_back(std::log(r1));
        hi.push_back(std::log(rmax));
      }
    for (int f = 0; f < p.random.n; ++f) {
      Mat A = Mat::Zero(n, n);
      for (std::size_t q = 0; q < w.size(); ++q) {
        const double b = std::exp(lo[q] + (hi[q] - lo[q]) * u(gen));
        A += (2.0 / (b * b)) * w[q] *
             w[q].transpose();  // exp(-r^2/b^2) = exp(-1/2 xi^T A xi)
      }
      out.push_back(A);
    }
  }
  return out;
}

FewBodyResult solve(const FewBodyProblem& p, int n_levels) {
  const int N = static_cast<int>(p.m.size());
  if (N < 2 || N > 5) throw std::invalid_argument("few::solve: N = 2..5");
  const int n = N - 1;

  // spatial functions
  std::vector<Mat> funcs = channel_functions(p);
  for (const Mat& e : p.extra) {
    if (e.rows() != n || e.cols() != n)
      throw std::invalid_argument(
          "few::solve: extra function of the wrong size");
    funcs.push_back(e);
  }
  if (funcs.empty()) throw std::invalid_argument("few::solve: empty basis");
  const int ns = static_cast<int>(funcs.size());
  std::vector<SMat> A(ns);
  std::vector<double> nrm(ns);
  for (int a = 0; a < ns; ++a) A[a] = funcs[a], nrm[a] = norm_factor(A[a]);

  const detail::Assembler as(p);
  const auto& col = as.col;
  const auto& spn = as.spn;
  const auto& G = as.group;
  const auto& perms = as.perms;
  const auto& inv_mu = as.inv_mu;
  const auto& ref = as.ref;
  const double invG = as.invG;
  const int nc = as.nc, nsp = as.nsp, nsc = as.nsc;
  const bool has_colour = !p.anti.empty();
  using detail::PermData;

  // rms pairs: every distinct pair. r_ij^2 does not commute with the
  // permutations unless (i, j) is mapped onto itself, and only the ket is
  // (anti)symmetrised, so each pair uses the average of r^2 over its orbit
  // under G: in a state of definite symmetry that equals <r_ij^2> itself.
  std::vector<std::pair<int, int>> rpairs;
  std::vector<std::vector<SVec>> rw;
  for (int i = 0; i < N; ++i)
    for (int j = i + 1; j < N; ++j) {
      rpairs.emplace_back(i, j);
      std::vector<SVec> orbit;
      for (const auto& perm : G)
        orbit.push_back(pair_vector(ref, perm[i], perm[j]));
      rw.push_back(orbit);
    }

  const int D = ns * nsc;
  if (D > p.max_dim)
    throw std::invalid_argument(
        "few::solve: dimension " + std::to_string(D) + " (" +
        std::to_string(ns) + " spatial functions x " + std::to_string(nsc) +
        " spin-colour states) exceeds " + std::to_string(p.max_dim) +
        "; reduce the ranges per coordinate (n) or the random set");
  const bool csm = p.csm_theta > 0;
  if (csm && !(p.csm_theta < std::numbers::pi / 4))
    throw std::invalid_argument(
        "few::solve: complex-scaling angle in (0, pi/4)");
  Mat H = Mat::Zero(D, D), S = Mat::Zero(D, D);
  CMat Hc = csm ? CMat(CMat::Zero(D, D)) : CMat();
  Mat blkH(nsc, nsc), blkS(nsc, nsc);
  CMat blkHc = CMat::Zero(nsc, nsc);
  for (int a = 0; a < ns; ++a)
    for (int b = a; b < ns; ++b) {
      as.block(A[a], nrm[a], A[b], nrm[b], blkH, blkS, csm ? &blkHc : nullptr);
      auto put = [&](Mat& M, const Mat& blk) {
        M.block(a * nsc, b * nsc, nsc, nsc) = blk;
        if (b != a) M.block(b * nsc, a * nsc, nsc, nsc) = blk.transpose();
      };
      put(H, blkH);
      put(S, blkS);
      if (csm) {
        Hc.block(a * nsc, b * nsc, nsc, nsc) = blkHc;
        if (b != a) Hc.block(b * nsc, a * nsc, nsc, nsc) = blkHc.transpose();
      }
    }
  if (csm) Hc = (0.5 * (Hc + Hc.transpose())).eval();  // complex symmetric
  // diagonal spin-colour blocks of a == b were filled from one side only
  H = 0.5 * (H + H.transpose());
  S = 0.5 * (S + S.transpose());

  // Functions that the (anti)symmetriser annihilates have <a|A|a> = 0 (the
  // functions are normalised, so the diagonal is in [0, 1]): drop them before
  // the orthogonalisation, so that round-off never survives as a direction.
  std::vector<int> keep;
  for (int i = 0; i < D; ++i)
    if (S(i, i) > 1e-10) keep.push_back(i);
  if (keep.empty())
    throw std::runtime_error(
        "few::solve: every function is annihilated by the (anti)symmetriser "
        "(no state with these quantum numbers in the basis)");
  const int K = static_cast<int>(keep.size());
  auto sub = [&](const Mat& M) {
    Mat r(K, K);
    for (int a = 0; a < K; ++a)
      for (int b = 0; b < K; ++b) r(a, b) = M(keep[a], keep[b]);
    return r;
  };
  if (K < D) {
    H = sub(H);
    S = sub(S);
    if (csm) {
      CMat rc(K, K);
      for (int a = 0; a < K; ++a)
        for (int b = 0; b < K; ++b) rc(a, b) = Hc(keep[a], keep[b]);
      Hc = rc;
    }
  }
  std::vector<cplx> csmE;
  if (csm) {
    const Mat X = orthonormalizer(S, p.eta);
    const CMat Ht = X.transpose().cast<cplx>() * Hc * X.cast<cplx>();
    Hc.resize(0, 0);
    Eigen::ComplexEigenSolver<CMat> ces(Ht, false);
    if (ces.info() != Eigen::Success)
      throw std::runtime_error("few::solve: complex eigensolver failed");
    for (int i = 0; i < ces.eigenvalues().size(); ++i)
      csmE.push_back(ces.eigenvalues()(i));
    std::sort(csmE.begin(), csmE.end(),
              [](const cplx& x, const cplx& y) { return x.real() < y.real(); });
  }
  const GepResult g = solve_gep(H, S, p.eta);
  H.resize(0, 0);
  S.resize(0, 0);
  FewBodyResult r;
  r.csm_E = std::move(csmE);
  r.n_spatial = ns;
  r.n_sc = nsc;
  r.dim = D;
  r.n_kept = g.n_kept;
  for (const auto& c : col) r.colour_labels.push_back(c.label);
  for (const auto& s : spn) r.spin_labels.push_back(s.label);
  r.rms_pairs = rpairs;
  const int nl = std::min<int>(n_levels, static_cast<int>(g.E.size()));
  // eigenvectors on the full index set (zeros for the dropped functions)
  Mat Cf = Mat::Zero(D, nl);
  for (int l = 0; l < nl; ++l)
    for (int q = 0; q < K; ++q) Cf(keep[q], l) = g.C(q, l);
  // second pass: observables contracted with the eigenvectors, no stored
  // matrices (sum_ab c_a M_ab c_b over the upper triangle, mirrored)
  const int nobs_r = p.observables ? static_cast<int>(rpairs.size()) : 0;
  const int nobs_c = p.observables && has_colour ? nc : 0;
  Mat accR = Mat::Zero(nobs_r, nl), accC = Mat::Zero(nobs_c, nl);
  if (nobs_r + nobs_c > 0) {
    Mat blk(nsc, nsc);
    for (int a = 0; a < ns; ++a)
      for (int b = a; b < ns; ++b) {
        const double mult = (b == a) ? 1.0 : 2.0;
        std::vector<Mat> blkR(nobs_r, Mat::Zero(nsc, nsc)),
            blkC(nobs_c, Mat::Zero(nsc, nsc));
        for (const PermData& pd : perms) {
          const SMat B = pd.T.transpose() * A[b] * pd.T;
          const PairKernel k = kernel(A[a], B, inv_mu);
          const double sP = k.ov * nrm[a] * nrm[b] * pd.chi * invG;
          for (int q = 0; q < nobs_r; ++q) {
            double r2 = 0;
            for (const SVec& v : rw[q]) r2 += avg_power(k.c_of(v), 2.0);
            blkR[q] += (sP * r2 / static_cast<double>(rw[q].size())) * pd.O0;
          }
          for (int q = 0; q < nobs_c; ++q) blkC[q] += sP * pd.Pcol[q];
        }
        for (int l = 0; l < nl; ++l) {
          const auto ca = Cf.col(l).segment(a * nsc, nsc),
                     cb = Cf.col(l).segment(b * nsc, nsc);
          for (int q = 0; q < nobs_r; ++q)
            accR(q, l) += mult * ca.dot(blkR[q] * cb);
          for (int q = 0; q < nobs_c; ++q)
            accC(q, l) += mult * ca.dot(blkC[q] * cb);
        }
      }
  }
  for (int l = 0; l < nl; ++l) {
    FewBodyLevel lv;
    lv.E = g.E(l);
    for (int q = 0; q < nobs_c; ++q) lv.colour_weight.push_back(accC(q, l));
    for (int q = 0; q < nobs_r; ++q)
      lv.rms.push_back(std::sqrt(std::max(0.0, accR(q, l))));
    r.levels.push_back(lv);
  }
  return r;
}

}  // namespace qgem::few
