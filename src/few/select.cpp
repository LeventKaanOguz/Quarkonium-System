// Stochastic variational selection.
//
// The basis is held as orthonormal eigenvectors C (C^T S C = 1, C^T H C =
// diag E). A candidate brings nsc functions (one per spin-colour state). Their
// parts outside the span of C, orthonormalised, couple to the eigenvectors
// through w and among themselves through h:
//
//   H' = [ diag E   w ]
//        [ w^T      h ]
//
// By Sylvester's law of inertia, H' has an eigenvalue below lambda < E_0 if and
// only if h - lambda - w^T (diag E - lambda)^{-1} w has a negative
// eigenvalue, an nsc x nsc matrix: the new lowest level of every candidate
// follows from a bisection without any large diagonalisation.
#include "few/select.hpp"

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <string>

#include "few/assembly.hpp"
#include "few/cg.hpp"
#include "linalg/gep.hpp"
#include "stats/rng.hpp"

namespace qgem::few {

namespace {

/// A Jacobi tree in which candidates are products of Gaussians.
struct Tree {
  Mat T;   ///< xi_tree = T xi_reference
  Vec mu;  ///< reduced mass of each coordinate
};

/// A candidate: tree < 0: fully correlated, one range per pair; otherwise a
/// product Gaussian in that tree, one range per coordinate.
struct Candidate {
  int tree = -1;
  std::vector<double> range;
};

class Generator {
 public:
  Generator(const detail::Assembler& as, const SelectionSpec& s)
      : as_(as), s_(s), rng_(s.seed) {
    const FewBodyProblem& p = as.p;
    for (int i = 0; i < as.N; ++i)
      for (int j = i + 1; j < as.N; ++j) {
        pair_.push_back(pair_vector(as.ref, i, j));
        pair_mu_.push_back(p.m[i] * p.m[j] / (p.m[i] + p.m[j]));
      }
    // every K-type tree (the first two particles in ascending order), and the
    // trees of the problem's other channels
    std::vector<int> order(as.N);
    std::iota(order.begin(), order.end(), 0);
    do {
      if (order[0] < order[1]) add_tree(order, Topology::K);
    } while (std::next_permutation(order.begin(), order.end()));
    for (const ChannelSpec& ch : p.channels)
      if (ch.topo != Topology::K) add_tree(ch.order, ch.topo);
  }

  Candidate draw() {
    Candidate c;
    if (rng_.uniform() < 0.5) {
      for (double mu : pair_mu_) c.range.push_back(range(mu));
    } else {
      c.tree = std::min(static_cast<int>(rng_.uniform() * trees_.size()),
                        static_cast<int>(trees_.size()) - 1);
      for (int k = 0; k < as_.n; ++k)
        c.range.push_back(range(trees_[c.tree].mu(k)));
    }
    return c;
  }

  /// a neighbour of a successful candidate: every range times a log-normal
  Candidate near(Candidate c) {
    for (double& r : c.range) r *= std::exp(0.25 * rng_.normal());
    return c;
  }

  SMat matrix(const Candidate& c) const {
    Mat A = Mat::Zero(as_.n, as_.n);
    if (c.tree < 0) {
      for (std::size_t q = 0; q < pair_.size(); ++q) {
        const Vec v = pair_[q];
        A += (2.0 / (c.range[q] * c.range[q])) * v * v.transpose();
      }
    } else {
      Vec d(as_.n);
      for (int k = 0; k < as_.n; ++k) d(k) = 2.0 / (c.range[k] * c.range[k]);
      const Mat& T = trees_[c.tree].T;
      A = T.transpose() * d.asDiagonal() * T;
    }
    return A;
  }

 private:
  void add_tree(const std::vector<int>& order, Topology t) {
    const Coordinates c = make_coordinates(as_.p.m, order, t);
    trees_.push_back({transform(as_.ref, c), c.mu});
  }

  /// log-uniform in the window, scaled with the reduced mass
  double range(double mu) {
    double lo = s_.r1, hi = s_.rmax;
    if (as_.p.mass_scale_ref > 0) {
      const double x = as_.p.mass_scale_ref / mu;
      lo *= std::sqrt(x);
      hi *= std::cbrt(x);
    }
    return lo * std::exp(rng_.uniform() * std::log(hi / lo));
  }

  const detail::Assembler& as_;
  const SelectionSpec& s_;
  Rng rng_;
  std::vector<Vec> pair_;
  std::vector<double> pair_mu_;
  std::vector<Tree> trees_;
};

/// Orthonormalise the columns of a block with overlap s: s -> T with
/// T^T s T = 1, dropping directions of squared norm below `cut`.
Mat block_orthonormalizer(const Mat& s, double cut) {
  Eigen::SelfAdjointEigenSolver<Mat> es(0.5 * (s + s.transpose()));
  std::vector<int> keep;
  for (int i = 0; i < es.eigenvalues().size(); ++i)
    if (es.eigenvalues()(i) > cut) keep.push_back(i);
  Mat T(s.rows(), static_cast<Eigen::Index>(keep.size()));
  for (std::size_t i = 0; i < keep.size(); ++i)
    T.col(i) =
        es.eigenvectors().col(keep[i]) / std::sqrt(es.eigenvalues()(keep[i]));
  return T;
}

/// The lowest eigenvalue of [diag E, w; w^T, h] if it lies below E(0) - eps,
/// otherwise E(0).
double lowest_with(const Vec& E, const Mat& w, const Mat& h) {
  auto below = [&](double lambda) {  // is there an eigenvalue below lambda?
    const Mat q = w.array().colwise() / (E.array() - lambda);
    Mat M = h - w.transpose() * q;
    M.diagonal().array() -= lambda;
    return Eigen::SelfAdjointEigenSolver<Mat>(0.5 * (M + M.transpose()),
                                              Eigen::EigenvaluesOnly)
               .eigenvalues()(0) < 0;
  };
  constexpr double eps = 1e-10;
  double hi = E(0) - eps;
  if (!below(hi)) return E(0);
  double step = 1e-2, lo = E(0) - step;
  while (below(lo)) step *= 2, lo -= step;
  for (int it = 0; it < 40 && hi - lo > eps; ++it) {
    const double mid = 0.5 * (lo + hi);
    (below(mid) ? hi : lo) = mid;
  }
  return hi;
}

}  // namespace

Selection select_functions(const FewBodyProblem& p, const SelectionSpec& s) {
  if (s.n_add < 0 || s.pool < 1 || s.take < 1)
    throw std::invalid_argument(
        "select_functions: n_add >= 0, pool >= 1 and take >= 1");
  if (!(s.r1 > 0 && s.rmax >= s.r1))
    throw std::invalid_argument("select_functions: 0 < r1 <= rmax");
  if (!(s.cut > 0 && s.max_overlap > 0 && s.max_overlap <= 1))
    throw std::invalid_argument(
        "select_functions: cut > 0 and 0 < max_overlap <= 1");
  FewBodyProblem q = p;
  q.observables = false;
  q.csm_theta = 0;
  const detail::Assembler as(q);
  const int n = as.n, nsc = as.nsc;

  std::vector<Mat> start = channel_functions(q);
  for (const Mat& e : q.extra) {
    if (e.rows() != n || e.cols() != n)
      throw std::invalid_argument(
          "select_functions: extra function of the wrong size");
    start.push_back(e);
  }
  if (start.empty())
    throw std::invalid_argument("select_functions: empty starting basis");
  const int n0 = static_cast<int>(start.size());
  const long dmax = static_cast<long>(n0 + s.n_add) * nsc;
  if (dmax > p.max_dim)
    throw std::invalid_argument("select_functions: dimension " +
                                std::to_string(dmax) + " exceeds " +
                                std::to_string(p.max_dim));

  std::vector<SMat> A;
  std::vector<double> nrm;
  for (const Mat& f : start) {
    A.push_back(f);
    nrm.push_back(norm_factor(A.back()));
  }
  Mat H = Mat::Zero(dmax, dmax), S = Mat::Zero(dmax, dmax);
  Mat bh(nsc, nsc), bs(nsc, nsc);
  auto store = [&](int a, int b) {  // blocks (a, b) and (b, a), a <= b
    as.block(A[a], nrm[a], A[b], nrm[b], bh, bs);
    if (a == b) {
      bh = (0.5 * (bh + bh.transpose())).eval();
      bs = (0.5 * (bs + bs.transpose())).eval();
    }
    H.block(a * nsc, b * nsc, nsc, nsc) = bh;
    H.block(b * nsc, a * nsc, nsc, nsc) = bh.transpose();
    S.block(a * nsc, b * nsc, nsc, nsc) = bs;
    S.block(b * nsc, a * nsc, nsc, nsc) = bs.transpose();
  };
  for (int a = 0; a < n0; ++a)
    for (int b = a; b < n0; ++b) store(a, b);

  // the starting basis: orthonormal eigenvectors on the full index set
  Eigen::Index D = static_cast<Eigen::Index>(n0) * nsc;
  Mat C;
  Vec E;
  {
    std::vector<int> keep;
    for (int i = 0; i < D; ++i)
      if (S(i, i) > 1e-10) keep.push_back(i);
    if (keep.empty())
      throw std::runtime_error(
          "select_functions: every starting function is annihilated by the "
          "(anti)symmetriser");
    const auto K = static_cast<Eigen::Index>(keep.size());
    Mat h(K, K), o(K, K);
    for (Eigen::Index a = 0; a < K; ++a)
      for (Eigen::Index b = 0; b < K; ++b)
        h(a, b) = H(keep[a], keep[b]), o(a, b) = S(keep[a], keep[b]);
    const Mat X = orthonormalizer(o, s.cut);
    Eigen::SelfAdjointEigenSolver<Mat> es(X.transpose() * h * X);
    E = es.eigenvalues();
    const Mat Ck = X * es.eigenvectors();
    C = Mat::Zero(D, E.size());
    for (Eigen::Index a = 0; a < K; ++a) C.row(keep[a]) = Ck.row(a);
  }

  Selection out;
  auto record = [&] {
    out.history.push_back(
        {static_cast<int>(A.size()), static_cast<int>(E.size()), E(0)});
  };
  record();

  Generator gen(as, s);
  std::vector<Candidate> winners;
  while (static_cast<int>(out.functions.size()) < s.n_add) {
    const int take =
        std::min(s.take, s.n_add - static_cast<int>(out.functions.size()));
    // a quarter of the pool searches near the last round's winners
    const int near = winners.empty() ? 0 : s.pool / 4;
    std::vector<Candidate> pool;
    for (int i = 0; i < s.pool - near; ++i) pool.push_back(gen.draw());
    for (int i = 0; i < near; ++i)
      pool.push_back(gen.near(winners[i % winners.size()]));
    const int ns = static_cast<int>(A.size());
    const int m = static_cast<int>(pool.size());
    std::vector<SMat> Ac(m);
    std::vector<double> nc(m);
    Mat Sc(D, m * nsc), Hc(D, m * nsc);
    std::vector<Mat> hcc(m), scc(m);
    for (int c = 0; c < m; ++c) {
      Ac[c] = gen.matrix(pool[c]);
      nc[c] = norm_factor(Ac[c]);
      for (int a = 0; a < ns; ++a) {
        as.block(A[a], nrm[a], Ac[c], nc[c], bh, bs);
        Hc.block(a * nsc, c * nsc, nsc, nsc) = bh;
        Sc.block(a * nsc, c * nsc, nsc, nsc) = bs;
      }
      as.block(Ac[c], nc[c], Ac[c], nc[c], bh, bs);
      hcc[c] = 0.5 * (bh + bh.transpose());
      scc[c] = 0.5 * (bs + bs.transpose());
    }
    const Mat Y = C.transpose() * Sc, Z = C.transpose() * Hc;

    // score: the new lowest level with this candidate alone
    std::vector<std::pair<double, int>> score;
    for (int c = 0; c < m; ++c) {
      const Mat y = Y.middleCols(c * nsc, nsc), z = Z.middleCols(c * nsc, nsc);
      const Mat Ey = E.asDiagonal() * y;
      const Mat o = scc[c] - y.transpose() * y;
      const Mat T = block_orthonormalizer(o, s.cut);
      if (T.cols() == 0) continue;
      const Mat h =
          hcc[c] - y.transpose() * z - z.transpose() * y + y.transpose() * Ey;
      const Mat w = (z - Ey) * T;
      const Mat hT = T.transpose() * h * T;
      score.emplace_back(lowest_with(E, w, 0.5 * (hT + hT.transpose())), c);
    }
    if (score.empty()) break;
    std::stable_sort(
        score.begin(), score.end(),
        [](const auto& x, const auto& y) { return x.first < y.first; });
    std::vector<int> accepted;
    for (const auto& [level, c] : score) {
      if (static_cast<int>(accepted.size()) >= take) break;
      bool close = false;
      for (int d : accepted)
        if (kernel(Ac[c], Ac[d], as.inv_mu).ov * nc[c] * nc[d] > s.max_overlap)
          close = true;
      if (!close) accepted.push_back(c);
    }

    winners.clear();
    for (int c : accepted) {
      winners.push_back(pool[c]);
      A.push_back(Ac[c]);
      nrm.push_back(nc[c]);
      out.functions.push_back(Mat(Ac[c]));
      const int last = static_cast<int>(A.size()) - 1;
      for (int a = 0; a <= last; ++a) store(a, last);
    }

    // enlarge the eigenbasis: orthonormalise the new directions against it
    // (twice, for stability) and diagonalise the bordered matrix
    const Eigen::Index Dn = static_cast<Eigen::Index>(A.size()) * nsc;
    const Eigen::Index add = Dn - D;
    Mat Cx = Mat::Zero(Dn, C.cols());
    Cx.topRows(D) = C;
    Mat V = Mat::Zero(Dn, add);
    V.bottomRows(add).setIdentity();
    const auto Sn = S.topLeftCorner(Dn, Dn);
    for (int pass = 0; pass < 2; ++pass) {
      const Mat SV = Sn * V;
      V -= Cx * (Cx.transpose() * SV);
    }
    const Mat o = V.transpose() * (Sn * V);
    const Mat Q = V * block_orthonormalizer(o, s.cut);
    const Mat HQ = H.topLeftCorner(Dn, Dn) * Q;
    const Eigen::Index K = E.size(), k = Q.cols();
    Mat B = Mat::Zero(K + k, K + k);
    B.topLeftCorner(K, K) = E.asDiagonal();
    B.topRightCorner(K, k) = Cx.transpose() * HQ;
    B.bottomLeftCorner(k, K) = B.topRightCorner(K, k).transpose();
    const Mat QHQ = Q.transpose() * HQ;
    B.bottomRightCorner(k, k) = 0.5 * (QHQ + QHQ.transpose());
    Eigen::SelfAdjointEigenSolver<Mat> es(B);
    if (es.info() != Eigen::Success)
      throw std::runtime_error("select_functions: eigensolver failed");
    Mat Call(Dn, K + k);
    Call << Cx, Q;
    C = Call * es.eigenvectors();
    E = es.eigenvalues();
    D = Dn;
    record();
  }
  return out;
}

}  // namespace qgem::few
