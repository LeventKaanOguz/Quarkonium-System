// Five bodies in the correlated-Gaussian engine: colour and spin states of
// q q q q qbar, and the solver against exact answers and independent routes.
#include <gtest/gtest.h>

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <vector>

#include "few/colourspin.hpp"
#include "few/jacobi.hpp"
#include "few/quark_model.hpp"
#include "few/standard.hpp"
#include "few/system.hpp"

using namespace qgem;
using namespace qgem::few;

namespace {
const std::vector<bool> kPenta = {false, false, false, false, true};

Mat matrix_in(const std::vector<LabelledState>& B, const CMat& op) {
  Mat r(B.size(), B.size());
  for (std::size_t a = 0; a < B.size(); ++a)
    for (std::size_t b = 0; b < B.size(); ++b) {
      const cplx x = B[a].v.col(0).dot(op * B[b].v.col(0));
      EXPECT_LT(std::abs(x.imag()), 1e-12);
      r(a, b) = x.real();
    }
  return r;
}

QuarkModel charm_model() {
  QuarkModel qm;
  qm.opt = nr_options("A", "const", "first");
  Vec th(7);
  th << 1.5, 1.5, 0.4, 0.18, 0.0, 1.2, 0.1;
  qm.theta['c'] = th;
  return qm;
}
}  // namespace

TEST(FewFive, KineticEnergyIsDiagonalForAnyMassesAndTopology) {
  const std::vector<double> m = {1.7, 4.9, 0.35, 1.2, 0.6};
  for (Topology t : {Topology::K, Topology::BM, Topology::DD})
    for (const std::vector<int>& ord :
         {std::vector<int>{0, 1, 2, 3, 4}, {2, 0, 3, 4, 1}, {4, 3, 0, 2, 1}}) {
      const Coordinates c = make_coordinates(m, ord, t);
      Mat sum = Mat::Zero(4, 4);
      for (int i = 0; i < 5; ++i) {
        const Vec v = momentum_vector(c, i);
        sum += v * v.transpose() / m[i];
      }
      EXPECT_LT((sum - Mat(c.mu.cwiseInverse().asDiagonal())).norm(), 1e-12);
    }
  // the baryon + meson set: r_01 and r_34 are Jacobi vectors themselves
  const Coordinates c = make_coordinates(m, {0, 1, 2, 3, 4}, Topology::BM);
  EXPECT_LT((pair_vector(c, 0, 1) - Vec::Unit(4, 0)).norm(), 1e-14);
  EXPECT_LT((pair_vector(c, 3, 4) - Vec::Unit(4, 2)).norm(), 1e-14);
  const Coordinates d = make_coordinates(m, {0, 1, 2, 3, 4}, Topology::DD);
  EXPECT_LT((pair_vector(d, 0, 1) - Vec::Unit(4, 0)).norm(), 1e-14);
  EXPECT_LT((pair_vector(d, 2, 3) - Vec::Unit(4, 1)).norm(), 1e-14);
}

TEST(FewFive, ColourSingletsOfFourQuarksAndAnAntiquark) {
  const auto B = colour_singlets(kPenta);
  ASSERT_EQ(B.size(), 3u);
  const int dim = static_cast<int>(B[0].v.rows());
  EXPECT_LT(
      (matrix_in(B, CMat::Identity(dim, dim)) - Mat::Identity(3, 3)).norm(),
      1e-13);
  // singlets: sum_{i<j} lambda_i.lambda_j = -8 N / 3
  CMat sum = CMat::Zero(dim, dim);
  for (int i = 0; i < 5; ++i)
    for (int j = i + 1; j < 5; ++j) sum += lambda_dot(kPenta, i, j);
  EXPECT_LT((matrix_in(B, sum) + 40.0 / 3 * Mat::Identity(3, 3)).norm(), 1e-12);
  for (const auto& s : B)
    EXPECT_LT((sum * s.v + 40.0 / 3 * s.v).norm(), 1e-12) << s.label;
  // the pair 01 in 3bar (-8/3) or in 6 (+4/3); the pair 34 in 1 (-16/3) or in
  // 8 (+2/3)
  const Mat l01 = matrix_in(B, lambda_dot(kPenta, 0, 1)),
            l34 = matrix_in(B, lambda_dot(kPenta, 3, 4));
  const Eigen::Vector3d want01(-8.0 / 3, -8.0 / 3, 4.0 / 3),
      want34(-16.0 / 3, 2.0 / 3, 2.0 / 3);
  EXPECT_LT((l01 - Mat(want01.asDiagonal())).norm(), 1e-12);
  EXPECT_LT((l34 - Mat(want34.asDiagonal())).norm(), 1e-12);
  // exchanging quarks keeps the space of singlets
  for (const std::vector<int>& perm :
       {std::vector<int>{3, 1, 2, 0, 4}, {1, 2, 3, 0, 4}}) {
    const CMat P = permutation_matrix(5, 3, perm);
    const Mat M = matrix_in(B, P);
    EXPECT_LT((M * M.transpose() - Mat::Identity(3, 3)).norm(), 1e-12);
  }
}

TEST(FewFive, SpinStatesAreEigenstatesOfTheTotalSpin) {
  const int dim = 32;
  CMat S2 = 5 * 0.75 * CMat::Identity(dim, dim);
  for (int i = 0; i < 5; ++i)
    for (int j = i + 1; j < 5; ++j) S2 += 0.5 * sigma_dot(5, i, j);
  for (auto [S, count] :
       {std::pair{0.5, 5}, std::pair{1.5, 4}, std::pair{2.5, 1}}) {
    const auto B = spin_states(5, S);
    ASSERT_EQ(static_cast<int>(B.size()), count) << S;
    EXPECT_LT(
        (matrix_in(B, CMat::Identity(dim, dim)) - Mat::Identity(count, count))
            .norm(),
        1e-12);
    for (const auto& s : B)
      EXPECT_LT((S2 * s.v - S * (S + 1) * s.v).norm(), 1e-12) << s.label;
  }
}

TEST(FewFive, HarmonicForcesUnequalMassesExact) {
  const std::vector<double> m = {1.3, 2.1, 0.7, 1.6, 0.9};
  const Coordinates ref = make_coordinates(m, {0, 1, 2, 3, 4});
  FewBodyProblem p;
  p.m = m;
  Mat K = Mat::Zero(4, 4);
  int t = 0;
  for (int i = 0; i < 5; ++i)
    for (int j = i + 1; j < 5; ++j) {
      const double k = 0.4 + 0.13 * t++;
      const Vec w = pair_vector(ref, i, j);
      K += k * w * w.transpose();
      p.pairs.push_back(
          {i, j, false, false, {{RadialKind::Power, 0.5 * k, 2}}});
    }
  const Vec sq = ref.mu.cwiseSqrt();
  const Mat Kt =
      sq.cwiseInverse().asDiagonal() * K * sq.cwiseInverse().asDiagonal();
  Eigen::SelfAdjointEigenSolver<Mat> es(Kt);
  const double E0 = 1.5 * es.eigenvalues().cwiseSqrt().sum();
  const Mat Om = es.eigenvectors() * es.eigenvalues().cwiseSqrt().asDiagonal() *
                 es.eigenvectors().transpose();
  const Mat A0 = sq.asDiagonal() * Om * sq.asDiagonal();
  p.extra = {A0};
  const FewBodyResult exact = solve(p, 1);
  EXPECT_NEAR(exact.levels[0].E, E0, 1e-11 * E0);
  const Mat cov = (2 * A0).inverse();
  for (std::size_t q = 0; q < exact.rms_pairs.size(); ++q) {
    const auto [i, j] = exact.rms_pairs[q];
    const Vec w = pair_vector(ref, i, j);
    EXPECT_NEAR(exact.levels[0].rms[q], std::sqrt(3 * w.dot(cov * w)), 1e-11);
  }
  // geometric ranges in two Jacobi sets, without A0: above, and close
  p.extra.clear();
  for (Topology topo : {Topology::BM, Topology::DD})
    p.channels.push_back({{0, 1, 2, 3, 4},
                          topo,
                          {3, 3, 3, 3},
                          {0.6, 0.6, 0.6, 0.6},
                          {2.4, 2.4, 2.4, 2.4}});
  p.observables = false;
  const double E = solve(p, 1).levels[0].E;
  EXPECT_GE(E, E0 - 1e-10);
  EXPECT_LT(E - E0, 2e-2 * E0);
}

TEST(FewFive, SeparatedBaryonAndMesonGiveTheThreshold) {
  // five distinguishable particles; only the pairs of (012) and of (34)
  // interact, with the strengths they have in a baryon (colour factor 1/2) and
  // in a meson (1). In the product basis of the baryon + meson Jacobi set the
  // lowest level is the sum of the two plus the kinetic energy of the relative
  // motion.
  const QuarkModel qm = charm_model();
  const auto pairs = quark_pairs(qm, {'c', 'c', 'c', 'c', 'c'});
  const auto strength = [](PairInteraction pi, double f) {
    pi.colour = false;
    pi.spin = false;
    for (auto& term : pi.terms) term.coef *= f;
    return pi;
  };
  FewBodyProblem m2, m3, p5;
  m2.m = {1.5, 1.5};
  m3.m = {1.5, 1.5, 1.5};
  p5.m = {1.5, 1.5, 1.5, 1.5, 1.5};
  for (const auto& pi : pairs) {
    if (pi.spin) continue;
    if (pi.i == 0 && pi.j == 1) m2.pairs.push_back(strength(pi, 1.0));
    if (pi.j < 3) m3.pairs.push_back(strength(pi, 0.5));
    if (pi.j < 3) p5.pairs.push_back(strength(pi, 0.5));
    if (pi.i == 3 && pi.j == 4) p5.pairs.push_back(strength(pi, 1.0));
  }
  m2.channels = {{{0, 1}, Topology::K, {6}, {0.2}, {8.0}}};
  m3.channels = {{{0, 1, 2}, Topology::K, {5, 5}, {0.3, 0.3}, {7.0, 7.0}}};
  p5.channels = {{{0, 1, 2, 3, 4},
                  Topology::BM,
                  {5, 5, 6, 4},
                  {0.3, 0.3, 0.2, 4.0},
                  {7.0, 7.0, 8.0, 80.0}}};
  m2.observables = m3.observables = p5.observables = false;
  const double sum = solve(m2, 1).levels[0].E + solve(m3, 1).levels[0].E;
  const double E5 = solve(p5, 1).levels[0].E;
  EXPECT_GE(E5, sum - 1e-8);
  EXPECT_LT(E5 - sum, 1e-3);
}

TEST(FewFive, AntisymmetrisedLevelsAreLevelsOfTheUnsymmetrisedProblem) {
  // four charm quarks and an antiquark in a basis closed under the 24
  // permutations of the quarks: the Hamiltonian commutes with them, so every
  // level of the antisymmetrised problem is one of the full problem
  const QuarkModel qm = charm_model();
  FewBodyProblem p;
  p.m = {1.5, 1.5, 1.5, 1.5, 1.5};
  p.anti = kPenta;
  p.S = 0.5;
  p.pairs = quark_pairs(qm, {'c', 'c', 'c', 'c', 'c'});
  const Coordinates ref = make_coordinates(p.m, {0, 1, 2, 3, 4});
  std::mt19937_64 gen(5);
  std::uniform_real_distribution<double> u(std::log(0.8), std::log(5.0));
  {
    Mat A = Mat::Zero(4, 4);
    for (int i = 0; i < 5; ++i)
      for (int j = i + 1; j < 5; ++j) {
        const double b = std::exp(u(gen));
        const Vec w = pair_vector(ref, i, j);
        A += 2 / (b * b) * w * w.transpose();
      }
    std::vector<int> perm = {0, 1, 2, 3};
    do {
      const std::vector<int> five = {perm[0], perm[1], perm[2], perm[3], 4};
      const Mat T = permutation_transform(ref, five);
      p.extra.push_back(T.transpose() * A * T);
    } while (std::next_permutation(perm.begin(), perm.end()));
  }
  const FewBodyResult full = solve(p, 400);  // every level
  p.identical = {{0, 1, 2, 3}};
  const FewBodyResult anti = solve(p, 3);
  ASSERT_EQ(anti.levels.size(), 3u);
  EXPECT_GE(anti.levels[0].E, full.levels[0].E - 1e-9);
  for (const auto& lv : anti.levels) {
    const auto at =
        std::min_element(full.levels.begin(), full.levels.end(),
                         [&](const auto& a, const auto& b) {
                           return std::abs(a.E - lv.E) < std::abs(b.E - lv.E);
                         });
    EXPECT_NEAR(at->E, lv.E, 1e-6);
    ASSERT_EQ(lv.colour_weight.size(), 3u);
    double total = 0;
    for (int k = 0; k < 3; ++k) {
      EXPECT_GE(lv.colour_weight[k], -1e-9);
      total += lv.colour_weight[k];
    }
    EXPECT_NEAR(total, 1.0, 1e-8);
    // the six pairs of quarks are equivalent, and so are the four q qbar pairs
    EXPECT_NEAR(lv.rms[0], lv.rms[1], 1e-8);
    EXPECT_NEAR(lv.rms[3], lv.rms[6], 1e-8);
  }
}

TEST(FewFive, TheStandardPentaquarkAndTheSizeLimit) {
  const QuarkModel qm = charm_model();
  StandardSpec s;
  s.flavour = {'c', 'c', 'c', 'c', 'c'};
  s.m = std::vector<double>(5, 1.5);
  s.S = 1.5;
  s.n = 2;
  s.r1 = 0.5;
  s.rmax = 3.0;
  FewBodyProblem p = standard_problem(s, quark_pairs(qm, s.flavour));
  EXPECT_EQ(p.channels.size(), 7u);
  EXPECT_EQ(p.anti, kPenta);
  ASSERT_EQ(p.identical.size(), 1u);
  EXPECT_EQ(p.identical[0], (std::vector<int>{0, 1, 2, 3}));
  const FewBodyResult r = solve(p, 2);
  EXPECT_EQ(r.n_spatial, 7 * 16);
  EXPECT_EQ(r.n_sc, 12);
  EXPECT_LT(r.levels[0].E, r.levels[1].E);
  double total = 0;
  for (double w : r.levels[0].colour_weight) total += w;
  EXPECT_NEAR(total, 1.0, 1e-8);
  p.max_dim = 100;
  EXPECT_THROW(solve(p, 1), std::invalid_argument);
}
