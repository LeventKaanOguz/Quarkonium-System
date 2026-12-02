// N-body engine (multiquark notes): each test is one rung of the validation
// ladder of sec. 10, against an exactly known answer or an independent route.
#include <gtest/gtest.h>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>

#include "basis/basis.hpp"
#include "few/cg.hpp"
#include "few/colourspin.hpp"
#include "few/jacobi.hpp"
#include "few/quark_model.hpp"
#include "few/system.hpp"
#include "models/model.hpp"
#include "models/nr_model.hpp"
#include "solve/spectrum.hpp"

using namespace qgem;
using namespace qgem::few;

namespace {
Mat real(const CMat& m) {
  EXPECT_LT(m.imag().cwiseAbs().maxCoeff(), 1e-13);
  return m.real();
}
Mat sc_matrix(const std::vector<LabelledState>& B, const CMat& op) {
  Mat r(B.size(), B.size());
  for (std::size_t a = 0; a < B.size(); ++a)
    for (std::size_t b = 0; b < B.size(); ++b)
      r(a, b) = real(B[a].v.adjoint() * op * B[b].v)(0, 0);
  return r;
}
void expect_mat(const Mat& got,
                std::initializer_list<std::initializer_list<double>> want,
                double tol = 1e-12) {
  int i = 0;
  for (const auto& row : want) {
    int j = 0;
    for (double x : row)
      EXPECT_NEAR(got(i, j++), x, tol) << "(" << i << "," << j - 1 << ")";
    ++i;
  }
}
const double s2 = std::sqrt(2.0), s3 = std::sqrt(3.0);
}  // namespace

// ---------------------------------------------------------------- kinematics
TEST(FewJacobi, KineticEnergyIsDiagonalForAnyMassesAndTopology) {
  const std::vector<double> m = {1.7, 4.9, 0.35, 1.2};
  for (Topology t : {Topology::K, Topology::H})
    for (const std::vector<int>& ord :
         {std::vector<int>{0, 1, 2, 3}, {2, 0, 3, 1}, {1, 3, 0, 2}}) {
      const Coordinates c = make_coordinates(m, ord, t);
      Mat sum = Mat::Zero(3, 3);
      for (int i = 0; i < 4; ++i) {
        const Vec v = momentum_vector(c, i);
        sum += v * v.transpose() / m[i];
      }
      EXPECT_LT((sum - Mat(c.mu.cwiseInverse().asDiagonal())).norm(), 1e-12);
    }
}

TEST(FewJacobi, ThreeBodyPairVectorsAsInTheNotes) {
  const std::vector<double> m = {1.5, 2.5, 4.0};
  const Coordinates c = make_coordinates(m, {0, 1, 2});
  const double f2 = m[1] / (m[0] + m[1]), f1 = m[0] / (m[0] + m[1]);
  EXPECT_LT((pair_vector(c, 0, 1) - Vec::Unit(2, 0)).norm(), 1e-14);
  EXPECT_LT((pair_vector(c, 0, 2) - Vec((Vec(2) << f2, 1.0).finished())).norm(),
            1e-14);
  EXPECT_LT(
      (pair_vector(c, 1, 2) - Vec((Vec(2) << -f1, 1.0).finished())).norm(),
      1e-14);
  EXPECT_NEAR(c.mu(0), m[0] * m[1] / (m[0] + m[1]), 1e-14);
  EXPECT_NEAR(c.mu(1), (m[0] + m[1]) * m[2] / 8.0, 1e-14);
}

// ------------------------------------------------- one-dimensional averages
namespace {
double f_pow(double r, const void* p) {
  return std::pow(r, *static_cast<const double*>(p));
}
double f_erf(double r, const void* p) {
  return std::erf(*static_cast<const double*>(p) * r) / r;
}
double f_gau(double r, const void* p) {
  return std::exp(-*static_cast<const double*>(p) * r * r);
}
double f_exp(double r, const void* p) {
  return std::exp(-*static_cast<const double*>(p) * r);
}
}  // namespace

TEST(FewAverages, ClosedFormsAgreeWithQuadrature) {
  // 1024 Gauss-Legendre nodes resolve exp(-beta r^2) peaks 2000 times
  // narrower than the weight (the closed forms are exact, multiquark notes W4)
  constexpr int nq = 1024;
  for (double c : {0.02, 0.7, 5.0, 300.0}) {
    for (double k : {-2.0, -1.0, 0.5, 1.0, 2.0})
      EXPECT_NEAR(avg_power(c, k) / avg_numeric(c, f_pow, &k, nq) - 1, 0, 1e-11)
          << c << " " << k;
    for (double t : {0.3, 1.5, 9.0})
      EXPECT_NEAR(avg_erf_over_r(c, t) / avg_numeric(c, f_erf, &t, nq) - 1, 0,
                  1e-11);
    for (double b : {0.1, 2.0, 40.0})
      EXPECT_NEAR(avg_gauss(c, b) / avg_numeric(c, f_gau, &b, nq) - 1, 0,
                  1e-11);
    for (double mu : {1e-4, 0.1, 0.6, 3.0})
      EXPECT_NEAR(avg_exp(c, mu) / avg_numeric(c, f_exp, &mu, nq) - 1, 0,
                  1e-11);
    EXPECT_NEAR(avg_coulomb(c), avg_erf_over_r(c, 1e9), 1e-9 * avg_coulomb(c));
  }
}

TEST(FewAverages, KernelReducesToTheTwoBodyMatrixElements) {
  // n = 1, A = 2 nu: S, T and <r^k> of the quarkonium closed forms (l = 0)
  const double nu = 0.37, nup = 2.9, mu = 0.81;
  SMat A(1, 1), B(1, 1);
  A(0, 0) = 2 * nu;
  B(0, 0) = 2 * nup;
  SVec im(1);
  im(0) = 1 / mu;
  const PairKernel k = kernel(A, B, im);
  const double S = k.ov * norm_factor(A) * norm_factor(B);
  EXPECT_NEAR(S, std::pow(2 * std::sqrt(nu * nup) / (nu + nup), 1.5), 1e-14);
  EXPECT_NEAR(k.kinetic, 3 * nu * nup / (mu * (nu + nup)), 1e-13);
  SVec w(1);
  w(0) = 1;
  const double c = k.c_of(w);
  EXPECT_NEAR(c / 2, nu + nup, 1e-13);  // e^{-c r^2/2} = e^{-(nu+nu') r^2}
}

// ------------------------------------------------------- colour and spin
TEST(FewColour, BaryonPairsAreHalfTheMeson) {
  const std::vector<bool> anti = {false, false, false};
  const auto B = colour_singlets(anti);
  ASSERT_EQ(B.size(), 1u);
  for (auto [i, j] : {std::pair{0, 1}, {0, 2}, {1, 2}})
    EXPECT_NEAR(sc_matrix(B, lambda_dot(anti, i, j))(0, 0), -8.0 / 3, 1e-13);
  const std::vector<bool> meson = {false, true};
  EXPECT_NEAR(sc_matrix(colour_singlets(meson), lambda_dot(meson, 0, 1))(0, 0),
              -16.0 / 3, 1e-13);
}

TEST(FewColour, TetraquarkMatricesOfTheNotes) {
  const std::vector<bool> anti = {false, false, true, true};
  const auto B = colour_singlets(anti);
  expect_mat(sc_matrix(B, lambda_dot(anti, 0, 1)),
             {{-8.0 / 3, 0}, {0, 4.0 / 3}});
  expect_mat(sc_matrix(B, lambda_dot(anti, 2, 3)),
             {{-8.0 / 3, 0}, {0, 4.0 / 3}});
  for (auto [i, j] : {std::pair{0, 2}, {1, 3}})
    expect_mat(sc_matrix(B, lambda_dot(anti, i, j)),
               {{-4.0 / 3, -2 * s2}, {-2 * s2, -10.0 / 3}});
  for (auto [i, j] : {std::pair{0, 3}, {1, 2}})
    expect_mat(sc_matrix(B, lambda_dot(anti, i, j)),
               {{-4.0 / 3, 2 * s2}, {2 * s2, -10.0 / 3}});
}

TEST(FewColour, HiddenFlavourMatricesAndFierz) {
  const std::vector<bool> anti = {false, true, false, true};
  const auto B = colour_singlets(anti);
  expect_mat(sc_matrix(B, lambda_dot(anti, 0, 1)),
             {{-16.0 / 3, 0}, {0, 2.0 / 3}});
  expect_mat(sc_matrix(B, lambda_dot(anti, 0, 2)),
             {{0, 4 * s2 / 3}, {4 * s2 / 3, -4.0 / 3}});
  expect_mat(sc_matrix(B, lambda_dot(anti, 0, 3)),
             {{0, -4 * s2 / 3}, {-4 * s2 / 3, -14.0 / 3}});
  expect_mat(sc_matrix(B, lambda_dot(anti, 1, 2)),
             {{0, -4 * s2 / 3}, {-4 * s2 / 3, -14.0 / 3}});
}

TEST(FewColour, SumRuleForEverySinglet) {
  for (const std::vector<bool>& anti : {std::vector<bool>{false, true},
                                        {false, false, false},
                                        {false, false, true, true},
                                        {false, true, false, true}}) {
    const auto B = colour_singlets(anti);
    const int N = static_cast<int>(anti.size());
    CMat sum = CMat::Zero(B[0].v.rows(), B[0].v.rows());
    for (int i = 0; i < N; ++i)
      for (int j = i + 1; j < N; ++j) sum += lambda_dot(anti, i, j);
    const Mat m = sc_matrix(B, sum);
    EXPECT_LT((m - (-8.0 / 3 * N) * Mat::Identity(m.rows(), m.cols())).norm(),
              1e-12);
  }
}

TEST(FewSpin, TablesOfTheNotes) {
  const auto b = spin_states(3, 0.5);
  expect_mat(sc_matrix(b, sigma_dot(3, 0, 1)), {{-3, 0}, {0, 1}});
  expect_mat(sc_matrix(b, sigma_dot(3, 0, 2)), {{0, -s3}, {-s3, -2}});
  expect_mat(sc_matrix(b, sigma_dot(3, 1, 2)), {{0, s3}, {s3, -2}});
  const auto t1 = spin_states(4, 1.0);
  ASSERT_EQ(t1.size(), 3u);  // (01), (10), (11)
  expect_mat(sc_matrix(t1, sigma_dot(4, 0, 1)),
             {{-3, 0, 0}, {0, 1, 0}, {0, 0, 1}});
  expect_mat(sc_matrix(t1, sigma_dot(4, 2, 3)),
             {{1, 0, 0}, {0, -3, 0}, {0, 0, 1}});
  expect_mat(sc_matrix(t1, sigma_dot(4, 0, 2)),
             {{0, 1, -s2}, {1, 0, s2}, {-s2, s2, -1}});
  expect_mat(sc_matrix(t1, sigma_dot(4, 1, 3)),
             {{0, 1, s2}, {1, 0, -s2}, {s2, -s2, -1}});
  expect_mat(sc_matrix(t1, sigma_dot(4, 0, 3)),
             {{0, -1, -s2}, {-1, 0, -s2}, {-s2, -s2, -1}});
  expect_mat(sc_matrix(t1, sigma_dot(4, 1, 2)),
             {{0, -1, s2}, {-1, 0, s2}, {s2, s2, -1}});
  const auto t0 = spin_states(4, 0.0);
  expect_mat(sc_matrix(t0, sigma_dot(4, 0, 2)), {{0, -s3}, {-s3, -2}});
  for (int i = 0; i < 4; ++i)
    for (int j = i + 1; j < 4; ++j)
      EXPECT_NEAR(sc_matrix(spin_states(4, 2.0), sigma_dot(4, i, j))(0, 0), 1,
                  1e-13);
}

// ----------------------------------------------------- exact N-body answers
TEST(FewSystem, HarmonicForcesUnequalMassesExact) {
  // V = 1/2 sum k_ij r_ij^2: E0 = (3/2) sum_a omega_a, ground state one
  // Gaussian
  const std::vector<double> m = {1.3, 2.1, 0.7};
  const double k01 = 0.8, k02 = 1.7, k12 = 0.4;
  const Coordinates ref = make_coordinates(m, {0, 1, 2});
  Mat K = k01 * pair_vector(ref, 0, 1) * pair_vector(ref, 0, 1).transpose() +
          k02 * pair_vector(ref, 0, 2) * pair_vector(ref, 0, 2).transpose() +
          k12 * pair_vector(ref, 1, 2) * pair_vector(ref, 1, 2).transpose();
  const Vec sq = ref.mu.cwiseSqrt();
  const Mat Kt =
      sq.cwiseInverse().asDiagonal() * K * sq.cwiseInverse().asDiagonal();
  Eigen::SelfAdjointEigenSolver<Mat> es(Kt);
  const double E0 = 1.5 * es.eigenvalues().cwiseSqrt().sum();
  const Mat Om = es.eigenvectors() * es.eigenvalues().cwiseSqrt().asDiagonal() *
                 es.eigenvectors().transpose();
  const Mat A0 = sq.asDiagonal() * Om * sq.asDiagonal();
  FewBodyProblem p;
  p.m = m;
  p.pairs = {{0, 1, false, false, {{RadialKind::Power, 0.5 * k01, 2}}},
             {0, 2, false, false, {{RadialKind::Power, 0.5 * k02, 2}}},
             {1, 2, false, false, {{RadialKind::Power, 0.5 * k12, 2}}}};
  p.extra = {A0};
  const FewBodyResult r0 = solve(p, 1);
  EXPECT_NEAR(r0.levels[0].E, E0, 1e-12 * E0);
  // |psi|^2 = exp(-xi^T A0 xi): <r_ij^2> = 3 w^T (2 A0)^-1 w
  const Mat cov = (2 * A0).inverse();
  for (std::size_t q = 0; q < r0.rms_pairs.size(); ++q) {
    const auto [i, j] = r0.rms_pairs[q];
    const Vec w = pair_vector(ref, i, j);
    EXPECT_NEAR(r0.levels[0].rms[q], std::sqrt(3 * w.dot(cov * w)), 1e-12);
  }
  // a geometric basis without A0 converges to it from above
  p.extra.clear();
  for (auto ord : {std::vector<int>{0, 1, 2}, {1, 2, 0}, {2, 0, 1}})
    p.channels.push_back({ord, Topology::K, {9, 9}, {0.3, 0.3}, {6.0, 6.0}});
  const double E = solve(p, 1).levels[0].E;
  EXPECT_GE(E, E0 - 1e-12);
  EXPECT_LT(E - E0, 1e-4 * E0);
}

TEST(FewSystem, PositroniumNegativeIon) {
  // e- e- e+ (m = 1, a.u.), electrons in a spin singlet: symmetric in space.
  // Frolov, arXiv:2212.03723: E = -0.262005070232980
  FewBodyProblem p;
  p.m = {1, 1, 1};
  p.identical = {{0, 1}};
  p.spatial_sign = +1;
  p.pairs = {{0, 1, false, false, {{RadialKind::Coulomb, +1}}},
             {0, 2, false, false, {{RadialKind::Coulomb, -1}}},
             {1, 2, false, false, {{RadialKind::Coulomb, -1}}}};
  // l = 0 channel functions alone stall at 1.2e-4 (each ties two pair widths);
  // fully correlated Gaussians remove the plateau (notes, sec. 10)
  for (auto ord : {std::vector<int>{0, 1, 2}, {1, 2, 0}})
    p.channels.push_back(
        {ord, Topology::K, {14, 14}, {0.08, 0.08}, {40.0, 40.0}});
  p.random = {600, 0.05, 60.0, 7};
  p.eta = 1e-13;
  p.observables = false;
  const double E = solve(p, 1).levels[0].E, exact = -0.262005070232980;
  EXPECT_GE(E, exact);  // variational upper bound
  EXPECT_LT(E - exact, 1e-6);
  std::cout << "Ps-: E = " << std::setprecision(10) << E << " (exact " << exact
            << ")\n";
}

TEST(FewSystem, PositroniumMolecule) {
  // e- e- e+ e+, both pairs in spin singlets: symmetric in space under each
  // exchange. Puchalski, Czarnecki, Karshenboim, arXiv:0810.0013:
  // E = -0.516003790415
  FewBodyProblem p;
  p.m = {1, 1, 1, 1};
  p.identical = {{0, 1}, {2, 3}};
  p.spatial_sign = +1;
  for (int i = 0; i < 4; ++i)
    for (int j = i + 1; j < 4; ++j) {
      const double q = ((i < 2) == (j < 2)) ? +1 : -1;
      p.pairs.push_back({i, j, false, false, {{RadialKind::Coulomb, q}}});
    }
  // the two molecular channels (02)(13), (03)(12), the H-type (01)(23) and
  // 600 fully correlated Gaussians (1698 functions): 1.45e-3 above the exact
  // value. Unoptimised Gaussians converge slowly for this large, weakly bound
  // molecule; the test asks for binding below 2 Ps = -0.5, the upper bound,
  // and 2e-3.
  p.channels = {
      {{0, 2, 1, 3}, Topology::H, {7, 7, 9}, {0.2, 0.2, 0.3}, {12, 12, 40}},
      {{0, 3, 1, 2}, Topology::H, {7, 7, 9}, {0.2, 0.2, 0.3}, {12, 12, 40}},
      {{0, 1, 2, 3}, Topology::H, {6, 6, 6}, {0.3, 0.3, 0.3}, {15, 15, 15}}};
  p.random = {600, 0.1, 30.0, 11};
  p.eta = 1e-13;
  p.observables = false;
  const double E = solve(p, 1).levels[0].E, exact = -0.516003790415;
  EXPECT_GE(E, exact);
  EXPECT_LT(E - exact, 2e-3);
  EXPECT_LT(E, -0.5);
  std::cout << "Ps2: E = " << std::setprecision(10) << E << " (exact " << exact
            << ")\n";
}

TEST(FewSystem, SeparatedClustersGiveTheThreshold) {
  // four distinguishable particles, only the pairs (0,2) and (1,3) interact,
  // each with the meson potential (colour factor 1): the lowest S = 0 level is
  // two 1S0 mesons at rest. (With colour, keeping only these two pairs leaves
  // the |8 8> component with -b r / 8: unbounded below. In the full
  // Hamiltonian the other pairs prevent that.)
  QuarkModel qm;
  qm.opt = nr_options("A", "const", "first");
  Vec th(7);
  th << 1.5, 1.5, 0.4, 0.18, 0.0, 1.2, 0.1;
  qm.theta['c'] = th;
  // the meson: N = 2
  FewBodyProblem m2;
  m2.m = {1.5, 1.5};
  m2.anti = {false, true};
  m2.S = 0;
  m2.pairs = quark_pairs(qm, {'c', 'c'});
  m2.channels = {{{0, 1}, Topology::K, {30}, {0.02}, {25.0}}};
  const double Em = solve(m2, 1).levels[0].E;
  FewBodyProblem p4;
  p4.m = {1.5, 1.5, 1.5, 1.5};
  p4.S = 0;
  for (auto pi : quark_pairs(qm, {'c', 'c', 'c', 'c'}))
    if ((pi.i == 0 && pi.j == 2) || (pi.i == 1 && pi.j == 3)) {
      pi.colour = false;
      p4.pairs.push_back(pi);
    }
  p4.channels = {{{0, 2, 1, 3},
                  Topology::H,
                  {12, 12, 5},
                  {0.03, 0.03, 3.0},
                  {12, 12, 60}}};
  p4.observables = false;
  const double E4 = solve(p4, 1).levels[0].E;
  EXPECT_GE(E4, 2 * Em - 1e-9);
  EXPECT_LT(E4 - 2 * Em,
            2e-3);  // relative kinetic energy of the widest Gaussian
}

TEST(FewSystem, TwoBodyLimitReproducesTheMesonSolver) {
  // the N-body code with N = 2 against NRModel (constant and GI couplings)
  for (const std::string running : {"const", "gi"}) {
    QuarkModel qm;
    qm.opt = nr_options("A", running, "first");
    Vec th(7);
    th << 1.55, 1.55, 0.42, 0.17, 0.0, 1.3, 0.1;
    qm.theta['c'] = th;
    const NRModel nr(qm.opt);
    MatrixCache cache(
        BasisSpec{.n = 30, .r1 = 0.02, .rmax = 25.0, .eta = 1e-12});
    for (int S : {0, 1}) {
      const auto chans = nr.channels(0, true);
      const Channel* ch = nullptr;
      for (const auto& c : chans)
        if (c.label() == (S == 0 ? "1S0" : "3S1")) ch = &c;
      ASSERT_NE(ch, nullptr);
      const SolvedChannel sc = solve_channel(nr, *ch, th, cache);
      FewBodyProblem p;
      p.m = {1.55, 1.55};
      p.anti = {false, true};
      p.S = S;
      p.offset = 3.1;
      p.pairs = quark_pairs(qm, {'c', 'c'});
      p.channels = {{{0, 1}, Topology::K, {30}, {0.02}, {25.0}}};
      p.eta = 1e-12;
      const auto r = solve(p, 2);
      for (int l = 0; l < 2; ++l)
        EXPECT_NEAR(r.levels[l].E, sc.level(l).M, 1e-8)
            << running << " S=" << S << " n=" << l;
    }
  }
}

TEST(FewSystem, PauliRemovesTheSymmetricSpatialStateFromSpinHalfccc) {
  // a totally symmetric spatial Gaussian (A invariant under the permutations)
  // with S = 1/2 and the colour singlet is annihilated; with S = 3/2 it is not
  const std::vector<double> m = {1.5, 1.5, 1.5};
  const Coordinates ref = make_coordinates(m, {0, 1, 2});
  Mat A = Mat::Zero(2, 2);
  for (auto [i, j] : {std::pair{0, 1}, {0, 2}, {1, 2}})
    A += 0.9 * pair_vector(ref, i, j) * pair_vector(ref, i, j).transpose();
  QuarkModel qm;
  qm.opt = nr_options("A", "const", "first");
  Vec th(7);
  th << 1.5, 1.5, 0.4, 0.18, 0.0, 1.2, 0.1;
  qm.theta['c'] = th;
  for (double S : {0.5, 1.5}) {
    FewBodyProblem p;
    p.m = m;
    p.anti = {false, false, false};
    p.S = S;
    p.identical = {{0, 1, 2}};
    p.pairs = quark_pairs(qm, {'c', 'c', 'c'});
    p.extra = {A};
    p.observables = false;
    if (S == 0.5) {
      EXPECT_THROW(solve(p, 1), std::runtime_error);  // no direction survives
    } else {
      EXPECT_NO_THROW(solve(p, 1));
    }
  }
}

TEST(FewSystem, TetraquarkColourWeightsSumToOne) {
  QuarkModel qm;
  qm.opt = nr_options("A", "const", "first");
  Vec th(7);
  th << 1.5, 1.5, 0.4, 0.18, 0.0, 1.2, 0.1;
  qm.theta['c'] = th;
  FewBodyProblem p;
  p.m = {1.5, 1.5, 1.5, 1.5};
  p.anti = {false, false, true, true};
  p.S = 0;
  p.identical = {{0, 1}, {2, 3}};
  p.pairs = quark_pairs(qm, {'c', 'c', 'c', 'c'});
  p.channels = {
      {{0, 1, 2, 3}, Topology::H, {4, 4, 4}, {0.1, 0.1, 0.1}, {6, 6, 6}},
      {{0, 2, 1, 3}, Topology::H, {4, 4, 4}, {0.1, 0.1, 0.3}, {6, 6, 12}}};
  const FewBodyResult r = solve(p, 3);
  for (const auto& lv : r.levels) {
    ASSERT_EQ(lv.colour_weight.size(), 2u);
    EXPECT_NEAR(lv.colour_weight[0] + lv.colour_weight[1], 1.0, 1e-9);
    EXPECT_GE(lv.colour_weight[0], -1e-12);
    EXPECT_GE(lv.colour_weight[1], -1e-12);
  }
}

TEST(FewAL1, MesonsOfThePublishedModel) {
  // AL1 (Semay, Silvestre-Brac): meson masses as listed in arXiv:1910.13394,
  // Table I (MeV, rounded): an independent check of the pair potential with
  // a different model and of the N = 2 engine with light quarks
  struct M {
    char q, qb;
    int S;
    double mev;
  };
  for (const M& m :
       {M{'c', 'c', 0, 3005}, M{'c', 'c', 1, 3101}, M{'c', 'u', 0, 1862},
        M{'c', 'u', 1, 2016}, M{'b', 'u', 0, 5293}, M{'b', 'u', 1, 5350}}) {
    FewBodyProblem p;
    p.m = {al1_mass(m.q), al1_mass(m.qb)};
    p.anti = {false, true};
    p.S = m.S;
    p.offset = p.m[0] + p.m[1];
    p.pairs = al1_pairs({m.q, m.qb});
    p.channels = {{{0, 1}, Topology::K, {40}, {0.01}, {30.0}}};
    p.eta = 1e-12;
    p.observables = false;
    EXPECT_NEAR(1e3 * solve(p, 1).levels[0].E, m.mev, 1.0)
        << m.q << m.qb << " S=" << m.S;
  }
}

TEST(FewComplexScaling, FreeMotionTurnsByExactlyMinusTwoTheta) {
  // no potential: H(theta) = e^{-2 i theta} T, every eigenvalue turns by -2
  // theta and keeps its modulus
  FewBodyProblem p;
  p.m = {1.3, 0.7};
  p.pairs = {{0, 1, false, false, {}}};
  p.channels = {{{0, 1}, Topology::K, {20}, {0.1}, {20.0}}};
  p.observables = false;
  p.csm_theta = 0.27;
  const FewBodyResult r = solve(p, 20);
  ASSERT_EQ(r.csm_E.size(), r.levels.size());
  for (std::size_t l = 0; l < r.levels.size(); ++l) {
    EXPECT_NEAR(std::arg(r.csm_E[l]), -0.54, 1e-10);
    EXPECT_NEAR(std::abs(r.csm_E[l]), r.levels[l].E, 1e-10 * r.levels[l].E);
  }
}

TEST(FewComplexScaling, ThreeBodyOscillatorIsThetaIndependent) {
  // harmonic forces (power law k = 2, Coulomb-free): the exact ground state
  // of the test above, now with complex scaling
  const std::vector<double> m = {1.3, 2.1, 0.7};
  const double k01 = 0.8, k02 = 1.7, k12 = 0.4;
  const Coordinates ref = make_coordinates(m, {0, 1, 2});
  Mat K = k01 * pair_vector(ref, 0, 1) * pair_vector(ref, 0, 1).transpose() +
          k02 * pair_vector(ref, 0, 2) * pair_vector(ref, 0, 2).transpose() +
          k12 * pair_vector(ref, 1, 2) * pair_vector(ref, 1, 2).transpose();
  const Vec sq = ref.mu.cwiseSqrt();
  Eigen::SelfAdjointEigenSolver<Mat> es(sq.cwiseInverse().asDiagonal() * K *
                                        sq.cwiseInverse().asDiagonal());
  const double E0 = 1.5 * es.eigenvalues().cwiseSqrt().sum();
  FewBodyProblem p;
  p.m = m;
  p.pairs = {{0, 1, false, false, {{RadialKind::Power, 0.5 * k01, 2}}},
             {0, 2, false, false, {{RadialKind::Power, 0.5 * k02, 2}}},
             {1, 2, false, false, {{RadialKind::Power, 0.5 * k12, 2}}}};
  // the rotated ground state is a Gaussian of complex width, which real
  // Gaussians approach more slowly than the real one: 9 per coordinate give
  // 2.9e-4, 12 give 3.7e-6 (relative)
  for (auto ord : {std::vector<int>{0, 1, 2}, {1, 2, 0}, {2, 0, 1}})
    p.channels.push_back({ord, Topology::K, {12, 12}, {0.3, 0.3}, {6.0, 6.0}});
  p.observables = false;
  p.csm_theta = 0.2;
  const cplx E = solve(p, 1).csm_E[0];
  EXPECT_NEAR(E.real(), E0, 1e-5 * E0);
  EXPECT_NEAR(E.imag(), 0.0, 1e-5 * E0);
}

TEST(FewComplexScaling, BoundStatesDoNotMove) {
  // confined mesons: every level is bound, so the complex-scaled eigenvalues
  // equal the real ones (to the basis error, which grows with the level and
  // with theta). Model A with the GI coupling (erf/r, Gaussian contact) and
  // Model B (screened: the e^{-mu r} term by complex quadrature).
  for (const std::string model : {"A", "B"}) {
    QuarkModel qm;
    qm.opt = nr_options(model, "gi", "first");
    Vec th(7);
    th << 1.55, 1.55, 0.42, 0.17, 0.0, 1.3, 0.25;
    qm.theta['c'] = th;
    FewBodyProblem p;
    p.m = {1.55, 1.55};
    p.anti = {false, true};
    p.S = 1;
    p.offset = 3.1;
    p.pairs = quark_pairs(qm, {'c', 'c'});
    p.channels = {{{0, 1}, Topology::K, {40}, {0.02}, {25.0}}};
    p.eta = 1e-12;
    p.observables = false;
    for (double theta : {0.1, 0.3}) {
      p.csm_theta = theta;
      const FewBodyResult r = solve(p, 2);
      for (int l = 0; l < 2; ++l) {
        EXPECT_NEAR(r.csm_E[l].real(), r.levels[l].E, 2e-6)
            << model << theta << " " << l;
        EXPECT_NEAR(r.csm_E[l].imag(), 0.0, 2e-6) << model << theta << " " << l;
      }
    }
  }
}
