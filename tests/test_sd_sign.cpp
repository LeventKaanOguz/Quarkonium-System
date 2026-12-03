// An independent check of the sign of the D-wave term in the S-D mixed leptonic
// width. width_ee_SD (obs/observables.cpp) uses
// A = R_S(0) - 5 R''_D(0) / (2 sqrt2 m^2) for the two components of one
// eigenvector in the Condon-Shortley coupling, where <3D1|S12|3S1> = +sqrt8.
// Both numbers are rebuilt here from scratch:
//  1. the spin-angle function of L = 2, S = 1, J = 1 (Clebsch-Gordan
//     coefficients, spherical harmonics, spin-1 vectors e_s) against the
//     Cartesian structure (r_i r_j - delta_ij/3) e_j;
//  2. <3D1|S12|3S1> by quadrature on the sphere, S12 = 2 [3 (S.r)^2 - S^2];
//  3. the Dirac current ubar gamma^i v(-p) = sigma^i (1 + p^2/4m^2)
//     - p^i sigma.p/2m^2 against explicit four-spinors, and what it does to
//     r^2 (r_i r_j - delta_ij r^2/3) e_j, whose p-space form is -d_i d_j at 0.
#include <gtest/gtest.h>

#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <complex>
#include <numbers>

#include "math/quadrature.hpp"

namespace {
using C = std::complex<double>;
using V3 = Eigen::Vector3cd;
using M3 = Eigen::Matrix3cd;
using M2 = Eigen::Matrix2cd;
constexpr double kPi = std::numbers::pi;
const C kI(0, 1);

// Y_lm of l = 0 and 2, Condon-Shortley phases
C harmonic(int l, int m, double th, double ph) {
  if (l == 0) return 1 / std::sqrt(4 * kPi);
  const double c = std::cos(th), s = std::sin(th);
  if (m == 0) return 0.25 * std::sqrt(5 / kPi) * (3 * c * c - 1);
  const C phase = std::exp(kI * (static_cast<double>(m) * ph));
  if (std::abs(m) == 1)
    return (m > 0 ? -0.5 : 0.5) * std::sqrt(15 / (2 * kPi)) * s * c * phase;
  return 0.25 * std::sqrt(15 / (2 * kPi)) * s * s * phase;
}

V3 spin_vector(int s) {
  V3 e;
  if (s == 0)
    e << 0, 0, 1;
  else
    e << (s > 0 ? -1.0 : 1.0), -kI, 0;
  if (s != 0) e /= std::sqrt(2.0);
  return e;
}

// the spin-angle function of L = 2, S = 1 coupled to J = M = 1
V3 d_wave(double th, double ph) {
  return std::sqrt(3.0 / 5) * harmonic(2, 2, th, ph) * spin_vector(-1) -
         std::sqrt(3.0 / 10) * harmonic(2, 1, th, ph) * spin_vector(0) +
         std::sqrt(1.0 / 10) * harmonic(2, 0, th, ph) * spin_vector(1);
}

Eigen::Vector3d direction(double th, double ph) {
  return {std::sin(th) * std::cos(ph), std::sin(th) * std::sin(ph),
          std::cos(th)};
}

// (S_a)_bc = -i eps_abc
std::array<M3, 3> spin_one() {
  std::array<M3, 3> S;
  for (auto& m : S) m.setZero();
  for (int a = 0; a < 3; ++a) {
    const int b = (a + 1) % 3, c = (a + 2) % 3;
    S[a](b, c) = -kI;
    S[a](c, b) = kI;
  }
  return S;
}

std::array<M2, 3> pauli() {
  std::array<M2, 3> s;
  s[0] << 0, 1, 1, 0;
  s[1] << 0, -kI, kI, 0;
  s[2] << 1, 0, 0, -1;
  return s;
}
}  // namespace

TEST(SDSign, TheCoupledDFunctionIsMinusTheQuadrupoleStructure) {
  const double th = 0.7, ph = 1.1;
  const Eigen::Vector3d r = direction(th, ph);
  const V3 e = spin_vector(1);
  const C re = r(0) * e(0) + r(1) * e(1) + r(2) * e(2);
  const V3 q = r.cast<C>() * re - e / 3.0;
  const V3 d = d_wave(th, ph);
  const double want = -std::sqrt(9.0 / 2) / std::sqrt(4 * kPi);
  for (int i = 0; i < 3; ++i) EXPECT_LT(std::abs(d(i) - want * q(i)), 1e-12);
}

TEST(SDSign, TheTensorMatrixElementIsPlusSqrtEight) {
  const auto S = spin_one();
  const auto& rule = qgem::gauss_legendre01(40);
  constexpr int nph = 80;
  C total = 0;
  for (int i = 0; i < rule.x.size(); ++i) {
    const double th = std::acos(2 * rule.x(i) - 1);
    for (int k = 0; k < nph; ++k) {
      const double ph = 2 * kPi * (k + 0.5) / nph;
      const Eigen::Vector3d r = direction(th, ph);
      const M3 sr = r(0) * S[0] + r(1) * S[1] + r(2) * S[2];
      const M3 s12 = 2.0 * (3.0 * sr * sr - 2.0 * M3::Identity());
      const V3 s_wave = harmonic(0, 0, th, ph) * spin_vector(1);
      total +=
          2 * rule.w(i) * (2 * kPi / nph) * d_wave(th, ph).dot(s12 * s_wave);
    }
  }
  EXPECT_LT(std::abs(total - 2 * std::sqrt(2.0)), 1e-12);
}

TEST(SDSign, TheExpansionOfTheDiracCurrent) {
  const double m = 1.0;
  const Eigen::Vector3d p(0.13, -0.07, 0.11);
  const double energy = std::sqrt(m * m + p.squaredNorm());
  const auto s = pauli();
  const M2 sp = p(0) * s[0] + p(1) * s[1] + p(2) * s[2];
  // u(p) = (chi, sigma.p/(E+m) chi), v(-p) = (-sigma.p/(E+m) eta, eta);
  // ubar gamma^i v = u^dagger alpha^i v
  for (int i = 0; i < 3; ++i) {
    Eigen::Matrix4cd alpha = Eigen::Matrix4cd::Zero();
    alpha.topRightCorner<2, 2>() = s[i];
    alpha.bottomLeftCorner<2, 2>() = s[i];
    for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b) {
        const Eigen::Vector2cd chi = Eigen::Vector2cd::Unit(a),
                               eta = Eigen::Vector2cd::Unit(b);
        Eigen::Vector4cd u, v;
        u << chi, sp * chi / (energy + m);
        v << -(sp * eta) / (energy + m), eta;
        const C exact = u.dot(alpha * v);
        const M2 expanded = s[i] * (1 + p.squaredNorm() / (4 * m * m)) -
                            p(i) * sp / (2 * m * m);
        const C approximate = chi.dot(expanded * eta);
        EXPECT_LT(std::abs(exact - approximate), 3e-4);  // O(p^4/m^4)
      }
  }
}

TEST(SDSign, TheDWaveEntersTheAmplitudeWithAMinusSign) {
  // A_i = (1/2m^2) d_i d_b Psi_b(0) for Psi_b = (R''/2) N_D
  // (r_b r_c - delta_bc r^2/3) e_c with N_D < 0 (Condon-Shortley); m = 1 and
  // R''/2 = 1, the factor 2 of the spin trace cancelling 1/(2 m^2)
  const double n_d = -std::sqrt(9.0 / 2) / std::sqrt(4 * kPi);
  const V3 e = spin_vector(1);
  const auto psi = [&](const Eigen::Vector3d& r) -> V3 {
    const C re = r(0) * e(0) + r(1) * e(1) + r(2) * e(2);
    return n_d * (r.cast<C>() * re - e * r.squaredNorm() / 3.0);
  };
  const double h = 1e-3;
  V3 amplitude = V3::Zero();
  for (int i = 0; i < 3; ++i)
    for (int b = 0; b < 3; ++b) {
      const Eigen::Vector3d x = h * Eigen::Vector3d::Unit(i),
                            y = h * Eigen::Vector3d::Unit(b);
      amplitude(i) +=
          (psi(x + y)(b) - psi(x - y)(b) - psi(-x + y)(b) + psi(-x - y)(b)) /
          (4 * h * h);
    }
  // the S wave with R_S(0) = 1: 2 R_S(0) / sqrt(4 pi) e_i
  const V3 s_amplitude = 2 / std::sqrt(4 * kPi) * e;
  const C ratio = e.dot(amplitude) / e.dot(s_amplitude);
  // with R'' = 2: A_D / A_S = -5 R'' / (2 sqrt2 m^2 R_S)
  EXPECT_NEAR(ratio.real(), -5 * 2 / (2 * std::sqrt(2.0)), 1e-5);
  EXPECT_NEAR(ratio.imag(), 0.0, 1e-5);
}
