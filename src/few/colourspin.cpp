#include "few/colourspin.hpp"

#include <cmath>
#include <stdexcept>

namespace qgem::few {

namespace {

double fact(double x) { return std::tgamma(x + 1); }

int ipow(int b, int e) {
  int r = 1;
  while (e-- > 0) r *= b;
  return r;
}

CMat pauli(int a) {
  CMat s = CMat::Zero(2, 2);
  const cplx I(0, 1);
  if (a == 0) s << 0, 1, 1, 0;
  if (a == 1) s << 0, -I, I, 0;
  if (a == 2) s << 1, 0, 0, -1;
  return s;
}

CMat gell_mann(int a) {
  CMat l = CMat::Zero(3, 3);
  const cplx I(0, 1);
  switch (a) {
    case 0:
      l(0, 1) = l(1, 0) = 1;
      break;
    case 1:
      l(0, 1) = -I, l(1, 0) = I;
      break;
    case 2:
      l(0, 0) = 1, l(1, 1) = -1;
      break;
    case 3:
      l(0, 2) = l(2, 0) = 1;
      break;
    case 4:
      l(0, 2) = -I, l(2, 0) = I;
      break;
    case 5:
      l(1, 2) = l(2, 1) = 1;
      break;
    case 6:
      l(1, 2) = -I, l(2, 1) = I;
      break;
    default:
      l(0, 0) = l(1, 1) = 1 / std::sqrt(3.0);
      l(2, 2) = -2 / std::sqrt(3.0);
  }
  return l;
}

// one-particle operator `o` at position k in an N-fold tensor product of
// dimension d
CMat embed(const CMat& o, int k, int N, int d) {
  CMat r = CMat::Identity(1, 1);
  for (int j = 0; j < N; ++j) {
    const CMat f = (j == k) ? o : CMat::Identity(d, d);
    CMat nr(r.rows() * d, r.cols() * d);
    for (int a = 0; a < r.rows(); ++a)
      for (int b = 0; b < r.cols(); ++b)
        nr.block(a * d, b * d, d, d) = r(a, b) * f;
    r = nr;
  }
  return r;
}

CMat kron(const CMat& a, const CMat& b) {
  CMat r(a.rows() * b.rows(), a.cols() * b.cols());
  for (int i = 0; i < a.rows(); ++i)
    for (int j = 0; j < a.cols(); ++j)
      r.block(i * b.rows(), j * b.cols(), b.rows(), b.cols()) = a(i, j) * b;
  return r;
}

// spin-1/2 basis vector |m>: index 0 = up, 1 = down
CMat half(double m) {
  CMat v = CMat::Zero(2, 1);
  v(m > 0 ? 0 : 1, 0) = 1;
  return v;
}

// |j m> of two coupled sub-systems, given functions returning their |j_i m_i>
template <class F1, class F2>
CMat couple(double j1, F1&& s1, double j2, F2&& s2, double J, double M) {
  CMat out;
  for (double m1 = -j1; m1 <= j1 + 1e-9; m1 += 1) {
    const double m2 = M - m1;
    if (std::abs(m2) > j2 + 1e-9) continue;
    const double cg = clebsch_gordan(j1, m1, j2, m2, J, M);
    if (cg == 0) continue;
    const CMat t = kron(s1(m1), s2(m2));
    out = out.size() ? CMat(out + cg * t) : CMat(cg * t);
  }
  if (!out.size()) throw std::logic_error("couple: empty state");
  return out;
}

CMat pair_state(double s, double m) {
  return couple(0.5, half, 0.5, half, s, m);
}

}  // namespace

double clebsch_gordan(double j1, double m1, double j2, double m2, double J,
                      double M) {
  if (std::abs(m1 + m2 - M) > 1e-9) return 0;
  if (J < std::abs(j1 - j2) - 1e-9 || J > j1 + j2 + 1e-9) return 0;
  if (std::abs(m1) > j1 + 1e-9 || std::abs(m2) > j2 + 1e-9 ||
      std::abs(M) > J + 1e-9)
    return 0;
  const double pre =
      std::sqrt((2 * J + 1) * fact(j1 + j2 - J) * fact(j1 - j2 + J) *
                fact(-j1 + j2 + J) / fact(j1 + j2 + J + 1)) *
      std::sqrt(fact(J + M) * fact(J - M) * fact(j1 - m1) * fact(j1 + m1) *
                fact(j2 - m2) * fact(j2 + m2));
  double s = 0;
  for (int k = 0; k < 100; ++k) {
    const double a1 = j1 + j2 - J - k, a2 = j1 - m1 - k, a3 = j2 + m2 - k,
                 a4 = J - j2 + m1 + k, a5 = J - j1 - m2 + k;
    if (a1 < -1e-9 || a2 < -1e-9 || a3 < -1e-9) break;
    if (a4 < -1e-9 || a5 < -1e-9) continue;
    s += ((k % 2) ? -1.0 : 1.0) /
         (fact(k) * fact(a1) * fact(a2) * fact(a3) * fact(a4) * fact(a5));
  }
  return pre * s;
}

std::vector<LabelledState> spin_states(int N, double S) {
  std::vector<LabelledState> out;
  if (N == 2) {
    if (S == 0 || S == 1)
      out.push_back({pair_state(S, S), S == 0 ? "S=0" : "S=1"});
  } else if (N == 3) {
    for (int s12 : {0, 1}) {
      if (S < std::abs(s12 - 0.5) - 1e-9 || S > s12 + 0.5 + 1e-9) continue;
      out.push_back({couple(
                         s12, [&](double m) { return pair_state(s12, m); }, 0.5,
                         half, S, S),
                     "(s12=" + std::to_string(s12) + ")"});
    }
  } else if (N == 4) {
    for (int s12 : {0, 1})
      for (int s34 : {0, 1}) {
        if (S < std::abs(s12 - s34) - 1e-9 || S > s12 + s34 + 1e-9) continue;
        out.push_back(
            {couple(
                 s12, [&](double m) { return pair_state(s12, m); }, s34,
                 [&](double m) { return pair_state(s34, m); }, S, S),
             "(" + std::to_string(s12) + std::to_string(s34) + ")"});
      }
  } else {
    throw std::invalid_argument("spin_states: N = 2, 3, 4");
  }
  if (out.empty()) throw std::invalid_argument("spin_states: no state with S");
  // order of the notes: N = 4, S = 1: (01), (10), (11)
  return out;
}

std::vector<LabelledState> colour_singlets(const std::vector<bool>& anti) {
  const int N = static_cast<int>(anti.size());
  const int dim = ipow(3, N);
  auto idx = [&](std::initializer_list<int> c) {
    int r = 0;
    for (int x : c) r = 3 * r + x;
    return r;
  };
  std::vector<LabelledState> out;
  if (N == 2 && anti[0] != anti[1]) {
    CMat v = CMat::Zero(dim, 1);
    for (int a = 0; a < 3; ++a) v(idx({a, a}), 0) = 1 / std::sqrt(3.0);
    out.push_back({v, "1"});
  } else if (N == 3 && !anti[0] && !anti[1] && !anti[2]) {
    CMat v = CMat::Zero(dim, 1);
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b)
        for (int c = 0; c < 3; ++c) {
          if (a == b || b == c || a == c) continue;
          // sign of the permutation (a b c) of (0 1 2)
          const int s = ((b - a) * (c - a) * (c - b) > 0) ? 1 : -1;
          v(idx({a, b, c}), 0) = s / std::sqrt(6.0);
        }
    out.push_back({v, "eps"});
  } else if (N == 4 && !anti[0] && !anti[1] && anti[2] && anti[3]) {
    CMat A = CMat::Zero(dim, 1), S = CMat::Zero(dim, 1);
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b)
        for (int c = 0; c < 3; ++c)
          for (int d = 0; d < 3; ++d) {
            const double t = (a == c && b == d ? 1.0 : 0.0),
                         u = (a == d && b == c ? 1.0 : 0.0);
            A(idx({a, b, c, d}), 0) = (t - u) / std::sqrt(12.0);
            S(idx({a, b, c, d}), 0) = (t + u) / std::sqrt(24.0);
          }
    out.push_back({A, "3bar3"});
    out.push_back({S, "6 6bar"});
  } else if (N == 4 && !anti[0] && anti[1] && !anti[2] && anti[3]) {
    CMat one = CMat::Zero(dim, 1), cross = CMat::Zero(dim, 1);
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b)
        for (int c = 0; c < 3; ++c)
          for (int d = 0; d < 3; ++d) {
            one(idx({a, b, c, d}), 0) = (a == b && c == d) ? 1.0 / 3 : 0.0;
            cross(idx({a, b, c, d}), 0) = (a == d && c == b) ? 1.0 / 3 : 0.0;
          }
    // |8 8> = (|1_03 1_21> - 1/3 |1_01 1_23>) / (2 sqrt2 / 3)
    const CMat eight = (cross - one / 3.0) / (2 * std::sqrt(2.0) / 3);
    out.push_back({one, "1 1"});
    out.push_back({eight, "8 8"});
  } else {
    throw std::invalid_argument(
        "colour_singlets: supported orders are q qbar, q q q, q q qbar qbar, "
        "q qbar q qbar");
  }
  return out;
}

CMat sigma_dot(int N, int i, int j) {
  const int d = ipow(2, N);
  CMat r = CMat::Zero(d, d);
  for (int a = 0; a < 3; ++a)
    r += embed(pauli(a), i, N, 2) * embed(pauli(a), j, N, 2);
  return r;
}

CMat lambda_dot(const std::vector<bool>& anti, int i, int j) {
  const int N = static_cast<int>(anti.size()), d = ipow(3, N);
  CMat r = CMat::Zero(d, d);
  for (int a = 0; a < 8; ++a) {
    const CMat li = anti[i] ? CMat(-gell_mann(a).conjugate()) : gell_mann(a);
    const CMat lj = anti[j] ? CMat(-gell_mann(a).conjugate()) : gell_mann(a);
    r += embed(li, i, N, 3) * embed(lj, j, N, 3);
  }
  return r;
}

CMat permutation_matrix(int N, int d, const std::vector<int>& perm) {
  const int D = ipow(d, N);
  CMat P = CMat::Zero(D, D);
  std::vector<int> dig(N), src(N);
  for (int x = 0; x < D; ++x) {
    int t = x;
    for (int k = N - 1; k >= 0; --k) dig[k] = t % d, t /= d;
    // (P psi)(z_0..z_{N-1}) = psi(z_{perm[0]}..z_{perm[N-1]})
    for (int k = 0; k < N; ++k) src[k] = dig[perm[k]];
    int y = 0;
    for (int k = 0; k < N; ++k) y = d * y + src[k];
    P(x, y) = 1;
  }
  return P;
}

int permutation_sign(const std::vector<int>& perm) {
  int s = 1;
  for (std::size_t i = 0; i < perm.size(); ++i)
    for (std::size_t j = i + 1; j < perm.size(); ++j)
      if (perm[i] > perm[j]) s = -s;
  return s;
}

}  // namespace qgem::few
