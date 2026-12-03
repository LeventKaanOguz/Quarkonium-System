#include "few/jacobi.hpp"

#include <algorithm>
#include <stdexcept>

namespace qgem::few {

Coordinates make_coordinates(const std::vector<double>& m,
                             const std::vector<int>& order, Topology t) {
  const int N = static_cast<int>(m.size());
  if (N < 2) throw std::invalid_argument("make_coordinates: N >= 2");
  if (static_cast<int>(order.size()) != N)
    throw std::invalid_argument("make_coordinates: order has the wrong size");
  {
    std::vector<int> s = order;
    std::sort(s.begin(), s.end());
    for (int i = 0; i < N; ++i)
      if (s[i] != i)
        throw std::invalid_argument(
            "make_coordinates: order is no permutation");
  }
  for (double x : m)
    if (!(x > 0)) throw std::invalid_argument("make_coordinates: mass <= 0");
  if (t == Topology::H && N != 4)
    throw std::invalid_argument("make_coordinates: H-type needs N = 4");
  if ((t == Topology::BM || t == Topology::DD) && N != 5)
    throw std::invalid_argument("make_coordinates: BM and DD need N = 5");

  Coordinates c;
  c.N = N;
  c.m = m;
  c.U = Mat::Zero(N, N);
  c.mu = Vec::Zero(N - 1);
  const double M = [&] {
    double s = 0;
    for (double x : m) s += x;
    return s;
  }();
  if (t == Topology::K) {
    double Mk = 0;
    for (int k = 0; k + 1 < N; ++k) {
      Mk += m[order[k]];
      for (int i = 0; i <= k; ++i) c.U(k, order[i]) = m[order[i]] / Mk;
      c.U(k, order[k + 1]) = -1.0;
      c.mu(k) = Mk * m[order[k + 1]] / (Mk + m[order[k + 1]]);
    }
  } else if (t == Topology::BM || t == Topology::DD) {
    // the coordinates as successive joinings of clusters: the difference of
    // the two centres of mass, with their reduced mass
    struct Cluster {
      Vec x;  // centre of mass in terms of the particle coordinates
      double m;
    };
    std::vector<Cluster> p;
    for (int i : order) p.push_back({Vec::Unit(N, i), m[i]});
    int k = 0;
    const auto join = [&](const Cluster& a, const Cluster& b) {
      c.U.row(k) = (a.x - b.x).transpose();
      c.mu(k++) = a.m * b.m / (a.m + b.m);
      return Cluster{(a.m * a.x + b.m * b.x) / (a.m + b.m), a.m + b.m};
    };
    const Cluster ab = join(p[0], p[1]);
    if (t == Topology::BM) {
      const Cluster abc = join(ab, p[2]);
      const Cluster de = join(p[3], p[4]);
      join(abc, de);
    } else {
      const Cluster de = join(p[2], p[3]);
      join(join(ab, de), p[4]);
    }
  } else {
    const int a = order[0], b = order[1], d = order[2], e = order[3];
    const double mab = m[a] + m[b], mde = m[d] + m[e];
    c.U(0, a) = 1, c.U(0, b) = -1;
    c.U(1, d) = 1, c.U(1, e) = -1;
    c.U(2, a) = m[a] / mab, c.U(2, b) = m[b] / mab;
    c.U(2, d) = -m[d] / mde, c.U(2, e) = -m[e] / mde;
    c.mu(0) = m[a] * m[b] / mab;
    c.mu(1) = m[d] * m[e] / mde;
    c.mu(2) = mab * mde / M;
  }
  for (int i = 0; i < N; ++i) c.U(N - 1, i) = m[i] / M;
  c.Uinv = c.U.inverse();
  return c;
}

Vec pair_vector(const Coordinates& c, int i, int j) {
  const int n = c.n();
  Vec w(n);
  for (int k = 0; k < n; ++k) w(k) = c.Uinv(i, k) - c.Uinv(j, k);
  return w;
}

Vec momentum_vector(const Coordinates& c, int i) {
  const int n = c.n();
  Vec v(n);
  for (int k = 0; k < n; ++k) v(k) = c.U(k, i);
  return v;
}

Mat transform(const Coordinates& from, const Coordinates& to) {
  const int n = from.n();
  return (to.U * from.Uinv).topLeftCorner(n, n);
}

Mat permutation_transform(const Coordinates& c, const std::vector<int>& perm) {
  const int N = c.N;
  if (static_cast<int>(perm.size()) != N)
    throw std::invalid_argument("permutation_transform: wrong size");
  Mat P = Mat::Zero(N, N);
  for (int i = 0; i < N; ++i) P(i, perm[i]) = 1.0;
  const Mat full = c.U * P * c.Uinv;
  // the centre of mass must stay put (equal masses under the permutation)
  for (int k = 0; k < N - 1; ++k)
    if (std::abs(full(k, N - 1)) > 1e-12)
      throw std::invalid_argument(
          "permutation_transform: the permutation moves the centre of mass "
          "(unequal masses)");
  return full.topLeftCorner(N - 1, N - 1);
}

}  // namespace qgem::few
