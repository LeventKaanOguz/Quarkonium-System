#pragma once
// Jacobi coordinates of N particles (multiquark notes, sec. 2).
//   K-type ((o0 o1) o2) o3 ...:  xi_k = X_{first k} - x_{o_k}
//   H-type (o0 o1)(o2 o3), N = 4: xi_1 = x_o0 - x_o1, xi_2 = x_o2 - x_o3,
//                                  xi_3 = X_{o0 o1} - X_{o2 o3}
//   BM     (o0 o1 o2)(o3 o4), N = 5: baryon and meson: o0 - o1, X_01 - o2,
//                                  o3 - o4, X_012 - X_34
//   DD     ((o0 o1)(o2 o3)) o4, N = 5: two pairs and the fifth particle:
//                                  o0 - o1, o2 - o3, X_01 - X_23, X_0123 - o4
// The internal kinetic energy is sum_k pi_k^2 / 2 mu_k in every such set.
#include <vector>

#include "core/types.hpp"

namespace qgem::few {

enum class Topology { K, H, BM, DD };

struct Coordinates {
  int N = 0;
  std::vector<double> m;  ///< masses in particle-index order
  Mat U;     ///< N x N: rows 0..N-2 the Jacobi vectors, row N-1 the centre of
             ///< mass, columns in particle-index order
  Mat Uinv;  ///< x_i = X + sum_k Uinv(i, k) xi_k
  Vec mu;    ///< reduced mass of each Jacobi coordinate
  int n() const { return N - 1; }
};

/// Jacobi coordinates of the particles taken in `order` (a permutation of
/// 0..N-1) with the given topology. Throws on a bad order, a topology of the
/// wrong N, or a non-positive mass.
Coordinates make_coordinates(const std::vector<double>& m,
                             const std::vector<int>& order,
                             Topology t = Topology::K);

/// r_ij = w_ij^T xi in the coordinates `c` (n-vector).
Vec pair_vector(const Coordinates& c, int i, int j);
/// p_i = v_i^T pi in the centre-of-mass frame (n-vector).
Vec momentum_vector(const Coordinates& c, int i);
/// xi_to = T xi_from for two coordinate sets of the same particles (n x n).
Mat transform(const Coordinates& from, const Coordinates& to);
/// The internal map of a permutation of the particles: (P x)_i = x_{perm[i]},
/// xi(P x) = T_P xi(x) (n x n). Only meaningful for permutations of equal
/// masses (the centre of mass must not move).
Mat permutation_transform(const Coordinates& c, const std::vector<int>& perm);

}  // namespace qgem::few
