#pragma once
// Spin and colour states of N <= 5 quarks and antiquarks as vectors in
// C^{2^N} and C^{3^N}, built from explicit tensors and Clebsch-Gordan
// coefficients (Condon-Shortley), and the operators sigma_i.sigma_j and
// lambda_i.lambda_j as Kronecker products of Pauli and Gell-Mann matrices
// (multiquark notes, secs. 4-6). Index order: particle 0 is the most
// significant digit.
#include <string>
#include <vector>

#include "core/types.hpp"

namespace qgem::few {

struct LabelledState {
  CMat v;  ///< column vector
  std::string label;
};

/// Clebsch-Gordan <j1 m1 j2 m2 | J M> (Racah formula); half-integers as
/// doubles.
double clebsch_gordan(double j1, double m1, double j2, double m2, double J,
                      double M);

/// Spin states with total spin S and M = S. N = 2: |S>; N = 3: |((s12) 1/2)S>
/// (s12 = 0, 1); N = 4: |((s12)(s34))S>; N = 5: |(((s12) s123)(s45))S>.
std::vector<LabelledState> spin_states(int N, double S);

/// Colour singlets for the particle types (true = antiquark):
///   q qbar                 delta_ab / sqrt3
///   q q q                  eps_abc / sqrt6
///   q q qbar qbar          |3bar_01 3_23>, |6_01 6bar_23>   (notes eq. 4.5)
///   q qbar q qbar          |1_01 1_23>, |8_01 8_23>          (notes sec. 4.4)
///   q q q q qbar           |1_012 1_34>, and |8_012 8_34> with the pair 01 in
///                          3bar (antisymmetric) or in 6 (symmetric)
/// Other orders throw.
std::vector<LabelledState> colour_singlets(const std::vector<bool>& anti);

/// sigma_i . sigma_j on C^{2^N}.
CMat sigma_dot(int N, int i, int j);
/// lambda_i . lambda_j on C^{3^N}; an antiquark carries -lambda^*.
CMat lambda_dot(const std::vector<bool>& anti, int i, int j);

/// The permutation (P psi)(z_0..z_{N-1}) = psi(z_{perm[0]}..), z = one
/// particle's index of dimension d, as a matrix on C^{d^N}.
CMat permutation_matrix(int N, int d, const std::vector<int>& perm);
int permutation_sign(const std::vector<int>& perm);

}  // namespace qgem::few
