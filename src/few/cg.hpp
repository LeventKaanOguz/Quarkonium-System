#pragma once
// Correlated Gaussians phi_A(xi) = exp(-xi^T A xi / 2), L = 0 (multiquark
// notes, sec. 3). Every pair potential reduces to a one-dimensional Gaussian
// average <f>_c = 4 pi (c/2pi)^{3/2} Int r^2 f(r) e^{-c r^2/2} dr with
// c = 1 / (w^T (A+B)^{-1} w).
#include <Eigen/Dense>

#include "core/types.hpp"

namespace qgem::few {

/// Small fixed-capacity matrices (n <= 4 Jacobi coordinates): no heap use in
/// the inner loops.
using SMat = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, 0, 4, 4>;
using SVec = Eigen::Matrix<double, Eigen::Dynamic, 1, 0, 4, 1>;

/// <A|B> = ((2 pi)^n / det(A+B))^{3/2}.
double overlap(const SMat& A, const SMat& B);
/// <A|A>^{-1/2}: multiplies phi_A into a normalised function.
double norm_factor(const SMat& A);

/// Quantities of one bra-ket pair that every operator needs.
struct PairKernel {
  SMat Cinv;           ///< (A+B)^{-1}
  double ov = 0;       ///< <A|B>
  double kinetic = 0;  ///< <A|T_int|B> / <A|B> = (3/2) tr(A Lambda^-1 B C^-1)
  double c_of(const SVec& w) const { return 1.0 / w.dot(Cinv * w); }
  /// per-component variance s^2 = v^T A C^-1 B v of a particle momentum
  SMat ACB;
  double s2_of(const SVec& v) const { return v.dot(ACB * v); }
};
PairKernel kernel(const SMat& A, const SMat& B, const SVec& inv_mu);

/// One-dimensional Gaussian averages <f>_c (notes eq. 3.6).
double avg_power(double c, double k);         ///< <r^k>, k > -3
double avg_coulomb(double c);                 ///< <1/r> = sqrt(2c/pi)
double avg_erf_over_r(double c, double tau);  ///< <erf(tau r)/r>
double avg_gauss(double c, double beta);      ///< <exp(-beta r^2)>
double avg_exp(double c, double mu);          ///< <exp(-mu r)>
/// Any f by Gauss-Hermite-type quadrature on [0, inf) (for checks and for
/// potentials without a closed form): 4 pi (c/2pi)^{3/2} Int r^2 f e^{-cr^2/2}.
double avg_numeric(double c, double (*f)(double, const void*), const void* ctx,
                   int nq = 200);

/// <g(|p|)> over an isotropic Gaussian momentum with per-component variance s2.
double momentum_average(double s2, double (*g)(double, const void*),
                        const void* ctx, int nq = 200);

}  // namespace qgem::few
