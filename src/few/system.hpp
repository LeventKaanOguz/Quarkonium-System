#pragma once
// An N-body problem (N = 2..5) in the L = 0 correlated-Gaussian basis of
// Hiyama-type rearrangement channels, with spin-colour states and the
// (anti)symmetriser of identical particles (multiquark notes, secs. 3-6).
#include <string>
#include <vector>

#include "core/types.hpp"
#include "few/jacobi.hpp"

namespace qgem::few {

enum class RadialKind {
  Power,     ///< r^p
  Coulomb,   ///< 1/r
  ErfOverR,  ///< erf(p r)/r
  Gauss,     ///< exp(-p r^2)
  Exp,       ///< exp(-p r)
  Const,     ///< 1
  Yukawa,    ///< exp(-p r)/r
  GaussExp   ///< exp(-p r^2 - q r)
};
struct RadialTerm {
  RadialKind kind;
  double coef = 0;
  double p = 0;
  double q = 0;  ///< second parameter (GaussExp only)
};
/// One pair operator: [colour ? -3/16 lambda_i.lambda_j : 1] x [spin ?
/// s_i.s_j : 1] x sum of radial terms of r_ij.
struct PairInteraction {
  int i = 0, j = 1;
  bool colour = false;
  bool spin = false;
  std::vector<RadialTerm> terms;
};

/// One rearrangement channel: the Jacobi set of `order` (and topology) with a
/// geometric set of ranges in each of its coordinates (n_k ranges from r1_k to
/// rmax_k, GeV^-1 or the problem's length unit).
struct ChannelSpec {
  std::vector<int> order;
  Topology topo = Topology::K;
  std::vector<int> n;
  std::vector<double> r1, rmax;
};

struct FewBodyProblem {
  std::vector<double> m;   ///< masses
  std::vector<bool> anti;  ///< antiquark flags; empty: no colour
  double S = -1;           ///< total spin; < 0: no spin (spatial only)
  /// groups of identical particles (indices); the state is antisymmetric under
  /// their exchange (with spin and colour), or has the character
  /// `spatial_sign`^(parity) under it for a problem without spin
  std::vector<std::vector<int>> identical;
  /// per group of `identical` (default -1 for every group): -1 for identical
  /// fermions (the space-spin-colour state is antisymmetric), +1 for a pair
  /// whose flavour state is antisymmetric, e.g. ubar dbar with isospin 0 (the
  /// space-spin-colour state is then symmetric)
  std::vector<int> group_sign;
  int spatial_sign = +1;
  double offset = 0;  ///< added to every eigenvalue (e.g. the sum of masses)
  std::vector<PairInteraction> pairs;
  std::vector<ChannelSpec> channels;
  /// Fully correlated Gaussians exp(-sum_{i<j} r_ij^2 / b_ij^2) with every b_ij
  /// drawn log-uniformly from [r1, rmax] (reproducible: fixed seed). They have
  /// the angular correlations that the l = 0 channel functions lack (each
  /// channel function ties two of its pair widths together).
  struct RandomSet {
    int n = 0;
    double r1 = 0.1, rmax = 10.0;
    unsigned long seed = 20261202;
  };
  RandomSet random;
  /// > 0: scale every range of a Jacobi coordinate (channel functions) or of a
  /// pair (random functions) by (mass_scale_ref / mu)^{1/2} at the short end
  /// and (mass_scale_ref / mu)^{1/3} at the long end, mu the reduced mass of
  /// the coordinate or pair: heavy pairs get a finer and shorter grid (sizes
  /// scale between mu^-1, Coulomb, and mu^-1/3, linear). 0: no scaling.
  double mass_scale_ref = 0;
  /// extra correlated Gaussians exp(-xi^T A xi / 2) in the reference (K-type,
  /// natural order) coordinates, appended to the channel functions
  std::vector<Mat> extra;
  double eta = 1e-11;  ///< overlap-eigenvalue cut of the orthogonalisation
  /// spatial functions x spin-colour states that are accepted: the matrices are
  /// dense (16 bytes per element of H and S, eigensolver ~ dimension^3)
  int max_dim = 20000;
  bool observables = true;  ///< colour weights and rms radii of each level
  /// > 0: complex scaling r -> r e^{i theta} (radians, < pi/4): H(theta) =
  /// e^{-2 i theta} T + V(r e^{i theta}) is diagonalised as a complex
  /// symmetric matrix and FewBodyResult::csm_E holds every eigenvalue
  /// (multiquark notes, sec. 8). Bound states do not move, the continuum turns
  /// by -2 theta about each threshold, a resonance E_R - i Gamma/2 appears as a
  /// theta-independent eigenvalue. The real eigenvalues are also returned.
  double csm_theta = 0;
};

struct FewBodyLevel {
  double E = 0;  ///< offset + eigenvalue
  /// probability of each colour singlet (in the fixed labelling of the
  /// particles); the weights add up to 1
  std::vector<double> colour_weight;
  std::vector<double> rms;  ///< sqrt<r_ij^2> for pairs in pair order
};

struct FewBodyResult {
  std::vector<FewBodyLevel> levels;  ///< ascending
  int n_spatial = 0, n_sc = 0, dim = 0, n_kept = 0;
  std::vector<std::string> colour_labels, spin_labels;
  std::vector<std::pair<int, int>> rms_pairs;
  std::vector<cplx>
      csm_E;  ///< complex-scaled eigenvalues (+ offset), by real part
};

/// <f>_c of one radial term (coefficient not included), and its continuation
/// <f(r e^{i theta})>_c for complex scaling.
double radial_average(const RadialTerm& t, double c);
cplx radial_average_scaled(const RadialTerm& t, double c, double theta);

/// Build H and S and solve. `n_levels` levels are returned with observables.
FewBodyResult solve(const FewBodyProblem& p, int n_levels = 5);

/// The spatial matrices of the channel functions in the reference coordinates
/// (for tests): A = T_c^T diag(2/r^2) T_c.
std::vector<Mat> channel_functions(const FewBodyProblem& p);

}  // namespace qgem::few
