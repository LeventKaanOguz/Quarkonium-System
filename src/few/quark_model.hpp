#pragma once
// Models A and B for N quarks (multiquark notes, sec. 7): every pair carries
// the meson potential of the model with the colour factor -3/16
// lambda_i.lambda_j (L = 0: central + smeared contact; spin-orbit and tensor
// vanish). The parameters of a pair are those of the meson fits: a c c pair the
// c c-bar fit, a b b pair the b b-bar fit, a c b pair the B_c interpolation
// rule of qgem (power law in the pair's reduced mass; rules 1-3 linear in r,
// ln r, 1/r for the interpolation systematic).
#include <map>
#include <string>
#include <vector>

#include "core/types.hpp"
#include "few/system.hpp"
#include "models/nr_model.hpp"

namespace qgem::few {

struct QuarkModel {
  NRModelOptions opt;
  /// flavour ('c', 'b', ...) -> NRModel theta (m1, m2, alpha_s, b, c, sigma,
  /// mu_s) of the fit of that flavour's quarkonium
  std::map<char, Vec> theta;
  int interp_rule = 0;
};

/// NRModelOptions as qgem builds them (models A/B; running const|gi|frozen|apt;
/// spin none|first|smeared). Throws for options the N-body code lacks.
NRModelOptions nr_options(const std::string& model, const std::string& running,
                          const std::string& spin, double lambda_qcd = 0.30,
                          double gluon_mass = 0.50, int nf = 4);

double quark_mass(const QuarkModel& qm, char f);
/// Parameters of the pair (fi, fj).
Vec pair_theta(const QuarkModel& qm, char fi, char fj);
/// The pair operators of all pairs of the given particles.
std::vector<PairInteraction> quark_pairs(const QuarkModel& qm,
                                         const std::vector<char>& flavour);

/// The potentials of Semay and Silvestre-Brac (Z. Phys. C 61, 271 (1994);
/// B. Silvestre-Brac, Few-Body Syst. 20, 1 (1996)), global fits to light and
/// heavy meson masses (also applied to baryons there): for every pair
///   -3/16 lambda_i.lambda_j [ -kappa f(r)/r + lambda r^p - Lambda
///     + (2 pi kappa'/(3 m_i m_j)) f(r) exp(-r^2/x0^2)/(pi^{3/2} x0^3)
///     sigma_i.sigma_j ],
///   x0 = A (2 m_i m_j/(m_i + m_j))^{-B},  f(r) = 1 - exp(-r/r_c)
/// (f = 1 for r_c = 0). AL: p = 1, AP: p = 2/3; AL2, AP2: r_c != 0.
/// Flavours u, d, s, c, b. Parameters as printed in Table 2.1 of
/// arXiv:0710.1790; AL1 is the v1.4 set. For AP2, arXiv:2602.11744 prints
/// kappa' = 1.8093 and lambda = 0.3972; those give m_pi = 168 MeV, while
/// kappa' = 1.8993 and lambda = 0.3978 (used here) give 138 MeV and the same
/// quality as the other three sets (tests/test_semay.cpp).
struct SemayParams {
  std::string name;
  double kappa, rc, p, lambda, Lambda, kappap, A, B;
  double mq, ms, mc, mb;
};
/// "AL1", "AL2", "AP1" or "AP2"; throws for anything else.
const SemayParams& semay_params(const std::string& name);
double semay_mass(const SemayParams& s, char f);
/// Radial terms of one pair, colour factor not applied: the spin-independent
/// part, and the coefficient of s_i.s_j.
struct RadialPair {
  std::vector<RadialTerm> central, spin;
};
RadialPair semay_radial(const SemayParams& s, char fi, char fj);
std::vector<PairInteraction> semay_pairs(const SemayParams& s,
                                         const std::vector<char>& flavour);

double al1_mass(char f);
std::vector<PairInteraction> al1_pairs(const std::vector<char>& flavour);

}  // namespace qgem::few
