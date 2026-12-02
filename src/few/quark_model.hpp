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

/// The AL1 potential of Semay and Silvestre-Brac (Z. Phys. C 61, 271 (1994)),
/// a global fit of light and heavy mesons and baryons: for every pair
///   -3/16 lambda_i.lambda_j [ -kappa/r + lambda r - Lambda
///     + (2 pi kappa'/(3 m_i m_j)) exp(-r^2/x0^2)/(pi^{3/2} x0^3)
///     sigma_i.sigma_j ],
///   x0 = A (2 m_i m_j/(m_i + m_j))^{-B};
/// kappa = 0.5069, kappa' = 1.8609, lambda = 0.1653 GeV^2, Lambda = 0.8321 GeV,
/// A = 1.6553 GeV^{B-1}, B = 0.2204; m_{u,d} = 0.315, m_s = 0.577,
/// m_c = 1.836, m_b = 5.227 GeV. Flavours u, d, s, c, b.
double al1_mass(char f);
std::vector<PairInteraction> al1_pairs(const std::vector<char>& flavour);

}  // namespace qgem::few
