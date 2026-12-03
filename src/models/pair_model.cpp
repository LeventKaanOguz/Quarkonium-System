#include "models/pair_model.hpp"

#include <cmath>
#include <stdexcept>

#include "me/radial.hpp"

namespace qgem {

Mat radial_term_matrix(const few::RadialTerm& t, int L, MatrixCache& cache) {
  using few::RadialKind;
  const Basis& B = cache.basis(L);
  switch (t.kind) {
    case RadialKind::Power:
      return t.coef * r_power(B, B, t.p);
    case RadialKind::Coulomb:
      return t.coef * r_power(B, B, -1.0);
    case RadialKind::ErfOverR:
      return t.coef * erf_over_r(B, B, t.p);
    case RadialKind::Gauss:
      return t.coef * gaussian(B, B, t.p);
    case RadialKind::Exp:
      return t.coef * exp_power(B, B, t.p, 0);
    case RadialKind::Const:
      return t.coef * cache.overlap(L);
    case RadialKind::Yukawa:
      return t.coef * exp_power(B, B, t.p, -1);
    case RadialKind::GaussExp: {
      const double beta = t.p, mu = t.q;
      return t.coef * local(B, B, [beta, mu](double r) {
               return std::exp(-beta * r * r - mu * r);
             });
    }
  }
  throw std::logic_error("radial_term_matrix: unknown kind");
}

std::vector<Channel> PairModel::channels(int Lmax, bool equal_masses) const {
  std::vector<Channel> out;
  for (int L = 0; L <= Lmax; ++L)
    for (int S = 0; S <= 1; ++S) {
      const int P = L % 2 == 0 ? -1 : 1;
      const int C = equal_masses ? ((L + S) % 2 == 0 ? 1 : -1) : 0;
      out.push_back({L + S, P, C, {{L, S}}});
    }
  return out;
}

ChannelMatrices PairModel::build(const Channel& ch, const Vec& /*theta*/,
                                 MatrixCache& cache,
                                 bool /*derivatives*/) const {
  if (ch.comps.size() != 1)
    throw std::invalid_argument("PairModel: uncoupled channels only");
  const int L = ch.comps[0].L, S = ch.comps[0].S;
  ChannelMatrices out;
  out.L = {L};
  out.block_size = {cache.basis(L).size()};
  out.S = cache.overlap(L);
  out.H = cache.p2(L) * (0.5 * (m1_ + m2_) / (m1_ * m2_));
  for (const auto& t : terms_.central) out.H += radial_term_matrix(t, L, cache);
  for (const auto& t : terms_.spin)
    out.H += s1s2(S) * radial_term_matrix(t, L, cache);
  return out;
}

}  // namespace qgem
