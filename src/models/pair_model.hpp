#pragma once
// A meson in a published central + spin-spin potential given as radial terms
// (few::RadialPair): H = p^2/2 m_r + V_c(r) + s_1.s_2 V_s(r) in every partial
// wave. The same terms feed the N-body code, so a model is written once.
// There are no fit parameters, spin-orbit or tensor terms: states of one
// (L, S) are degenerate in J.
#include <string>
#include <vector>

#include "few/quark_model.hpp"
#include "models/model.hpp"

namespace qgem {

class PairModel final : public Model {
 public:
  PairModel(std::string name, double m1, double m2, few::RadialPair terms)
      : name_(std::move(name)), m1_(m1), m2_(m2), terms_(std::move(terms)) {}

  std::string name() const override { return name_; }
  std::vector<std::string> param_names() const override { return {}; }
  /// One channel per (L, S): the stretched J = L + S stands for the multiplet.
  std::vector<Channel> channels(int Lmax, bool equal_masses) const override;
  double mass_offset(const Vec&) const override { return m1_ + m2_; }
  Vec mass_offset_gradient(const Vec&) const override { return Vec(0); }
  ChannelMatrices build(const Channel& ch, const Vec& theta, MatrixCache& cache,
                        bool derivatives) const override;

 private:
  std::string name_;
  double m1_, m2_;
  few::RadialPair terms_;
};

/// <R_L| t |R_L> of one radial term (coefficient included).
Mat radial_term_matrix(const few::RadialTerm& t, int L, MatrixCache& cache);

}  // namespace qgem
