#pragma once
// The model of a request, the same object for two bodies and for N: either the
// fitted models A/B (parameters per flavour) or a published potential of Semay
// and Silvestre-Brac.
//   {"family": "AL1" | "AL2" | "AP1" | "AP2"}
//   {"family": "A" | "B", "running": "const|gi|frozen|apt",
//    "spin": "none|first|smeared", "interp_rule": 0,
//    "theta": {"c": {"m":, "alpha_s":, "b":, "c":, "sigma":, "mu_s":}, ...}}
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "api/value.hpp"
#include "few/quark_model.hpp"
#include "models/model.hpp"

namespace qgem::api {

struct Meson {
  std::unique_ptr<Model> model;
  Vec theta;
  bool equal_masses = false;
};

class SystemModel {
 public:
  static SystemModel from(const Value& model);

  const std::string& family() const { return family_; }
  double mass(char f) const;
  /// The pair operators of all pairs (colour factor applied by the solver).
  std::vector<few::PairInteraction> pairs(const std::vector<char>& f) const;
  /// The quark-antiquark potential of a colour singlet: central terms and the
  /// coefficient of s_1.s_2.
  few::RadialPair singlet(char f, char fbar) const;
  /// The two-body model of a meson (all partial waves).
  Meson meson(char f, char fbar) const;

 private:
  std::string family_;
  std::optional<few::SemayParams> semay_;
  few::QuarkModel fitted_;
};

}  // namespace qgem::api
