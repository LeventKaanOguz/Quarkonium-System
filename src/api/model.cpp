#include "api/model.hpp"

#include <stdexcept>

#include "models/nr_model.hpp"
#include "models/pair_model.hpp"

namespace qgem::api {

namespace {
void only_keys(const Value& v, std::initializer_list<const char*> keys,
               const char* where) {
  for (const auto& [k, x] : v.members()) {
    bool ok = false;
    for (const char* a : keys) ok = ok || k == a;
    if (!ok)
      throw std::invalid_argument(std::string(where) + ": unknown key \"" + k +
                                  "\"");
  }
}
}  // namespace

SystemModel SystemModel::from(const Value& v) {
  SystemModel m;
  m.family_ = v.at("family").str();
  if (m.family_ != "A" && m.family_ != "B") {
    only_keys(v, {"family"}, "model");
    m.semay_ = few::semay_params(m.family_);
    return m;
  }
  only_keys(v,
            {"family", "running", "spin", "interp_rule", "theta", "lambda_qcd",
             "gluon_mass", "nf"},
            "model");
  m.fitted_.opt =
      few::nr_options(m.family_, v.str("running", "const"),
                      v.str("spin", "first"), v.number("lambda_qcd", 0.30),
                      v.number("gluon_mass", 0.50), v.integer("nf", 4));
  m.fitted_.interp_rule = v.integer("interp_rule", 0);
  for (const auto& [flavour, t] : v.at("theta").members()) {
    if (flavour.size() != 1)
      throw std::invalid_argument("model.theta: keys are single flavours");
    only_keys(t, {"m", "alpha_s", "b", "c", "sigma", "mu_s"}, "model.theta");
    Vec th(kNRParams);
    th(kM1) = th(kM2) = t.at("m").number();
    th(kAlphaS) = t.at("alpha_s").number();
    th(kB) = t.at("b").number();
    th(kC) = t.number("c", 0.0);
    th(kSigma) = t.at("sigma").number();
    th(kMuS) = t.number("mu_s", 0.1);
    if (!(th(kM1) > 0) || !(th(kSigma) > 0) || !(th(kMuS) > 0))
      throw std::invalid_argument("model.theta: m, sigma and mu_s positive");
    m.fitted_.theta[flavour[0]] = th;
  }
  return m;
}

double SystemModel::mass(char f) const {
  return semay_ ? few::semay_mass(*semay_, f) : few::quark_mass(fitted_, f);
}

std::vector<few::PairInteraction> SystemModel::pairs(
    const std::vector<char>& f) const {
  if (semay_) return few::semay_pairs(*semay_, f);
  for (char x : f) few::quark_mass(fitted_, x);  // throws without a fit
  return few::quark_pairs(fitted_, f);
}

few::RadialPair SystemModel::singlet(char f, char fbar) const {
  few::RadialPair out;
  for (const auto& p : pairs({f, fbar})) {
    auto& to = p.spin ? out.spin : out.central;
    to.insert(to.end(), p.terms.begin(), p.terms.end());
  }
  return out;
}

Meson SystemModel::meson(char f, char fbar) const {
  Meson out;
  out.equal_masses = f == fbar;
  if (semay_) {
    out.model = std::make_unique<PairModel>(semay_->name, mass(f), mass(fbar),
                                            singlet(f, fbar));
    out.theta = Vec(0);
    return out;
  }
  mass(f), mass(fbar);  // throws without a fit
  out.model = std::make_unique<NRModel>(fitted_.opt);
  out.theta = few::pair_theta(fitted_, f, fbar);
  if (!out.equal_masses) {
    // pair_theta orders the masses light, heavy
    out.theta(kM1) = std::min(mass(f), mass(fbar));
    out.theta(kM2) = std::max(mass(f), mass(fbar));
  }
  return out;
}

}  // namespace qgem::api
