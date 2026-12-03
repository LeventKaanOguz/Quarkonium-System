#include "analysis/states.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>

#include "analysis/markdown.hpp"
#include "spin/spin.hpp"

namespace qgem::analysis {

using api::Value;

namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr std::array<const char*, 3> kAll{"ccbar", "bbar", "bc"};

const Value* state_of(const Value* system, const std::string& label) {
  if (system)
    for (const auto& x : system->at("states").items())
      if (x.str("label", "") == label) return &x;
  return nullptr;
}

Value maybe(double x) { return std::isfinite(x) ? Value(x) : Value(); }

/// The convergence flag: of the record (version 2) or of its analysis.
Value converged_of(const Value& system) {
  const Value* flag = system.find("converged");
  if (!flag)
    if (const Value* a = system.find("analysis")) flag = a->find("converged");
  if (!flag || flag->is_null()) return {};
  const bool yes =
      flag->type() == Value::Type::Bool ? flag->boolean() : flag->number() != 0;
  return Value(yes ? "yes" : "no");
}

}  // namespace

Rows state_rows(const Records& main, const Records& apriori, const Tags& tags,
                const Tags& physical) {
  std::array<double, 2> declared{kNaN, kNaN};  // MeV
  try {
    const auto floors = apriori_floors(main, physical);
    declared = {floors[0].value, floors[1].value};
  } catch (const std::runtime_error&) {  // too few models carry the test
  }
  const Records at_declared = merge_systems(apriori);
  Rows rows;
  for (const auto& tag : tags) {
    const Value& run = need_run(main, tag);
    const Value* other = find_run(at_declared, tag);
    for (std::size_t k = 0; k < kAll.size(); ++k) {
      const Value* s = system_of(run, kAll[k]);
      if (!s) continue;
      const bool fitted = k < 2;  // B_c is a prediction from the two fits
      const Value* s2 = other ? system_of(*other, kAll[k]) : nullptr;
      double pm = number_or_nan(*s, "sigma_pm_GeV");
      if (!s->find("sigma_pm_GeV")) pm = number_or_nan(*s, "sigma_th_GeV");
      for (const auto& x : s->at("states").items()) {
        const std::string label = x.str("label", "");
        const double data = 1e3 * number_or_nan(x, "pdg_GeV");
        const double model = 1e3 * number_or_nan(x, "model_GeV");
        const Value* y = state_of(s2, label);
        Value r = Value::object();
        r.set("tag", tag)
            .set("label", label_of(tag))
            .set("system", kAll[k])
            .set("state", label)
            .set("jpc", x.find("jpc") ? x.at("jpc").str()
                                      : jpc(x.str("channel", ""), fitted))
            .set("role", truthy(x, "in_fit") ? "fit" : "prediction")
            .set("data_MeV", maybe(data))
            .set("model_MeV", maybe(model))
            .set("diff_MeV", maybe(model - data))
            .set("sigma_th_MeV", maybe(fitted ? declared[k] : kNaN))
            .set("sigma_PM_MeV", maybe(fitted ? 1e3 * pm : kNaN))
            .set("pull_th",
                 maybe(fitted && y ? number_or_nan(*y, "pull") : kNaN))
            .set("pull_PM", maybe(fitted ? number_or_nan(x, "pull") : kNaN))
            .set("converged", fitted ? converged_of(*s) : Value());
        rows.push_back(std::move(r));
      }
    }
  }
  return rows;
}

std::string states_markdown(const Rows& rows, const std::string& tag) {
  Rows chosen;
  for (const auto& r : rows)
    if (r.str("tag", "") == tag) chosen.push_back(r);
  return "# States of " + label_of(tag) +
         " (qs report)\n\n"
         "Masses in MeV. σ_th: the declared (truncation) error, pooled over "
         "the A and B models of the physical set. σ_PM: the Paule–Mandel error "
         "of this fit. Pulls (PDG − model)/error at each of the two; for a "
         "fitted state the leave-one-out pull. B_c is predicted from the two "
         "fits and has neither. Every state of every model: "
         "data/states.csv.\n\n" +
         md_table(chosen,
                  columns({"system", "state", "jpc", "role", "data_MeV",
                           "model_MeV", "diff_MeV", "sigma_th_MeV", "pull_th",
                           "sigma_PM_MeV", "pull_PM", "converged"},
                          {"system", "state", "J^PC", "role", "data", "model",
                           "model − data", "σ_th", "pull at σ_th", "σ_PM",
                           "pull at σ_PM", "converged"},
                          {"", "", "", "", ".1f", ".1f", "+.1f", ".1f", "+.2f",
                           ".1f", "+.2f", ""}));
}

}  // namespace qgem::analysis
