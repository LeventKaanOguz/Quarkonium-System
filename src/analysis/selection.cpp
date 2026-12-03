#include "analysis/selection.hpp"

#include <Eigen/LU>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <tuple>

#include "analysis/statistics.hpp"
#include "core/types.hpp"
#include "stats/stats.hpp"

namespace qgem::analysis {

using api::Value;

namespace {

constexpr double kAlpha = 0.05;
constexpr std::array<double, 2> kSqrtSigma{0.40, 0.48};  // GeV
constexpr double kV2Max = 0.5;
constexpr double kConditionMax = 1e10;
constexpr int kBasis = 37;
constexpr double kInf = std::numeric_limits<double>::infinity();

const std::array<std::array<const char*, 4>, 2> kPWave{{
    {"chi_c0(1P)", "chi_c1(1P)", "chi_c2(1P)", "h_c(1P)"},
    {"chi_b0(1P)", "chi_b1(1P)", "chi_b2(1P)", "h_b(1P)"},
}};

template <class... A>
std::string text(const char* fmt, A... a) {
  char buf[256];
  std::snprintf(buf, sizeof buf, fmt, a...);
  return buf;
}

struct Failures {
  std::vector<std::pair<std::string, double>> list;  // text, severity
  void add(const std::string& what, double z) {
    for (auto& f : list)
      if (f.first == what) {
        f.second = z;
        return;
      }
    list.emplace_back(what, z);
  }
  const double* find(const std::string& what) const {
    for (const auto& f : list)
      if (f.first == what) return &f.second;
    return nullptr;
  }
  double worst() const {
    double s = 0;
    for (std::size_t i = 0; i < list.size(); ++i)
      s = i == 0 ? list[i].second : std::max(s, list[i].second);
    return s;
  }
  Value texts() const {
    Value::Array a;
    for (const auto& f : list) a.emplace_back(f.first);
    return Value(std::move(a));
  }
  Value severities() const {
    Value o = Value::object();
    for (const auto& f : list) o.set(f.first, f.second);
    return o;
  }
};

struct Row {
  std::string tag;
  Value cells;
  Failures fails;
  double aic = 0;
  Grade grade() const {
    return {fails.worst(), static_cast<int>(fails.list.size()), aic};
  }
};

const Value& need(const Value& record, const char* system,
                  const std::string& tag) {
  const Value* s = system_of(record, system);
  if (!s) throw std::runtime_error(tag + ": no system " + system);
  return *s;
}

std::size_t state_index(const Value& s, const std::string& label) {
  const auto& states = s.at("states").items();
  for (std::size_t i = 0; i < states.size(); ++i)
    if (states[i].str("label", "") == label) return i;
  throw std::runtime_error("no state " + label);
}

// (model - PDG) of the 1P centre of gravity minus h (MeV) and its 2-sigma
// tolerance: declared mass error and parametric covariance
std::pair<double, double> cog_h(const Value& s, int system, double floor_mev) {
  const double a[4] = {1.0 / 9, 3.0 / 9, 5.0 / 9, -1.0};
  std::size_t idx[4];
  double model = 0, pdg = 0, aa = 0, var = 0;
  for (int i = 0; i < 4; ++i) {
    idx[i] = state_index(s, kPWave[system][i]);
    const Value& x = s.at("states").items()[idx[i]];
    model += a[i] * number_or_nan(x, "model_GeV");
    pdg += a[i] * number_or_nan(x, "pdg_GeV");
    aa += a[i] * a[i];
  }
  const auto& cov = s.at("pred_cov_GeV2").items();
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j) {
      const Value& c = cov.at(idx[i]).items().at(idx[j]);
      var +=
          a[i] * a[j] *
          (c.is_null() ? std::numeric_limits<double>::quiet_NaN() : c.number());
    }
  var += std::pow(1e-3 * floor_mev, 2) * aa;
  return {1e3 * (model - pdg), 2e3 * std::sqrt(var)};
}

// the one-loop-factor class of a width (the scale-band correlation)
std::string width_class(const Value& w) {
  if (w.str("process", "") != "gamma gamma") return "ee";
  const std::string lab = w.str("label", "");
  if (lab.rfind("chi_", 0) != 0) return "gg_S";
  if (lab.find("0(") != std::string::npos) return "gg_P0";
  if (lab.find("2(") != std::string::npos) return "gg_P2";
  return "gg_S";
}

const Value* benchmark(const Value& s) {
  const Value* db = s.at("analysis").find("decay_benchmark");
  return db && db->type() == Value::Type::Object && !db->members().empty()
             ? db
             : nullptr;
}

Row grade_model(const SelectionInput& in, const std::string& tag,
                DecayTest decays) {
  const Value& r = in.main.at(tag);
  const auto graded = in.graded.find(tag);
  Row row;
  row.tag = tag;
  row.cells = Value::object();
  Value& c = row.cells;
  c.set("tag", tag);
  c.set("label", label_of(tag));
  c.set("fails", Value::array());
  c.set("sev", Value::object());

  // ---- gate 1: four goodness-of-fit tests, Holm within the model
  std::vector<std::pair<std::string, double>> pv;
  double chi2 = 0;
  int n_par = 0;
  for (const char* name : kSystems) {
    const std::string sys = name;
    const Value* s2 =
        graded == in.graded.end() ? nullptr : system_of(graded->second, sys);
    if (s2 && !s2->find("chi2")) s2 = nullptr;
    if (s2) {
      const double x = number_or_nan(*s2, "chi2");
      const int nu = s2->at("nu").integer();
      pv.emplace_back("mass_" + sys, chi2_sf(x, nu));
      chi2 += x;
      c.set("mass_" + sys + "_chi2nu", x / nu);
    }
    // the decays from the same fit as the masses (declared error)
    if (const Value* db = s2 ? benchmark(*s2) : nullptr) {
      c.set("p_lin_decay_" + sys, number_or_nan(*db, "p"));
      const auto lg = decay_log_chi2(*s2);
      if (lg) {
        c.set("p_log_decay_" + sys, chi2_sf(lg->chi2, lg->n));
        c.set("decay_" + sys + "_worst", lg->worst);
        c.set("decay_" + sys + "_worst_z", lg->worst_z);
      }
      double x = 0;
      int n = 0;
      if (decays == DecayTest::Linear) {
        x = number_or_nan(*db, "chi2");
        n = db->at("n").integer();
      } else if (lg) {
        x = lg->chi2;
        n = lg->n;
      }
      if (n > 0) {
        pv.emplace_back("decay_" + sys, chi2_sf(x, n));
        c.set("decay_" + sys + "_chi2n", x / n);
        chi2 += x;
      }
    }
    n_par += need(r, name, tag).at("n_free").integer();
  }
  for (const auto& [k, p] : pv) c.set("p_" + k, p);
  if (pv.size() < 4) row.fails.add("tests missing", kInf);
  if (!pv.empty()) {
    Vec p(pv.size());
    for (std::size_t i = 0; i < pv.size(); ++i) p(i) = pv[i].second;
    const Vec adj = holm(p);
    for (std::size_t i = 0; i < pv.size(); ++i)
      if (adj(i) < kAlpha)
        row.fails.add(text("%s (Holm p = %.2g)", pv[i].first.c_str(), adj(i)),
                      exceedance_z(adj(i)));
  }
  row.aic = chi2 + 2.0 * n_par;
  c.set("aic", row.aic);

  // ---- gate 2: physics
  for (int k = 0; k < 2; ++k) {
    const std::string sys = kSystems[k];
    const Value& s = need(r, kSystems[k], tag);
    const Value& an = s.at("analysis");
    double cond = number_or_nan(an, "condition");
    if (!std::isfinite(cond) || cond == 0) cond = kInf;
    if (cond >= kConditionMax)
      row.fails.add(text("%s degenerate (%.1e)", sys.c_str(), cond), kInf);
    const auto nest = in.nested.find(tag);
    if (nest != in.nested.end()) {
      const Value& s_n = need(nest->second, kSystems[k], tag);
      if (truthy(s_n.at("analysis"), "nested")) {
        const Value& nj = s_n.at("analysis").at("nested");
        if (!truthy(nj, "chosen") || nj.at("chosen").number() > kBasis)
          row.fails.add(
              text("%s basis not converged at n = %d", sys.c_str(), kBasis),
              kInf);
      }
    }
    std::string bad;
    double v2 = -kInf;
    for (const auto& x : s.at("states").items()) {
      if (truthy(x, "wavefunction") &&
          x.at("wavefunction").at("nodes").number() != x.at("n").number())
        bad += (bad.empty() ? "" : ", ") + x.str("label", "");
      if (truthy(x, "in_fit")) v2 = std::max(v2, number_or_nan(x, "v2"));
    }
    if (!bad.empty()) row.fails.add(sys + " nodes: " + bad, kInf);
    c.set("v2max_" + sys, v2);
    if (v2 >= kV2Max)
      row.fails.add(text("%s <v^2> = %.2f", sys.c_str(), v2), 2 * v2 / kV2Max);
    const auto& names = an.at("names").items();
    for (std::size_t i = 0; i < names.size(); ++i) {
      if (names[i].str() != "b") continue;
      const double sb = std::sqrt(an.at("value").items().at(i).number());
      const double esb = an.at("sigma").items().at(i).number() / (2 * sb);
      c.set("sqrtb_" + sys, sb);
      c.set("sqrtb_" + sys + "_err", esb);
      if (sb + 2 * esb < kSqrtSigma[0] || sb - 2 * esb > kSqrtSigma[1])
        row.fails.add(
            text("%s sqrt(b) = %.3f +- %.3f GeV", sys.c_str(), sb, esb),
            window_z(sb, kSqrtSigma[0], kSqrtSigma[1], esb));
      break;
    }
    const auto [d, tol] = cog_h(s, k, in.floors_mev[k]);
    c.set("cogh_" + sys, d);
    c.set("cogh_" + sys + "_tol", tol);
    if (std::fabs(d) > tol)
      row.fails.add(
          text("%s cog - h off by %.1f MeV (> %.1f)", sys.c_str(), d, tol),
          2 * std::fabs(d) / tol);
  }
  const Value &sc = need(r, "ccbar", tag), &sb = need(r, "bbar", tag);
  const double dm = sb.at("theta").items().at(0).number() -
                    sc.at("theta").items().at(0).number();
  const double edm =
      std::hypot(sb.at("analysis").at("sigma").items().at(0).number(),
                 sc.at("analysis").at("sigma").items().at(0).number());
  c.set("dm", dm);
  c.set("dm_err", edm);
  const auto [lo, hi] = in.window;
  if (dm + 2 * edm < lo || dm - 2 * edm > hi)
    row.fails.add(text("m_b - m_c = %.3f +- %.3f GeV outside [%.3f, %.3f]", dm,
                       edm, lo, hi),
                  window_z(dm, lo, hi, edm));
  c.set("fails", row.fails.texts());
  c.set("sev", row.fails.severities());
  c.set("n_fail", static_cast<int>(row.fails.list.size()));
  c.set("severity", row.fails.worst());
  c.set("verdict", row.fails.list.empty() ? "pass" : "fail");
  return row;
}

void order_rows(std::vector<Row>& rows) {
  std::stable_sort(rows.begin(), rows.end(), [](const Row& a, const Row& b) {
    const auto na = a.fails.list.size(), nb = b.fails.list.size();
    return std::tie(na, a.aic) < std::tie(nb, b.aic);
  });
}

Selection finish(std::vector<Row> rows) {
  order_rows(rows);
  Selection out;
  std::vector<Grade> grades;
  for (const auto& r : rows) {
    if (!out.winner && r.fails.list.empty()) out.winner = r.tag;
    grades.push_back(r.grade());
  }
  const int best = best_compromise(grades);
  if (best >= 0) out.best_compromise = rows[best].tag;
  for (auto& r : rows) out.rows.push_back(std::move(r.cells));
  return out;
}

std::vector<Row> graded_rows(const SelectionInput& in, DecayTest decays) {
  std::vector<Row> rows;
  for (const auto& t : in.tags) rows.push_back(grade_model(in, t, decays));
  order_rows(rows);
  return rows;
}

bool starts(const std::string& s, const std::string& with) {
  return s.rfind(with, 0) == 0;
}

}  // namespace

std::pair<double, double> quark_mass_window(const PdgDatabase& pdg) {
  const auto mass = [&](long id) {
    const auto m = pdg.mass(id);
    if (!m) throw std::runtime_error(text("PDG: no mass for mcid %ld", id));
    return m->value;
  };
  const double d = (mass(421) + 3 * mass(423)) / 4;
  const double b = (mass(511) + 3 * mass(513)) / 4;
  const double corr = 0.5 * 0.5 * (1 / 1.5 - 1 / 4.8);
  return {b - d, b - d + corr};
}

std::optional<DecayLog> decay_log_chi2(const Value& system) {
  const Value* db = benchmark(system);
  if (!db) return std::nullopt;
  std::vector<const Value*> ws;
  if (const Value* widths = system.find("widths"))
    for (const auto& w : widths->items()) {
      bool listed = false;
      for (const auto& l : db->at("labels").items())
        listed = listed || l.str() == w.str("label", "");
      if (listed && truthy(w, "pdg_keV") && truthy(w, "in_fit"))
        ws.push_back(&w);
    }
  if (ws.empty()) return std::nullopt;
  const int n = static_cast<int>(ws.size());
  Vec r(n), band(n);
  std::vector<std::string> cls;
  for (int i = 0; i < n; ++i) {
    const Value& w = *ws[i];
    const double nlo = number_or_nan(w, "nlo_keV");
    r(i) = std::log(number_or_nan(w, "pdg_keV") / nlo);
    band(i) = 0.5 *
              std::fabs(number_or_nan(w, "nlo_band_hi_keV") -
                        number_or_nan(w, "nlo_band_lo_keV")) /
              nlo;
    cls.push_back(width_class(w));
  }
  Mat V = Mat::Zero(n, n);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      if (cls[i] == cls[j]) V(i, j) = band(i) * band(j);
  for (int i = 0; i < n; ++i) {
    const Value& w = *ws[i];
    V(i, i) +=
        std::pow(number_or_nan(w, "v2"), 2) +
        std::pow(
            number_or_nan(w, "nlo_err_par_keV") / number_or_nan(w, "nlo_keV"),
            2) +
        std::pow(number_or_nan(w, "pdg_err_keV") / number_or_nan(w, "pdg_keV"),
                 2);
  }
  DecayLog out;
  out.n = n;
  out.chi2 = r.dot(V.partialPivLu().solve(r));
  int worst = 0;
  const Vec z = r.cwiseQuotient(V.diagonal().cwiseSqrt());
  for (int i = 1; i < n; ++i)
    if (std::fabs(z(i)) > std::fabs(z(worst))) worst = i;
  out.worst = ws[worst]->str("label", "");
  out.worst_z = z(worst);
  return out;
}

Selection select(const SelectionInput& in, DecayTest decays) {
  return finish(graded_rows(in, decays));
}

Selection select_both(const SelectionInput& in) {
  const std::vector<Row> linear = graded_rows(in, DecayTest::Linear);
  std::vector<Row> rows = graded_rows(in, DecayTest::Log);
  for (Row& r : rows) {
    const Row* a = nullptr;
    for (const auto& x : linear)
      if (x.tag == r.tag) a = &x;
    // the mass tests are the same in both forms (their Holm p differs only
    // through the decay p-values): keep the registered one
    std::vector<std::string> fails;
    const auto add = [&](const std::string& f) {
      if (std::find(fails.begin(), fails.end(), f) == fails.end())
        fails.push_back(f);
    };
    for (const auto& [f, z] : a->fails.list)
      add(starts(f, "decay_") ? f + " [linear]" : f);
    for (const auto& [f, z] : r.fails.list)
      if (starts(f, "decay_")) add(f + " [log]");
    for (const auto& [f, z] : r.fails.list)
      if (!starts(f, "decay_") && !starts(f, "mass_")) add(f);
    for (const auto& [f, z] : r.fails.list) {
      if (!starts(f, "mass_")) continue;
      const std::string head = f.substr(0, f.find(" ("));
      if (std::none_of(fails.begin(), fails.end(),
                       [&](const auto& g) { return starts(g, head); }))
        add(f);
    }
    Failures both;
    for (const auto& f : fails) {
      const Failures* source = &r.fails;
      std::string key = f;
      for (const std::string suffix : {" [linear]", " [log]"})
        if (f.size() > suffix.size() && f.ends_with(suffix)) {
          key = f.substr(0, f.size() - suffix.size());
          source = suffix == " [linear]" ? &a->fails : &r.fails;
        }
      const double* z = source->find(key);
      if (!z) z = r.fails.find(key);
      if (!z) z = a->fails.find(key);
      both.add(f, z ? *z : kInf);
    }
    const std::string log_verdict = r.cells.str("verdict", "");
    const std::string lin_verdict = a->cells.str("verdict", "");
    const double log_aic = r.aic;
    r.fails = both;
    r.aic = a->aic;
    Value& c = r.cells;
    c.set("fails", both.texts());
    c.set("n_fail", static_cast<int>(both.list.size()));
    c.set("sev", both.severities());
    c.set("severity", both.worst());
    c.set("verdict_log", log_verdict);
    c.set("verdict_linear", lin_verdict);
    c.set("verdict", both.list.empty() ? "pass" : "fail");
    c.set("aic_log", log_aic);
    c.set("aic", a->aic);
  }
  return finish(std::move(rows));
}

}  // namespace qgem::analysis
