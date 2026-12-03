#include "analysis/validity.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <numbers>
#include <set>
#include <stdexcept>

#include "analysis/markdown.hpp"
#include "analysis/selection.hpp"

namespace qgem::analysis {

using api::Value;

namespace {
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kPi = std::numbers::pi;
constexpr double kAlphaEm = 1 / 137.036;
constexpr double kChargeSquared = 4.0 / 9;  // e_c^2
// lattice string tension (Bali, Phys. Rept. 343, 1 (2001))
constexpr double kSqrtSigmaLattice = 0.44;

double d(const Value& v, const std::string& key) {
  return number_or_nan(v, key);
}

struct Splitting {
  const char* system;
  const char *hf1a, *hf1b, *hf2a, *hf2b, *p0, *p1, *p2, *h;
};
const std::array<Splitting, 2> kSpin{{
    {"ccbar", "J/psi(1S)", "eta_c(1S)", "psi(2S)", "eta_c(2S)", "chi_c0(1P)",
     "chi_c1(1P)", "chi_c2(1P)", "h_c(1P)"},
    {"bbar", "Upsilon(1S)", "eta_b(1S)", "Upsilon(2S)", "eta_b(2S)",
     "chi_b0(1P)", "chi_b1(1P)", "chi_b2(1P)", "h_b(1P)"},
}};

struct Splittings {
  bool any = false;
  std::vector<std::pair<std::string, double>> values;  // MeV, rho, and errors
};

// splittings (MeV) and the fine-structure ratio; with the prediction covariance
// (GeV^2) their parametric errors, by linear propagation
Splittings splittings(const Value& states, const std::string& key,
                      const Value* cov) {
  std::vector<std::string> labels;
  std::map<std::string, double> m;
  for (const auto& x : states.items()) {
    labels.push_back(x.str("label", ""));
    if (std::isfinite(d(x, key))) m[labels.back()] = 1e3 * d(x, key);
  }
  Splittings out;
  for (const auto& s : kSpin) {
    if (!m.count(s.hf1a)) continue;
    out.any = true;
    out.values.clear();
    using Linear = std::vector<std::pair<std::string, double>>;
    const std::pair<std::string, Linear> combinations[] = {
        {"hf1", {{s.hf1a, 1}, {s.hf1b, -1}}},
        {"hf2", {{s.hf2a, 1}, {s.hf2b, -1}}},
        {"cog_h",
         {{s.p0, 1.0 / 9}, {s.p1, 3.0 / 9}, {s.p2, 5.0 / 9}, {s.h, -1}}}};
    for (const auto& [name, a] : combinations) {
      double v = 0;
      for (const auto& [state, c] : a) v += c * m.at(state);
      out.values.emplace_back(name, v);
    }
    const double m0 = m.at(s.p0), m1 = m.at(s.p1), m2 = m.at(s.p2);
    out.values.emplace_back("rho", (m2 - m1) / (m1 - m0));
    if (!cov) continue;
    const Mat C = 1e6 * matrix_of(*cov);
    const auto index = [&](const std::string& state) {
      const auto it = std::find(labels.begin(), labels.end(), state);
      if (it == labels.end()) throw std::runtime_error("no state " + state);
      return static_cast<Eigen::Index>(it - labels.begin());
    };
    const auto error = [&](const Vec& v) {
      return std::sqrt(std::max(v.dot(C * v), 0.0));
    };
    for (const auto& [name, a] : combinations) {
      Vec v = Vec::Zero(static_cast<Eigen::Index>(labels.size()));
      for (const auto& [state, c] : a) v(index(state)) = c;
      out.values.emplace_back(name + "_err", error(v));
    }
    Vec g = Vec::Zero(static_cast<Eigen::Index>(labels.size()));
    const double den = m1 - m0;
    g(index(s.p2)) = 1 / den;
    g(index(s.p1)) = -1 / den - (m2 - m1) / (den * den);
    g(index(s.p0)) = (m2 - m1) / (den * den);
    out.values.emplace_back("rho_err", error(g));
  }
  return out;
}

double pdg_mass(const PdgDatabase& pdg, long id) {
  const auto m = pdg.mass(id);
  if (!m)
    throw std::runtime_error("PDG: no mass for mcid " + std::to_string(id));
  return m->value;
}

double width_member(const Value& system, const std::string& label,
                    const Value** out) {
  *out = nullptr;
  if (const Value* widths = system.find("widths"))
    for (const auto& w : widths->items())
      if (w.str("label", "") == label) *out = &w;
  return 0;
}

struct Component {
  int L = 0;
  double weight = 0;
  std::vector<double> c;
};
std::vector<Component> components_of(const Value& wavefunction) {
  std::vector<Component> out;
  for (const auto& q : wavefunction.at("components").items())
    out.push_back({q.at("L").integer(), d(q, "weight"), numbers_of(q.at("c"))});
  return out;
}
std::vector<double> norms_of(const Value& basis, int L) {
  return numbers_of(basis.at("norm_by_L").at(std::to_string(L)));
}

// S_ij of the normalised Gaussians N r^L exp(-nu r^2)
double norm_squared(const std::vector<double>& nu, const std::vector<double>& N,
                    const std::vector<double>& c, int L) {
  const double g = std::tgamma(L + 1.5);
  double total = 0;
  for (std::size_t i = 0; i < nu.size(); ++i)
    for (std::size_t j = 0; j < nu.size(); ++j)
      total += c.at(i) * c.at(j) * N.at(i) * N.at(j) * g /
               (2 * std::pow(nu[i] + nu[j], L + 1.5));
  return total;
}

std::vector<double> sample(const std::vector<double>& nu,
                           const std::vector<double>& N,
                           const std::vector<double>& c, int L, double lo,
                           double hi, int n, std::vector<double>& r) {
  r.resize(n);
  std::vector<double> R(n);
  for (int i = 0; i < n; ++i) {
    r[i] = i == n - 1 ? hi : lo + i * ((hi - lo) / (n - 1));
    R[i] = radial_value(nu, N, c, L, r[i]);
  }
  return R;
}

double trapezoid(const std::vector<double>& y, const std::vector<double>& x) {
  double s = 0;
  for (std::size_t i = 0; i + 1 < x.size(); ++i)
    s += 0.5 * (y[i] + y[i + 1]) * (x[i + 1] - x[i]);
  return s;
}

double bisect(const std::function<double(double)>& f, double a, double b) {
  double fa = f(a);
  for (int i = 0; i < 200; ++i) {
    const double mid = 0.5 * (a + b);
    if (mid <= a || mid >= b) break;
    const double fm = f(mid);
    if (fm == 0) return mid;
    if ((fm < 0) == (fa < 0)) {
      a = mid;
      fa = fm;
    } else {
      b = mid;
    }
  }
  return 0.5 * (a + b);
}

std::vector<double> finite_column(const Rows& rows, const std::string& key) {
  std::vector<double> out;
  for (const auto& r : rows)
    if (std::isfinite(cell_number(r, key))) out.push_back(cell_number(r, key));
  return out;
}
double med(const Rows& rows, const std::string& key) {
  return finite_median(finite_column(rows, key));
}
std::pair<double, double> range(const Rows& rows, const std::string& key) {
  const auto v = finite_column(rows, key);
  if (v.empty()) return {kNaN, kNaN};
  const auto [lo, hi] = std::minmax_element(v.begin(), v.end());
  return {*lo, *hi};
}

}  // namespace

Rows spin_structure_rows(const Records& main, const Tags& tags) {
  Rows out;
  for (const auto& t : tags) {
    const Value& r = need_run(main, t);
    for (const std::string sys : kSystems) {
      const Value& s = need_system(r, sys);
      const Splittings mod =
          splittings(s.at("states"), "model_GeV", s.find("pred_cov_GeV2"));
      const Splittings pdg = splittings(s.at("states"), "pdg_GeV", nullptr);
      if (!mod.any) continue;
      const std::string model = r.at("config").str("model", "");
      Value row = Value::object();
      row.set("tag", t).set("label", label_of(t)).set("system", sys);
      // C/D: the relativized spin terms are in H
      row.set("spin", model == "C" || model == "D" ? Value("GI, in H")
                                                   : r.at("config").at("spin"));
      for (const auto& [k, v] : mod.values)
        row.set(k.ends_with("_err") ? k.substr(0, k.size() - 4) + "_model_err"
                                    : k + "_model",
                v);
      for (const auto& [k, v] : pdg.values) row.set(k + "_pdg", v);
      out.push_back(std::move(row));
    }
  }
  return out;
}

Rows origin_ratio_rows(const Records& main, const Tags& tags,
                       const PdgDatabase& pdg) {
  const double m_e = pdg_mass(pdg, 441), m_j = pdg_mass(pdg, 443);
  Rows rows;
  for (const auto& t : tags) {
    const Value* s = system_of(need_run(main, t), "ccbar");
    if (!s) continue;
    const Value *e = nullptr, *j = nullptr;
    width_member(*s, "eta_c(1S)", &e);
    width_member(*s, "J/psi(1S)", &j);
    if (!e || !j) continue;
    const auto sq = [](double x) { return x * x; };
    const double r2e = d(*e, "lo_keV") * 1e-6 * sq(d(*e, "M_GeV")) /
                       (12 * sq(kAlphaEm) * sq(kChargeSquared));
    const double r2j = d(*j, "lo_keV") * 1e-6 * sq(d(*j, "M_GeV")) /
                       (4 * sq(kAlphaEm) * kChargeSquared);
    const double k_e = d(*e, "nlo_keV") / d(*e, "lo_keV");
    const double k_j = d(*j, "nlo_keV") / d(*j, "lo_keV");
    const double req = (d(*e, "pdg_keV") / k_e) / (d(*j, "pdg_keV") / k_j) *
                       sq(m_e / m_j) / (3 * kChargeSquared);
    Value row = Value::object();
    row.set("tag", t).set("label", label_of(t));
    row.set("ratio_model", r2e / r2j).set("ratio_pdg", req);
    row.set("excess", r2e / r2j / req);
    row.set("etac_gg_nlo_over_pdg", d(*e, "nlo_keV") / d(*e, "pdg_keV"));
    rows.push_back(std::move(row));
  }
  return rows;
}

Rows quark_mass_rows(const Records& main, const Records& joint,
                     const Tags& tags, const PdgDatabase& pdg) {
  const auto [lo, hi] = quark_mass_window(pdg);
  Rows out;
  for (const auto& t : tags) {
    const Value& sc = need_system(need_run(main, t), "ccbar");
    const Value& sb = need_system(need_run(main, t), "bbar");
    const double mc = numbers_of(sc.at("theta")).at(0);
    const double mb = numbers_of(sb.at("theta")).at(0);
    Value row = Value::object();
    row.set("tag", t).set("label", label_of(t)).set("dm_sep", mb - mc);
    row.set("lo", lo).set("hi", hi);
    row.set("dm_sep_err",
            std::hypot(numbers_of(sc.at("analysis").at("sigma")).at(0),
                       numbers_of(sb.at("analysis").at("sigma")).at(0)));
    const Value* run = find_run(joint, t);
    const Value* j = run ? run->find("joint") : nullptr;
    if (j) {
      const auto of = [&](const char* list, const std::string& name) {
        const int i = name_index(*j, name);
        return i < 0 ? kNaN : numbers_of(j->at(list)).at(i);
      };
      row.set("dm_joint", of("value", "m1(b)") - of("value", "m1"));
      // the joint fit correlates the masses; the quadrature sum bounds it
      row.set("dm_joint_err",
              std::hypot(of("sigma", "m1(b)"), of("sigma", "m1")));
    }
    out.push_back(std::move(row));
  }
  return out;
}

Rows string_tension_rows(const Records& main, const Records& joint,
                         const Tags& tags) {
  Rows out;
  for (const auto& t : tags) {
    Value row = Value::object();
    row.set("tag", t).set("label", label_of(t));
    const auto add = [&](const Value& a, const std::string& suffix) {
      const int i = name_index(a, "b");
      if (i < 0) return;
      const double b = numbers_of(a.at("value")).at(i);
      row.set("sqrtb_" + suffix, std::sqrt(b));
      row.set("sqrtb_" + suffix + "_err",
              numbers_of(a.at("sigma")).at(i) / (2 * std::sqrt(b)));
    };
    for (const std::string sys : kSystems)
      add(need_system(need_run(main, t), sys).at("analysis"), sys);
    if (const Value* run = find_run(joint, t))
      if (const Value* j = run->find("joint")) add(*j, "joint");
    out.push_back(std::move(row));
  }
  return out;
}

double radial_value(const std::vector<double>& nu,
                    const std::vector<double>& norm,
                    const std::vector<double>& c, int L, double r) {
  double s = 0;
  for (std::size_t n = 0; n < nu.size(); ++n)
    s += c.at(n) * norm.at(n) * std::exp(-nu[n] * r * r);
  for (int k = 0; k < L; ++k) s *= r;
  return s;
}

Rows wavefunction_check(const Value& run) {
  Rows out;
  for (const auto& s : run.at("systems").items()) {
    const Value* basis = s.find("basis");
    if (!basis) continue;
    const auto nu = numbers_of(basis->at("nu_GeV2"));
    const double smallest = *std::min_element(nu.begin(), nu.end());
    for (const auto& x : s.at("states").items()) {
      const Value* w = x.find("wavefunction");
      if (!w || w->is_null()) continue;
      const auto components = components_of(*w);
      double total = 0;
      const Component* dominant = &components.at(0);
      for (const auto& q : components) {
        total += norm_squared(nu, norms_of(*basis, q.L), q.c, q.L);
        if (q.weight > dominant->weight) dominant = &q;
      }
      const int L = dominant->L;
      const auto N = norms_of(*basis, L);
      // nodes within 4 r_rms where |R| > 1e-3 max |R|
      std::vector<double> r;
      auto R = sample(nu, N, dominant->c, L, 1e-4, 4 / std::sqrt(smallest),
                      20000, r);
      std::vector<double> top(R.size()), bottom(R.size());
      for (std::size_t i = 0; i < R.size(); ++i) {
        const double p = R[i] * R[i] * r[i] * r[i];
        bottom[i] = p;
        top[i] = p * r[i] * r[i];
      }
      const double rr = std::sqrt(trapezoid(top, r) / trapezoid(bottom, r));
      R = sample(nu, N, dominant->c, L, rr * 4 / 4000, 4 * rr, 4000, r);
      double largest = 0;
      for (double v : R) largest = std::max(largest, std::fabs(v));
      int nodes = 0, last = 0;
      for (double v : R) {
        if (!(std::fabs(v) > 1e-3 * largest)) continue;
        const int sign = v > 0 ? 1 : -1;
        nodes += last != 0 && sign != last;
        last = sign;
      }
      Value row = Value::object();
      row.set("system", s.at("system"))
          .set("state", x.at("label"))
          .set("n", x.at("n"));
      row.set("norm_json", total).set("norm_logged", w->at("norm"));
      row.set("nodes_json", nodes).set("nodes_logged", w->at("nodes"));
      out.push_back(std::move(row));
    }
  }
  return out;
}

Mixing mixing_angle(const Value& run) {
  const Value& s = need_system(run, "ccbar");
  const Value& basis = s.at("basis");
  std::map<std::string, const Value*> state, width;
  for (const auto& x : s.at("states").items()) state[x.str("label", "")] = &x;
  if (const Value* widths = s.find("widths"))
    for (const auto& w : widths->items()) width[w.str("label", "")] = &w;
  Mixing out;
  const auto wave = [&](const std::string& label) -> const Value* {
    if (!state.count(label)) return nullptr;
    const Value* w = state[label]->find("wavefunction");
    return w && !w->is_null() ? w : nullptr;
  };
  const Value* w2s = wave("psi(2S)");
  const Value* w3 = wave("psi(3770)");
  if (!w2s || !w3) {
    out.own = kNaN;
    return out;
  }
  // R_S(0) and R''_D(0) of a logged wave function
  const auto origin = [&](const Value& w, int L) {
    double sum = 0;
    for (const auto& q : components_of(w)) {
      if (q.L != L) continue;
      const auto N = norms_of(basis, L);
      for (std::size_t n = 0; n < q.c.size(); ++n)
        sum += (L == 0 ? 1.0 : 2.0) * q.c[n] * N.at(n);
    }
    return sum;
  };
  const double R2S = origin(*w2s, 0), R1D = origin(*w3, 2);
  const double m = numbers_of(s.at("theta")).at(0);
  // Condon-Shortley phase of the D wave: its amplitude of the current enters
  // with the sign opposite to R_S (observables.hpp)
  const double D = -5 * R1D / (2 * std::sqrt(2.0) * m * m);
  const double M2 = d(*state["psi(2S)"], "pdg_GeV"),
               M3 = d(*state["psi(3770)"], "pdg_GeV");
  const Value &a = *width.at("psi(3770)"), &b = *width.at("psi(2S)");
  const double ratio = d(a, "pdg_keV") / d(b, "pdg_keV");
  const double error =
      ratio * std::hypot(d(a, "pdg_err_keV") / d(a, "pdg_keV"),
                         d(b, "pdg_err_keV") / d(b, "pdg_keV"));
  const auto roots = [&](double target) {
    const auto f = [&](double t) {
      const double up = std::sin(t) * R2S + std::cos(t) * D;
      const double down = std::cos(t) * R2S - std::sin(t) * D;
      return (M2 / M3) * (M2 / M3) * (up * up) / (down * down) - target;
    };
    std::vector<double> found;
    const double lo = -kPi / 3, hi = kPi / 3;
    double x0 = lo, f0 = f(x0);
    for (int i = 1; i <= 2000; ++i) {
      const double x1 = i == 2000 ? hi : lo + i * ((hi - lo) / 2000);
      const double f1 = f(x1);
      if (f0 * f1 < 0) found.push_back(bisect(f, x0, x1));
      x0 = x1;
      f0 = f1;
    }
    return found;
  };
  const auto central = roots(ratio), low = roots(ratio - error),
             high = roots(ratio + error);
  for (const double t0 : central) {
    double worst = kNaN;
    for (const auto* side : {&low, &high}) {
      if (side->empty()) continue;
      double nearest = (*side)[0];
      for (double q : *side)
        if (std::fabs(q - t0) < std::fabs(nearest - t0)) nearest = q;
      const double e = std::fabs(nearest - t0);
      if (std::isnan(worst) || e > worst) worst = e;
    }
    out.angles.emplace_back(t0 * 180 / kPi, worst * 180 / kPi);
  }
  for (const auto& q : components_of(*w3))
    if (q.L == 0) out.own = std::asin(std::sqrt(q.weight)) * 180 / kPi;
  return out;
}

std::vector<std::string> validity_summary(const Rows& spin, const Rows& masses,
                                          const Rows& tension,
                                          const Rows& waves,
                                          const Mixing& mixing,
                                          const Rows& origin) {
  std::vector<std::string> lines;
  for (const std::string sys : kSystems) {
    Rows rs;
    std::set<std::string> modes;
    for (const auto& r : spin)
      if (r.str("system", "") == sys) {
        rs.push_back(r);
        modes.insert(r.str("spin", ""));
      }
    for (const auto& mode : modes) {
      Rows m;
      for (const auto& r : rs)
        if (r.str("spin", "") == mode) m.push_back(r);
      lines.push_back(
          sys + ", spin " + mode + " (" + std::to_string(m.size()) +
          " models, medians ± median parametric error): 1S hyperfine " +
          num("%.1f", med(m, "hf1_model")) + " ± " +
          num("%.1f", med(m, "hf1_model_err")) + " MeV (PDG " +
          num("%.1f", cell_number(m[0], "hf1_pdg")) +
          "); fine-structure ratio " + num("%.2f", med(m, "rho_model")) +
          " ± " + num("%.2f", med(m, "rho_model_err")) + " (PDG " +
          num("%.2f", cell_number(m[0], "rho_pdg")) + "); cog − h " +
          num("%.1f", med(m, "cog_h_model")) + " ± " +
          num("%.1f", med(m, "cog_h_model_err")) + " MeV (PDG " +
          num("%.2f", cell_number(m[0], "cog_h_pdg")) + ")");
    }
  }
  if (!masses.empty()) {
    const double lo = cell_number(masses[0], "lo"),
                 hi = cell_number(masses[0], "hi");
    int inside = 0;
    for (const auto& r : masses)
      inside +=
          lo <= cell_number(r, "dm_sep") && cell_number(r, "dm_sep") <= hi;
    lines.push_back(
        "m_b − m_c within the heavy-quark window [" + num("%.3f", lo) + ", " +
        num("%.3f", hi) + "] GeV: " + std::to_string(inside) + " of " +
        std::to_string(masses.size()) + " separate fits (median " +
        num("%.3f", med(masses, "dm_sep")) + " ± " +
        num("%.3f", med(masses, "dm_sep_err")) + "); joint fits median " +
        num("%.3f", med(masses, "dm_joint")) + " ± " +
        num("%.3f", med(masses, "dm_joint_err")) + " GeV");
  }
  if (!tension.empty())
    lines.push_back(
        "√b: median c c̄ " + num("%.3f", med(tension, "sqrtb_ccbar")) + " ± " +
        num("%.3f", med(tension, "sqrtb_ccbar_err")) + ", b b̄ " +
        num("%.3f", med(tension, "sqrtb_bbar")) + " ± " +
        num("%.3f", med(tension, "sqrtb_bbar_err")) + ", joint " +
        num("%.3f", med(tension, "sqrtb_joint")) + " ± " +
        num("%.3f", med(tension, "sqrtb_joint_err")) + " GeV (lattice √σ ≈ " +
        num("%g", kSqrtSigmaLattice) + " GeV)");
  if (!waves.empty()) {
    double dn = 0;
    int bad = 0;
    for (const auto& r : waves) {
      dn = std::max(dn, std::fabs(cell_number(r, "norm_json") - 1));
      bad += cell_number(r, "nodes_json") != cell_number(r, "n");
    }
    lines.push_back("wave functions rebuilt from the JSON: max |norm − 1| = " +
                    num("%.1e", dn) +
                    "; radial nodes ≠ radial quantum number in " +
                    std::to_string(bad) + " of " +
                    std::to_string(waves.size()) + " states");
  }
  {
    std::string angles;
    for (const auto& [a, e] : mixing.angles)
      angles += (angles.empty() ? "" : ", ") + num("%.1f", a) + "° ± " +
                num("%.1f", e) + "°";
    lines.push_back(
        "ψ(3770): mixing angle reproducing Γee(ψ(3770))/Γee(ψ(2S)) with the "
        "model's own R_2S(0), R″_1D(0): " +
        (angles.empty() ? std::string("none") : angles) +
        "; the tensor force alone gives " + num("%.1f", mixing.own) + "°");
  }
  if (!origin.empty()) {
    const auto ratio = range(origin, "ratio_model");
    const auto excess = range(origin, "excess");
    const auto width = range(origin, "etac_gg_nlo_over_pdg");
    lines.push_back(
        "|R(0)|² of η_c(1S) over J/ψ(1S), from each model's LO widths (" +
        std::to_string(origin.size()) + " models): " +
        num("%.2f", ratio.first) + "–" + num("%.2f", ratio.second) +
        " (median " + num("%.2f", med(origin, "ratio_model")) + ") against " +
        num("%.2f", cell_number(origin[0], "ratio_pdg")) +
        " required by the PDG widths with the same (NLO) QCD factors: every "
        "model puts η_c " +
        num("%.1f", excess.first) + "–" + num("%.1f", excess.second) +
        " times too deep at the origin relative to J/ψ at NLO (the η_c γγ NLO "
        "width is " +
        num("%.1f", width.first) + "–" + num("%.1f", width.second) +
        " times the PDG value)");
  }
  return lines;
}

}  // namespace qgem::analysis
